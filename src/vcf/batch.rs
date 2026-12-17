//! Batch processing for VCF files
//!
//! This module provides efficient batch processing of VCF records,
//! supporting streaming, parallel processing, and memory-efficient operations.

use std::collections::HashMap;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::error::FerroError;
use crate::reference::loader::TranscriptDb;

use super::annotate::{
    annotate_info_column_with_version, prepare_vcf_annotation_line, validate_vcf_header_width,
    write_annotated_vcf_header, VcfAnnotator, ANNOTATION_INFO_KEYS,
};
use super::line::parse_vcf_line_with_build;
use super::parser::{
    input_vcf_version, read_header_lines_with_eof, validate_vcf_required_fields, VcfLineParser,
};
use super::record::VcfRecord;

/// Statistics from batch processing
///
/// [`BatchProcessor`] counts every record it adds to `total` in exactly one
/// of `annotated` or `failed`, so its stats satisfy
/// `annotated + failed == total`.
#[derive(Debug, Clone, Default)]
pub struct BatchStats {
    /// Total records processed, including data lines
    /// [`process_stream`](BatchProcessor::process_stream) skipped because they
    /// failed to parse or were header lines after the header
    pub total: usize,
    /// Successfully annotated records
    pub annotated: usize,
    /// Records that failed to parse or to annotate
    pub failed: usize,
    /// Records with no overlapping transcripts
    pub no_transcripts: usize,
    /// Error messages from failed records (when skip_failed is true)
    /// Contains up to 100 error messages to prevent memory issues with large files
    pub errors: Vec<String>,
}

/// Maximum number of error messages to store to prevent memory issues
const MAX_STORED_ERRORS: usize = 100;

impl BatchStats {
    /// Get the success rate
    pub fn success_rate(&self) -> f64 {
        if self.total == 0 {
            0.0
        } else {
            self.annotated as f64 / self.total as f64
        }
    }

    /// Record an error, storing up to MAX_STORED_ERRORS messages
    ///
    /// This increments `failed` only; a caller counting a new record must
    /// also increment `total`.
    pub fn record_error(&mut self, error: &crate::error::FerroError) {
        self.failed += 1;
        if self.errors.len() < MAX_STORED_ERRORS {
            self.errors.push(error.to_string());
        }
    }
}

/// Progress callback type
pub type ProgressCallback = Box<dyn Fn(usize, usize) + Send + Sync>;

/// Configuration for batch processing
#[derive(Default)]
pub struct BatchConfig {
    /// Number of records to process in each batch
    pub batch_size: usize,
    /// Whether to skip records that fail annotation
    pub skip_failed: bool,
    /// Progress callback (called with current count and total estimate)
    pub progress: Option<ProgressCallback>,
}

impl BatchConfig {
    /// Create a new batch configuration
    pub fn new() -> Self {
        Self {
            batch_size: 1000,
            skip_failed: true,
            progress: None,
        }
    }

    /// Set the batch size
    pub fn with_batch_size(mut self, size: usize) -> Self {
        self.batch_size = size;
        self
    }

    /// Set whether to skip failed records
    pub fn skip_failed(mut self, skip: bool) -> Self {
        self.skip_failed = skip;
        self
    }

    /// Set the progress callback
    pub fn with_progress<F>(mut self, callback: F) -> Self
    where
        F: Fn(usize, usize) + Send + Sync + 'static,
    {
        self.progress = Some(Box::new(callback));
        self
    }
}

/// Batch processor for VCF records
///
/// Records are annotated with [`VcfAnnotator::annotate`], so within a record a
/// literal ALT that cannot be converted is omitted from the INFO fields while
/// the record's other ALTs are still annotated, and reserved ALTs (`*`,
/// `<NON_REF>`, …) are skipped. The omitted alleles are not reported here; use
/// [`VcfAnnotator::annotate_into_with_failures`] per record to learn which they
/// were.
pub struct BatchProcessor<'a> {
    /// Transcript database
    db: &'a TranscriptDb,
    /// Configuration
    config: BatchConfig,
    /// Statistics
    stats: BatchStats,
}

impl<'a> BatchProcessor<'a> {
    /// Create a new batch processor
    ///
    /// Records read by [`process_stream`](Self::process_stream) and
    /// [`process_file`](Self::process_file) are tagged with `db.genome_build`,
    /// the build the database's genomic coordinates are in, so anything that
    /// derives a genomic accession from a record (e.g. `chr1` → `NC_000001.10`
    /// on GRCh37) uses the database's build rather than a fixed default.
    /// Records handed to [`process_record`](Self::process_record) or
    /// [`process_batch`](Self::process_batch) are the caller's and keep the
    /// build they already carry.
    ///
    /// A database whose build is [`GenomeBuild::Unknown`] tags its records
    /// `Unknown` too, rather than falling back to GRCh38: a genomic accession
    /// lookup on such a record then fails instead of naming a build the
    /// coordinates may not be in. The loaders default to GRCh38, so this
    /// arises only when a caller sets `Unknown` explicitly.
    ///
    /// [`GenomeBuild::Unknown`]: crate::reference::transcript::GenomeBuild::Unknown
    pub fn new(db: &'a TranscriptDb) -> Self {
        Self {
            db,
            config: BatchConfig::new(),
            stats: BatchStats::default(),
        }
    }

    /// Set configuration
    pub fn with_config(mut self, config: BatchConfig) -> Self {
        self.config = config;
        self
    }

    /// Get current statistics
    pub fn stats(&self) -> &BatchStats {
        &self.stats
    }

    /// Process a single record
    pub fn process_record(&self, record: &VcfRecord) -> Result<VcfRecord, FerroError> {
        let annotator = VcfAnnotator::new(self.db);
        annotator.annotate(record)
    }

    /// Process a batch of records
    pub fn process_batch(&mut self, records: &[VcfRecord]) -> Vec<Result<VcfRecord, FerroError>> {
        let annotator = VcfAnnotator::new(self.db);

        let results: Vec<_> = records.iter().map(|r| annotator.annotate(r)).collect();

        // Update stats
        for result in &results {
            self.stats.total += 1;
            match result {
                Ok(_) => self.stats.annotated += 1,
                Err(_) => self.stats.failed += 1,
            }
        }

        results
    }

    /// Stream process from reader to writer
    ///
    /// The header is read by [`read_header_lines_with_eof`], which skips blank lines,
    /// and written by [`write_annotated_vcf_header`]: it starts with
    /// the input version (at least VCF 4.3) and the annotation
    /// INFO definitions, followed by the input's other header lines, its
    /// `#CHROM` line included. An input definition of one of the annotation
    /// INFO fields is replaced by the generated one rather than repeated.
    ///
    /// Each data line is read into a typed [`VcfRecord`] by a
    /// [`VcfLineParser`] built from the input's header lines, annotated, and
    /// written through `VcfRecord`'s `Display`, so every column is kept
    /// (#2300). The typed columns keep their meaning rather than their text:
    /// INFO is written in key order, QUAL as an `f32` and a typed number in
    /// its shortest form, as [`VcfLineParser`] describes. Scalar Character
    /// escapes retain their source spelling through an output-only conversion;
    /// the public readers still expose decoded Character values. When the header
    /// does not parse as a VCF header, or a line does not match its
    /// definitions, the line is read untyped. A line the parser rejects but
    /// whose first five columns parse (a QUAL that is not a number, POS 0, a
    /// `.` FORMAT with sample columns) is annotated from those five columns
    /// and written back as read, with the annotation added to its INFO column
    /// ([`annotate_info_column_with_version`]), rather than lose its other columns.
    ///
    /// Short rows are padded with `.` to the input `#CHROM` width (at least
    /// eight columns). A declared pre-4.3 input defining FORMAT `GP`, or using
    /// `GP` in any record's FORMAT, is rejected regardless of `skip_failed`:
    /// GP's scale changed in 4.3 and this writer does not convert it.
    /// A row wider than an explicit `#CHROM` header follows the malformed-row
    /// policy below. Headerless input can have rows of different widths.
    ///
    /// Every input INFO entry with one of the annotation keys is removed
    /// before annotating, whether or not this run writes that key: the
    /// header defines those keys as the annotator's.
    ///
    /// Exactly one LF or CRLF terminator is removed from each line, and blank
    /// data lines are skipped. A remaining CR is malformed data. A line that
    /// does not parse, or a header line
    /// (`#...`) after the header, is an error; with
    /// [`skip_failed`](BatchConfig::skip_failed) it is dropped and counted in
    /// the stats as a failed record.
    pub fn process_stream<R: Read, W: Write>(
        &mut self,
        reader: R,
        writer: W,
    ) -> Result<BatchStats, FerroError> {
        let mut buf_reader = BufReader::new(reader);
        let mut buf_writer = BufWriter::new(writer);

        // The records of a batch, and for each the line it was read from when
        // only its first five columns were parsed.
        let mut records = Vec::with_capacity(self.config.batch_size);
        let mut lines = Vec::with_capacity(self.config.batch_size);

        let (header_lines, _, at_eof) = read_header_lines_with_eof(&mut buf_reader)?;
        write_annotated_vcf_header(&mut buf_writer, &header_lines)?;
        if at_eof {
            buf_writer.flush()?;
            return Ok(self.stats.clone());
        }
        let parser = self.line_parser(&header_lines);
        let input_version = input_vcf_version(&header_lines);
        let header_columns = header_lines
            .iter()
            .find(|line| line.starts_with("#CHROM\t"))
            .map(|line| line.split('\t').count());
        let columns = header_columns.unwrap_or(8);
        let mut pending_error = None;

        for line in buf_reader.lines() {
            let line = match line {
                Ok(line) => line,
                Err(error) => {
                    pending_error = Some(FerroError::from(error));
                    break;
                }
            };

            // Empty lines are skipped, as htslib skips them.
            if line.is_empty() {
                continue;
            }

            let parsed = if line.starts_with('#') {
                // Writing it would put a header line among the data lines.
                Err(FerroError::Parse {
                    msg: "header line after the first data line".to_string(),
                    pos: 0,
                    diagnostic: None,
                })
            } else {
                // Refuse before typed parsing, raw fallback and skip_failed. Parse
                // the original row: typed parsing would expand padded samples to
                // one dot per FORMAT key instead of keeping a single missing dot.
                let prepared = match prepare_vcf_annotation_line(&line, input_version, columns) {
                    Ok(prepared) => prepared,
                    Err(error) => {
                        pending_error = Some(error);
                        break;
                    }
                };
                let valid_line_ending = if line.contains('\r') {
                    Err(FerroError::Parse {
                        msg: "Invalid VCF line ending: stray carriage return".to_string(),
                        pos: 0,
                        diagnostic: None,
                    })
                } else {
                    Ok(())
                };
                valid_line_ending
                    .and_then(|()| validate_vcf_header_width(&line, header_columns))
                    .and_then(|()| validate_vcf_required_fields(&line))
                    .and_then(|()| match parser.parse_annotation_line(&line) {
                        Ok(record) => Ok((record, None)),
                        // The five-column parse's error names the column at fault.
                        Err(_) => parse_vcf_line_with_build(&line, self.db.genome_build)
                            .map(|record| (record, Some(prepared.into_owned()))),
                    })
            };
            let (mut record, line) = match parsed {
                Ok(parsed) => parsed,
                Err(e) => {
                    if !self.config.skip_failed {
                        pending_error = Some(e);
                        break;
                    }
                    // Count the dropped line and store its error, so the
                    // stats account for every data line read
                    self.stats.total += 1;
                    self.stats.record_error(&e);
                    continue;
                }
            };
            record
                .info
                .retain(|key, _| !ANNOTATION_INFO_KEYS.contains(&key.as_str()));
            records.push(record);
            lines.push(line);

            // Process batch when full
            if records.len() >= self.config.batch_size {
                self.write_batch(&records, &lines, &mut buf_writer, input_version, columns)?;

                // Report progress
                if let Some(ref callback) = self.config.progress {
                    callback(self.stats.total, 0); // 0 = unknown total
                }

                records.clear();
                lines.clear();
            }
        }

        // Process remaining records
        if !records.is_empty() {
            self.write_batch(&records, &lines, &mut buf_writer, input_version, columns)?;
        }

        buf_writer.flush()?;
        if let Some(error) = pending_error {
            return Err(error);
        }
        Ok(self.stats.clone())
    }

    /// The parser for the data lines that follow `header_lines`, tagging each
    /// record with the database's build.
    ///
    /// The build comes from the [`TranscriptDb`] rather than from
    /// [`BatchConfig`]: the records are only ever resolved against this
    /// database's coordinates, so a separate setting could only disagree with
    /// it.
    fn line_parser(&self, header_lines: &[String]) -> VcfLineParser {
        VcfLineParser::new(header_lines, self.db.genome_build)
    }

    /// Write a batch of records to the writer.
    ///
    /// `lines` holds, for each record, the line it was read from when only
    /// its first five columns were parsed: that line is written back through
    /// [`annotate_info_column_with_version`], with the annotation (if any) added to its
    /// INFO column, rather than the record.
    fn write_batch<W: Write>(
        &mut self,
        records: &[VcfRecord],
        lines: &[Option<String>],
        writer: &mut W,
        input_version: (u32, u32),
        columns: usize,
    ) -> Result<(), FerroError> {
        let results = self.process_batch(records);
        let no_annotations = HashMap::new();

        for ((result, original), line) in results.iter().zip(records).zip(lines) {
            let text = match (result, line) {
                (Ok(annotated), None) => annotated.to_string(),
                (Ok(annotated), Some(line)) => {
                    annotate_info_column_with_version(line, &annotated.info, input_version)
                }
                (Err(_), _) if self.config.skip_failed => continue,
                // Write original if not skipping failed.
                (Err(_), None) => original.to_string(),
                (Err(_), Some(line)) => {
                    annotate_info_column_with_version(line, &no_annotations, input_version)
                }
            };
            writeln!(
                writer,
                "{}",
                prepare_vcf_annotation_line(&text, input_version, columns)?
            )?;
        }

        Ok(())
    }

    /// Process a file
    pub fn process_file<P: AsRef<Path>>(
        &mut self,
        input: P,
        output: P,
    ) -> Result<BatchStats, FerroError> {
        let reader = std::fs::File::open(input.as_ref())?;
        let writer = std::fs::File::create(output.as_ref())?;
        self.process_stream(reader, writer)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
    use crate::vcf::{generate_info_header_lines, VCF_FILEFORMAT_LINE};
    use std::sync::OnceLock;

    fn create_test_db() -> TranscriptDb {
        let mut db = TranscriptDb::with_build(GenomeBuild::GRCh38);

        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            exons: vec![
                Exon::with_genomic(1, 1, 100, 1000, 1099),
                Exon::with_genomic(2, 101, 200, 2000, 2099),
            ],
            cds_start: Some(50),
            cds_end: Some(150),
            sequence: Some("ATGC".repeat(50)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(2099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::Select,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        db.add(tx);
        db
    }

    /// #2301: the batch path tagged every record GRCh38 whatever the
    /// database's build. Records must carry the database's build, and must
    /// follow it to every value rather than being pinned to one.
    #[test]
    fn parse_line_tags_records_with_the_database_build() {
        let line = "chr1\t12345\t.\tA\tG\t.\t.\t.";
        for build in [
            GenomeBuild::GRCh37,
            GenomeBuild::GRCh38,
            GenomeBuild::Unknown,
        ] {
            let db = TranscriptDb::with_build(build);
            let record = BatchProcessor::new(&db)
                .line_parser(&[])
                .parse_line(line)
                .unwrap();
            assert_eq!(record.genome_build, build);
        }
    }

    /// An `Unknown`-build database is not silently treated as GRCh38: the
    /// genomic accession lookup on its records fails rather than naming the
    /// GRCh38 chromosome.
    #[test]
    fn unknown_database_build_is_not_replaced_by_grch38() {
        use crate::vcf::to_hgvs::vcf_to_genomic_hgvs;

        let db = TranscriptDb::with_build(GenomeBuild::Unknown);
        let record = BatchProcessor::new(&db)
            .line_parser(&[])
            .parse_line("chr1\t12345\t.\tA\tG")
            .unwrap();
        let result = vcf_to_genomic_hgvs(&record, 0);
        let Err(FerroError::ConversionError { msg }) = &result else {
            panic!("expected `Err(FerroError::ConversionError {{ msg }})`, got {result:?}");
        };
        assert_eq!(
            msg,
            "no RefSeq genomic accession for contig 'chr1' on Unknown"
        );
    }

    /// `process_stream` parses data lines through the shared build-aware
    /// parser. The build itself does not reach the stream's output (the
    /// annotator never reads it), so this pins the observable half: a
    /// malformed line is reported with the shared parser's wording, both when
    /// it is skipped and when it aborts the stream.
    #[test]
    fn process_stream_reports_parse_errors_from_the_shared_parser() {
        let db = TranscriptDb::with_build(GenomeBuild::GRCh37);
        // Five columns, and the eight a typical VCF line has: the error is
        // the shared parser's either way.
        for line in [
            "chr1\tnotanumber\t.\tA\tG",
            "chr1\tnotanumber\t.\tA\tG\t.\t.\t.",
        ] {
            let expected = parse_vcf_line_with_build(line, GenomeBuild::GRCh37)
                .unwrap_err()
                .to_string();
            assert!(expected.contains("Invalid position 'notanumber': not a valid integer"));

            let mut skipping =
                BatchProcessor::new(&db).with_config(BatchConfig::new().skip_failed(true));
            let stats = skipping
                .process_stream(format!("{line}\n").as_bytes(), Vec::new())
                .unwrap();
            assert_eq!(stats.errors, vec![expected.clone()], "{line}");

            let mut strict =
                BatchProcessor::new(&db).with_config(BatchConfig::new().skip_failed(false));
            let err = strict
                .process_stream(format!("{line}\n").as_bytes(), Vec::new())
                .unwrap_err();
            assert_eq!(err.to_string(), expected, "{line}");
        }
    }

    /// A data line dropped for failing to parse is counted in `total` as well
    /// as `failed`, so `success_rate` cannot report 100% while lines are lost.
    #[test]
    fn process_stream_counts_unparseable_lines_in_total() {
        let db = create_test_db();
        let mut processor =
            BatchProcessor::new(&db).with_config(BatchConfig::new().skip_failed(true));

        let input = b"##header\nchr1\tinvalidpos\t.\tA\tG\t.\t.\t.\nchr1\t1050\t.\tA\tG\t.\t.\t.\n";
        let stats = processor.process_stream(&input[..], Vec::new()).unwrap();

        assert_eq!(stats.total, 2);
        assert_eq!(stats.annotated, 1);
        assert_eq!(stats.failed, 1);
        assert_eq!(stats.annotated + stats.failed, stats.total);
        assert!((stats.success_rate() - 0.5).abs() < 0.001);
    }

    #[test]
    fn test_batch_stats() {
        let mut stats = BatchStats::default();
        assert_eq!(stats.success_rate(), 0.0);

        stats.total = 100;
        stats.annotated = 90;
        stats.failed = 10;
        assert!((stats.success_rate() - 0.9).abs() < 0.001);
    }

    #[test]
    fn test_batch_config() {
        let config = BatchConfig::new().with_batch_size(500).skip_failed(false);

        assert_eq!(config.batch_size, 500);
        assert!(!config.skip_failed);
    }

    #[test]
    fn test_batch_processor() {
        let db = create_test_db();
        let processor = BatchProcessor::new(&db);

        let record = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = processor.process_record(&record);
        assert!(result.is_ok());
    }

    // ===== BatchStats Extended Tests =====

    #[test]
    fn test_batch_stats_success_rate_zero_total() {
        let stats = BatchStats::default();
        assert_eq!(stats.success_rate(), 0.0);
    }

    #[test]
    fn test_batch_stats_success_rate_all_successful() {
        let stats = BatchStats {
            total: 100,
            annotated: 100,
            failed: 0,
            no_transcripts: 0,
            errors: Vec::new(),
        };
        assert!((stats.success_rate() - 1.0).abs() < 0.001);
    }

    #[test]
    fn test_batch_stats_success_rate_partial() {
        let stats = BatchStats {
            total: 100,
            annotated: 75,
            failed: 25,
            no_transcripts: 10,
            errors: Vec::new(),
        };
        assert!((stats.success_rate() - 0.75).abs() < 0.001);
    }

    // ===== BatchConfig Extended Tests =====

    #[test]
    fn test_batch_config_default() {
        let config = BatchConfig::default();
        assert_eq!(config.batch_size, 0);
        assert!(!config.skip_failed);
        assert!(config.progress.is_none());
    }

    #[test]
    fn test_batch_config_new() {
        let config = BatchConfig::new();
        assert_eq!(config.batch_size, 1000);
        assert!(config.skip_failed);
        assert!(config.progress.is_none());
    }

    #[test]
    fn test_batch_config_builder_chain() {
        let config = BatchConfig::new().with_batch_size(500).skip_failed(false);

        assert_eq!(config.batch_size, 500);
        assert!(!config.skip_failed);
    }

    #[test]
    fn test_batch_config_with_progress() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        use std::sync::Arc;

        let counter = Arc::new(AtomicUsize::new(0));
        let counter_clone = counter.clone();

        let config = BatchConfig::new().with_progress(move |current, _total| {
            counter_clone.store(current, Ordering::SeqCst);
        });

        assert!(config.progress.is_some());

        // Call the callback
        if let Some(ref callback) = config.progress {
            callback(42, 100);
        }

        assert_eq!(counter.load(Ordering::SeqCst), 42);
    }

    // ===== BatchProcessor Extended Tests =====

    #[test]
    fn test_batch_processor_with_config() {
        let db = create_test_db();
        let config = BatchConfig::new().with_batch_size(100);
        let processor = BatchProcessor::new(&db).with_config(config);

        let stats = processor.stats();
        assert_eq!(stats.total, 0);
    }

    #[test]
    fn test_batch_processor_stats() {
        let db = create_test_db();
        let processor = BatchProcessor::new(&db);

        let stats = processor.stats();
        assert_eq!(stats.total, 0);
        assert_eq!(stats.annotated, 0);
        assert_eq!(stats.failed, 0);
    }

    #[test]
    fn test_batch_processor_process_batch() {
        let db = create_test_db();
        let mut processor = BatchProcessor::new(&db);

        let records = vec![
            VcfRecord::snv("chr1", 1050, 'A', 'G'),
            VcfRecord::snv("chr1", 1060, 'C', 'T'),
        ];

        let results = processor.process_batch(&records);
        assert_eq!(results.len(), 2);

        let stats = processor.stats();
        assert_eq!(stats.total, 2);
    }

    #[test]
    fn test_batch_processor_process_record_outside_transcript() {
        let db = create_test_db();
        let processor = BatchProcessor::new(&db);

        // Position outside any transcript
        let record = VcfRecord::snv("chr1", 5000, 'A', 'G');
        let result = processor.process_record(&record);

        // Should still succeed but without annotation
        assert!(result.is_ok());
    }

    // ===== Stream Processing Tests =====

    #[test]
    fn test_batch_processor_process_stream() {
        let db = create_test_db();
        let mut processor = BatchProcessor::new(&db)
            .with_config(BatchConfig::new().with_batch_size(2).skip_failed(true));

        let input = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1050\t.\tA\tG\t.\t.\t.\nchr1\t1060\t.\tC\tT\t.\t.\t.\n";
        let output = Vec::new();

        let result = processor.process_stream(&input[..], output);
        assert!(result.is_ok());

        let stats = result.unwrap();
        assert!(stats.total > 0 || stats.failed > 0);
    }

    /// The output declares VCF 4.3, once and first, because the annotator's
    /// INFO values are percent-encoded, and defines the INFO fields it adds.
    #[test]
    fn test_batch_processor_process_stream_writes_vcf_4_3_header() {
        let db = create_test_db();
        let mut processor = BatchProcessor::new(&db);

        let input = b"##fileformat=VCFv4.2\n##source=x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1050\t.\tA\tG\t.\t.\t.\n";
        let mut output = Vec::new();
        processor.process_stream(&input[..], &mut output).unwrap();
        let out = String::from_utf8(output).unwrap();

        assert_eq!(out.lines().next(), Some(VCF_FILEFORMAT_LINE));
        assert_eq!(
            out.lines()
                .filter(|l| l.starts_with("##fileformat="))
                .count(),
            1
        );
        for header in generate_info_header_lines() {
            assert!(out.lines().any(|l| l == header), "missing {header}");
        }
        assert!(out.lines().any(|l| l == "##source=x"));
    }

    /// An input that already defines an annotation INFO field (here `ANN`,
    /// as a previously annotated file does) gets one definition of it, not
    /// two, so the output still reads as VCF.
    #[test]
    fn test_batch_processor_process_stream_replaces_annotation_info_definitions() {
        use crate::vcf::parse_vcf_string;

        let db = create_test_db();
        let mut processor = BatchProcessor::new(&db);

        let input = b"##fileformat=VCFv4.3\n##INFO=<ID=ANN,Number=.,Type=String,Description=\"old\">\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1050\t.\tA\tG\t.\t.\t.\n";
        let mut output = Vec::new();
        processor.process_stream(&input[..], &mut output).unwrap();
        let out = String::from_utf8(output).unwrap();

        for header in generate_info_header_lines() {
            assert_eq!(out.lines().filter(|l| *l == header).count(), 1, "{header}");
        }
        assert_eq!(
            out.lines()
                .filter(|l| l.starts_with("##INFO=<ID=ANN,"))
                .count(),
            1
        );
        assert!(out
            .lines()
            .any(|l| l == "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">"));
        let records: Vec<_> = parse_vcf_string(&out)
            .unwrap()
            .records()
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(records.len(), 1);
    }

    #[test]
    fn test_batch_processor_process_stream_empty() {
        let db = create_test_db();
        let mut processor = BatchProcessor::new(&db);

        let input = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let mut output = Vec::new();

        let stats = processor.process_stream(&input[..], &mut output).unwrap();
        assert_eq!(stats.total, 0);
        assert_eq!(stats.failed, 0);
        assert!(String::from_utf8(output)
            .unwrap()
            .lines()
            .all(|line| line.starts_with('#')));
    }

    #[test]
    fn test_batch_processor_process_stream_with_invalid_lines() {
        let db = create_test_db();
        let mut processor =
            BatchProcessor::new(&db).with_config(BatchConfig::new().skip_failed(true));

        // Include an invalid line
        let input = b"##header\nchr1\tinvalidpos\t.\tA\tG\t.\t.\t.\nchr1\t1050\t.\tA\tG\t.\t.\t.\n";
        let output = Vec::new();

        let result = processor.process_stream(&input[..], output);
        assert!(result.is_ok());

        let stats = result.unwrap();
        assert!(stats.failed > 0);
    }

    #[test]
    fn test_batch_processor_process_stream_skip_empty_lines() {
        let db = create_test_db();
        let mut processor = BatchProcessor::new(&db);

        let input = b"##header\n\n\nchr1\t1050\t.\tA\tG\t.\t.\t.\n\n";
        let output = Vec::new();

        let result = processor.process_stream(&input[..], output);
        assert!(result.is_ok());
    }
}
