//! Batch processing for VCF files
//!
//! This module provides efficient batch processing of VCF records,
//! supporting streaming, parallel processing, and memory-efficient operations.

use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::error::FerroError;
use crate::reference::loader::TranscriptDb;

use super::annotate::{
    generate_info_header_lines, is_annotation_info_header_line, VcfAnnotator, VCF_FILEFORMAT_LINE,
};
use super::record::VcfRecord;

/// Statistics from batch processing
#[derive(Debug, Clone, Default)]
pub struct BatchStats {
    /// Total records processed
    pub total: usize,
    /// Successfully annotated records
    pub annotated: usize,
    /// Records that failed annotation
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
    /// The output starts with [`VCF_FILEFORMAT_LINE`] and the annotation INFO
    /// definitions, followed by the input's other header lines. An input
    /// definition of one of the annotation INFO fields is replaced by the
    /// generated one rather than repeated.
    pub fn process_stream<R: Read, W: Write>(
        &mut self,
        reader: R,
        writer: W,
    ) -> Result<BatchStats, FerroError> {
        let buf_reader = BufReader::new(reader);
        let mut buf_writer = BufWriter::new(writer);

        let mut batch = Vec::with_capacity(self.config.batch_size);

        // The output declares VCF 4.3 because the INFO values the annotator
        // writes are percent-encoded, and defines the fields it adds. The
        // input's own `##fileformat=` line is replaced rather than repeated.
        writeln!(buf_writer, "{}", VCF_FILEFORMAT_LINE)?;
        for header in generate_info_header_lines() {
            writeln!(buf_writer, "{}", header)?;
        }

        for line in buf_reader.lines() {
            let line = line?;

            if line.starts_with('#') {
                // Pass through the other header lines
                if !line.starts_with("##fileformat=") && !is_annotation_info_header_line(&line) {
                    writeln!(buf_writer, "{}", line)?;
                }
                continue;
            }

            // Empty lines are valid in VCF files and are silently skipped.
            // This matches the behavior of most VCF parsers (bcftools, htslib).
            if line.is_empty() {
                continue;
            }

            // Parse record
            let record = match parse_vcf_line(&line) {
                Ok(r) => r,
                Err(e) => {
                    if !self.config.skip_failed {
                        return Err(e);
                    }
                    // Store error for reporting even when skipping
                    self.stats.record_error(&e);
                    continue;
                }
            };

            batch.push(record);

            // Process batch when full
            if batch.len() >= self.config.batch_size {
                self.write_batch(&batch, &mut buf_writer)?;

                // Report progress
                if let Some(ref callback) = self.config.progress {
                    callback(self.stats.total, 0); // 0 = unknown total
                }

                batch.clear();
            }
        }

        // Process remaining records
        if !batch.is_empty() {
            self.write_batch(&batch, &mut buf_writer)?;
        }

        buf_writer.flush()?;
        Ok(self.stats.clone())
    }

    /// Write a batch of records to the writer
    fn write_batch<W: Write>(
        &mut self,
        records: &[VcfRecord],
        writer: &mut W,
    ) -> Result<(), FerroError> {
        let results = self.process_batch(records);

        for (result, original) in results.iter().zip(records.iter()) {
            match result {
                Ok(annotated) => {
                    writeln!(writer, "{}", annotated)?;
                }
                Err(_) => {
                    if !self.config.skip_failed {
                        // Write original if not skipping failed
                        writeln!(writer, "{}", original)?;
                    }
                }
            }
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

/// Parse a single VCF line into a record
fn parse_vcf_line(line: &str) -> Result<VcfRecord, FerroError> {
    use crate::reference::transcript::GenomeBuild;

    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 5 {
        return Err(FerroError::Parse {
            msg: "Invalid VCF line: not enough fields".to_string(),
            pos: 0,
            diagnostic: None,
        });
    }

    let chrom = fields[0].to_string();
    let pos: u64 = fields[1].parse().map_err(|_| FerroError::Parse {
        msg: "Invalid position".to_string(),
        pos: 0,
        diagnostic: None,
    })?;
    let id = if fields[2] == "." {
        None
    } else {
        Some(fields[2].to_string())
    };
    let reference = fields[3].to_string();
    let alternate: Vec<String> = fields[4].split(',').map(|s| s.to_string()).collect();

    Ok(VcfRecord {
        chrom,
        pos,
        id,
        reference,
        alternate,
        quality: None,
        filter: None,
        info: Default::default(),
        format: None,
        samples: Vec::new(),
        genome_build: GenomeBuild::GRCh38,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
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

    #[test]
    fn test_parse_vcf_line() {
        let line = "chr1\t12345\t.\tA\tG\t.\t.\t.";
        let record = parse_vcf_line(line).unwrap();
        assert_eq!(record.chrom, "chr1");
        assert_eq!(record.pos, 12345);
        assert_eq!(record.reference, "A");
        assert_eq!(record.alternate, vec!["G"]);
    }

    #[test]
    fn test_parse_vcf_line_multiallelic() {
        let line = "chr1\t12345\trs123\tA\tG,C\t.\t.\t.";
        let record = parse_vcf_line(line).unwrap();
        assert_eq!(record.id, Some("rs123".to_string()));
        assert_eq!(record.alternate, vec!["G", "C"]);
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

    // ===== parse_vcf_line Extended Tests =====

    #[test]
    fn test_parse_vcf_line_too_few_fields() {
        let line = "chr1\t12345\t.\tA";
        let result = parse_vcf_line(line);
        let Err(FerroError::Parse { msg, .. }) = &result else {
            panic!("expected `Err(FerroError::Parse {{ msg, .. }})`, got {result:?}");
        };
        assert!(msg.contains("not enough fields"));
    }

    #[test]
    fn test_parse_vcf_line_invalid_position() {
        let line = "chr1\tnotanumber\t.\tA\tG";
        let result = parse_vcf_line(line);
        let Err(FerroError::Parse { msg, .. }) = &result else {
            panic!("expected `Err(FerroError::Parse {{ msg, .. }})`, got {result:?}");
        };
        assert!(msg.contains("Invalid position"));
    }

    #[test]
    fn test_parse_vcf_line_with_id() {
        let line = "chr1\t12345\trs12345\tA\tG";
        let record = parse_vcf_line(line).unwrap();
        assert_eq!(record.id, Some("rs12345".to_string()));
    }

    #[test]
    fn test_parse_vcf_line_deletion() {
        let line = "chr1\t12345\t.\tATG\tA";
        let record = parse_vcf_line(line).unwrap();
        assert_eq!(record.reference, "ATG");
        assert_eq!(record.alternate, vec!["A"]);
    }

    #[test]
    fn test_parse_vcf_line_insertion() {
        let line = "chr1\t12345\t.\tA\tATGC";
        let record = parse_vcf_line(line).unwrap();
        assert_eq!(record.reference, "A");
        assert_eq!(record.alternate, vec!["ATGC"]);
    }

    #[test]
    fn test_parse_vcf_line_symbolic_alt() {
        let line = "chr1\t12345\t.\tA\t<DEL>";
        let record = parse_vcf_line(line).unwrap();
        assert_eq!(record.alternate, vec!["<DEL>"]);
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

        let input = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n";
        let output = Vec::new();

        let result = processor.process_stream(&input[..], output);
        assert!(result.is_ok());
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
