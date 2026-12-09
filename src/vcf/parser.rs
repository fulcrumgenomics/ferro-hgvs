//! VCF file parsing using noodles-vcf
//!
//! This module provides utilities for parsing VCF files into VcfRecord types.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use noodles_vcf as nvcf;
use nvcf::variant::record::{AlternateBases, Filters, Ids};

use crate::error::FerroError;
use crate::reference::transcript::GenomeBuild;

use super::record::{encode_bare_percent, percent_encode_info_value, InfoValue, VcfRecord};

/// A parsed VCF file header
#[derive(Debug, Clone)]
pub struct VcfHeader {
    /// Contigs defined in the header (##contig lines)
    pub contigs: Vec<String>,
    /// Sample names from the header line
    pub samples: Vec<String>,
    /// Raw header for reference
    inner: nvcf::Header,
}

impl VcfHeader {
    /// Get the number of samples in the VCF
    pub fn sample_count(&self) -> usize {
        self.samples.len()
    }

    /// Check if a contig is defined in the header
    pub fn has_contig(&self, name: &str) -> bool {
        self.contigs.iter().any(|c| c == name)
    }
}

/// VCF file reader that yields VcfRecord instances
pub struct VcfReader<R> {
    inner: nvcf::io::Reader<R>,
    header: VcfHeader,
    genome_build: GenomeBuild,
    line_buffer: String,
}

impl<R: BufRead> VcfReader<R> {
    /// Create a new VCF reader from a buffered reader
    pub fn new(reader: R) -> Result<Self, FerroError> {
        let mut inner = nvcf::io::Reader::new(reader);
        let noodles_header = inner.read_header().map_err(|e| FerroError::Io {
            msg: format!("Failed to parse VCF header: {}", e),
        })?;

        // Extract contig names
        let contigs: Vec<String> = noodles_header
            .contigs()
            .keys()
            .map(|k| k.to_string())
            .collect();

        // Extract sample names
        let samples: Vec<String> = noodles_header
            .sample_names()
            .iter()
            .map(|s| s.to_string())
            .collect();

        let header = VcfHeader {
            contigs,
            samples,
            inner: noodles_header,
        };

        Ok(Self {
            inner,
            header,
            genome_build: GenomeBuild::default(),
            line_buffer: String::new(),
        })
    }

    /// Get a reference to the parsed header
    pub fn header(&self) -> &VcfHeader {
        &self.header
    }

    /// Set the genome build for parsed records
    pub fn with_genome_build(mut self, build: GenomeBuild) -> Self {
        self.genome_build = build;
        self
    }

    /// Read the next VCF record
    pub fn read_record(&mut self) -> Result<Option<VcfRecord>, FerroError> {
        let io_error = |e: std::io::Error| FerroError::Io {
            msg: format!("Failed to parse VCF record: {}", e),
        };
        // Keep the original text for output, shielding pre-4.3 literal percent
        // signs before noodles can decode them (see `parse_raw_record`).
        self.line_buffer.clear();
        let line = &mut self.line_buffer;
        if self.inner.get_mut().read_line(line).map_err(io_error)? == 0 {
            return Ok(None); // EOF
        }
        let line = vcf_data_line_without_terminator(line).map_err(io_error)?;
        // Unlike annotation's line parser, the file reader requires a complete
        // record. noodles treats premature EOF more leniently than EOL.
        if line.split('\t').take(8).count() < 8 {
            return Err(io_error(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "VCF record requires at least 8 fixed columns",
            )));
        }
        let version = self.header.inner.file_format();
        let raw = parse_raw_record(line, (version.major(), version.minor())).map_err(io_error)?;
        let record = convert_raw_record(
            &raw,
            line,
            &self.header.inner,
            self.genome_build,
            (version.major(), version.minor()),
            RecordConversionMode::Typed,
        )?;
        // Retain existing parse errors, such as POS 0, before field validation.
        validate_vcf_required_fields(line).map_err(|error| {
            io_error(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                error.to_string(),
            ))
        })?;
        Ok(Some(record))
    }

    /// Iterate over all records in the VCF file
    pub fn records(self) -> VcfRecordIterator<R> {
        VcfRecordIterator {
            reader: self,
            done: false,
        }
    }
}

/// Open a VCF file from a path
pub fn open_vcf<P: AsRef<Path>>(path: P) -> Result<VcfReader<BufReader<File>>, FerroError> {
    let file = File::open(path.as_ref()).map_err(|e| FerroError::Io {
        msg: format!("Failed to open VCF file: {}", e),
    })?;
    VcfReader::new(BufReader::new(file))
}

/// Parse VCF from a string
pub fn parse_vcf_string(vcf_content: &str) -> Result<VcfReader<BufReader<&[u8]>>, FerroError> {
    let reader = BufReader::new(vcf_content.as_bytes());
    VcfReader::new(reader)
}

/// Read the header lines from `reader`, leaving it at the first data line.
///
/// Returns the header lines, without their line terminators, and the number
/// of input lines read, which also counts the blank lines skipped, so a
/// caller can number the data lines after them.
///
/// As htslib reads a VCF header, the header is every leading line that
/// starts with `#`, up to and including the `#CHROM` line (the first that
/// starts with a single `#`), and a blank line before or among them is
/// skipped rather than ending the header. Blank lines between the header
/// and the first data line are skipped too. A reader whose first non-blank
/// line is not a header line yields no header lines, so header-less input
/// can be read on from the same reader.
///
/// Blank lines must use LF or CRLF. A CR outside a CRLF terminator in a blank
/// or header line, including a CR at EOF, returns
/// [`std::io::ErrorKind::InvalidData`]. Header text without a terminator at EOF
/// is accepted if it contains no CR. On success the first data line remains
/// unread; on error the reader may have consumed malformed header text and must
/// not be resumed as though header reading succeeded.
pub fn read_header_lines<R: BufRead + ?Sized>(
    reader: &mut R,
) -> std::io::Result<(Vec<String>, usize)> {
    read_header_lines_with_eof(reader).map(|(lines, lines_read, _)| (lines, lines_read))
}

/// Read header lines as [`read_header_lines`] does, also reporting observed EOF.
///
/// Returns `(header_lines, lines_read, at_eof)`. When `at_eof` is true, callers
/// can skip record reading without another read, which may block on a terminal.
/// An unterminated final header line also reports EOF, without probing again.
/// The line-count, header-validation and unread-first-data-line rules are the
/// same as [`read_header_lines`].
pub fn read_header_lines_with_eof<R: BufRead + ?Sized>(
    reader: &mut R,
) -> std::io::Result<(Vec<String>, usize, bool)> {
    let mut lines = Vec::new();
    let mut lines_read = 0;
    let mut in_header = true;
    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            return Ok((lines, lines_read, true));
        }
        // Consume CR separately so CRLF is independent of buffer boundaries.
        if buf.first() == Some(&b'\r') {
            reader.consume(1);
            if reader.fill_buf()?.first() != Some(&b'\n') {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    "Invalid VCF line ending: CR must be followed by LF",
                ));
            }
            reader.consume(1);
            lines_read += 1;
            continue;
        }
        let blank = buf.starts_with(b"\n");
        if !blank && !(in_header && buf.first() == Some(&b'#')) {
            return Ok((lines, lines_read, false));
        }
        let mut line = String::new();
        reader.read_line(&mut line)?;
        lines_read += 1;
        if blank {
            continue;
        }
        // read_line already observed EOF if it returned text without LF.
        let at_eof = !line.ends_with('\n');
        if !at_eof {
            line.pop();
            if line.ends_with('\r') {
                line.pop();
            }
        }
        if line.contains('\r') {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "Invalid VCF line ending: CR must be followed by LF",
            ));
        }
        in_header = line.starts_with("##");
        lines.push(line);
        if at_eof {
            return Ok((lines, lines_read, true));
        }
    }
}

/// Return the declared VCF `(major, minor)` version from raw header lines.
/// Headerless input or an unrecognizable declaration defaults to 4.3, preserving
/// the escaped-text convention of [`super::annotate_info_column`].
pub fn input_vcf_version<S: AsRef<str>>(header_lines: &[S]) -> (u32, u32) {
    header_lines
        .iter()
        .find_map(|line| {
            let version = line.as_ref().strip_prefix("##fileformat=VCFv")?;
            let (major, minor) = version.split_once('.')?;
            Some((major.parse().ok()?, minor.parse().ok()?))
        })
        .unwrap_or((4, 3))
}

/// Remove one LF or CRLF terminator and reject remaining CR/LF before field parsing.
fn vcf_data_line_without_terminator(line: &str) -> std::io::Result<&str> {
    let line = match line.strip_suffix('\n') {
        Some(line) => line.strip_suffix('\r').unwrap_or(line),
        None => line,
    };
    if line.contains('\r') {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "Invalid VCF line ending: stray carriage return",
        ));
    }
    if line.contains('\n') {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "Invalid VCF line ending: stray line feed",
        ));
    }
    Ok(line)
}

/// Reject empty CHROM, REF or ALT members before annotation or raw-row fallback.
///
/// Missing columns are left to the parser's column-count diagnostic. ALT `.` and
/// reserved alleles such as `<DEL>` or `*` remain valid. This check is separate
/// from the permissive five-column parser used by other conversion callers.
pub fn validate_vcf_required_fields(line: &str) -> Result<(), FerroError> {
    let empty_field = line
        .split('\t')
        .take(5)
        .enumerate()
        .find_map(|(index, value)| match index {
            0 if value.is_empty() => Some("CHROM"),
            3 if value.is_empty() => Some("REF"),
            4 if value.split(',').any(str::is_empty) => Some("ALT"),
            _ => None,
        });
    if let Some(field) = empty_field {
        return Err(FerroError::Parse {
            msg: format!("Invalid VCF line: {field} must not be empty"),
            pos: 0,
            diagnostic: None,
        });
    }
    Ok(())
}

/// Parses VCF data lines one at a time into typed [`VcfRecord`]s, against the
/// header lines read before them.
///
/// This is the line-at-a-time counterpart of [`VcfReader`], for streams read
/// line by line (such as [`BatchProcessor`]). A data line that both accept
/// becomes the same [`VcfRecord`] either way, QUAL, FILTER, INFO, FORMAT and
/// the samples included (#2300).
///
/// Unlike [`VcfReader`] it does not require a header, and it does not drop a
/// column it cannot type:
///
/// - When the header lines do not parse as a VCF header (there are none, or
///   there is no `#CHROM` line), each data line is read untyped: no INFO or
///   FORMAT key is defined, so every value keeps its text as written
///   (`AF=0.50` stays `0.50`, `AC=3,4` stays `3,4`), with literal percent
///   signs encoded for VCF 4.3+ according to the input version. Use
///   [`has_header`](Self::has_header) to learn whether this happened.
/// - A line whose values do not match the header's definitions (`DP=abc` for
///   an `Integer` `DP`) is read untyped in the same way.
/// - A line with fewer than the eight fixed columns is read with
///   [`parse_vcf_line_extended_with_build`](super::parse_vcf_line_extended_with_build),
///   which keeps every column such a line can have.
/// - A line a [`VcfRecord`] cannot hold even untyped is an error, rather than
///   a record missing columns: a `.` FORMAT with sample columns (as htslib
///   writes a record with samples but no FORMAT fields), an empty sample
///   column, a sample with more subfields than FORMAT keys, or repeated
///   INFO/FORMAT keys.
/// - Any other line the VCF reader rejects (POS 0, empty CHROM/REF/ALT members,
///   a QUAL that is not a number) is an error too.
///
/// A typed value keeps its meaning, not its text: the record is written
/// back through `VcfRecord`'s `Display`, which writes INFO in key order, QUAL
/// as an `f32` (`30.00` as `30`) and a typed number in its shortest form
/// (`DP=007` as `DP=7`, a FORMAT float through `f32`).
///
/// [`BatchProcessor`]: super::BatchProcessor
#[derive(Debug, Clone)]
pub struct VcfLineParser {
    /// The input's own header, when its header lines parse as one.
    header: Option<nvcf::Header>,
    /// A header with no definitions and no samples, for reading a line
    /// untyped. The reader keeps every sample column against it.
    untyped: nvcf::Header,
    input_version: (u32, u32),
    genome_build: GenomeBuild,
}

impl VcfLineParser {
    /// Build a parser from the input's header lines (the lines
    /// [`read_header_lines`] returns), tagging records with `genome_build`.
    pub fn new<S: AsRef<str>>(header_lines: &[S], genome_build: GenomeBuild) -> Self {
        let has_chrom_line = header_lines
            .iter()
            .any(|line| line.as_ref().starts_with("#CHROM"));
        let header = if has_chrom_line {
            let mut text = String::new();
            for line in header_lines {
                text.push_str(line.as_ref());
                text.push('\n');
            }
            text.parse::<nvcf::Header>().ok()
        } else {
            None
        };
        Self {
            header,
            input_version: input_vcf_version(header_lines),
            untyped: nvcf::Header::builder()
                .set_file_format(nvcf::header::FileFormat::new(4, 2))
                .build(),
            genome_build,
        }
    }

    /// Whether the header lines given to [`new`](Self::new) parsed as a VCF
    /// header, so data lines are typed by its definitions.
    pub fn has_header(&self) -> bool {
        self.header.is_some()
    }

    /// Parse one tab-separated data line, optionally ending in one LF or CRLF.
    ///
    /// Remaining carriage returns and line feeds are rejected before parsing any fields.
    /// See the [type documentation](Self) for how a line that does not match
    /// the header, or has fewer than eight columns, is read. Returns an error
    /// for a line the VCF reader rejects even untyped.
    pub fn parse_line(&self, line: &str) -> Result<VcfRecord, FerroError> {
        self.parse_line_with_mode(line, RecordConversionMode::Typed)
    }

    /// Parse for batch output, preserving scalar Character escape spelling without
    /// changing the decoded Character contract of the public readers.
    pub(super) fn parse_annotation_line(&self, line: &str) -> Result<VcfRecord, FerroError> {
        self.parse_line_with_mode(line, RecordConversionMode::Annotation)
    }

    /// Share column validation and untyped fallback across public and output-only parsing.
    fn parse_line_with_mode(
        &self,
        line: &str,
        mode: RecordConversionMode,
    ) -> Result<VcfRecord, FerroError> {
        let line = vcf_data_line_without_terminator(line).map_err(|error| FerroError::Parse {
            msg: error.to_string(),
            pos: 0,
            diagnostic: None,
        })?;
        validate_vcf_required_fields(line)?;
        let columns = line.split('\t').count();
        if columns < 8 {
            return super::line::parse_vcf_line_extended_with_build(line, self.genome_build)
                .and_then(|record| {
                    // The extended parser ignores a QUAL that is not a number;
                    // report it rather than drop it.
                    match line.split('\t').nth(5) {
                        Some(qual) if qual != "." && record.quality.is_none() => {
                            Err(FerroError::Parse {
                                msg: format!("Invalid QUAL '{qual}': not a number"),
                                pos: 0,
                                diagnostic: None,
                            })
                        }
                        _ => Ok(record),
                    }
                });
        }
        let raw = parse_raw_record(line, self.input_version).map_err(|e| FerroError::Parse {
            msg: format!("Invalid VCF line: {e}"),
            pos: 0,
            diagnostic: None,
        })?;
        if let Some(header) = &self.header {
            if let Ok(record) = convert_raw_record(
                &raw,
                line,
                header,
                self.genome_build,
                self.input_version,
                mode,
            ) {
                if holds_every_column(line, &record) {
                    return Ok(record);
                }
            }
        }
        let record = convert_raw_record(
            &raw,
            line,
            &self.untyped,
            self.genome_build,
            self.input_version,
            RecordConversionMode::Untyped,
        )
        .map_err(|e| match e {
            FerroError::Io { msg } => FerroError::Parse {
                msg,
                pos: 0,
                diagnostic: None,
            },
            e => e,
        })?;
        if holds_every_column(line, &record) {
            Ok(record)
        } else {
            Err(FerroError::Parse {
                msg: "VCF line has columns a typed record cannot hold \
                      (a `.` FORMAT with sample columns, an empty sample column, \
                      more sample subfields than FORMAT keys, or repeated INFO/FORMAT keys)"
                    .to_string(),
                pos: 0,
                diagnostic: None,
            })
        }
    }
}

/// Whether `record`, read from the data line `line` (eight or more columns),
/// holds every column of it: as many sample columns, no sample subfield
/// beyond the FORMAT keys, and every INFO entry under its own key.
fn holds_every_column(line: &str, record: &VcfRecord) -> bool {
    let columns: Vec<&str> = line.split('\t').collect();
    let held_columns = match &record.format {
        Some(_) => 9 + record.samples.len(),
        None => 8,
    };
    if held_columns != columns.len() {
        return false;
    }
    if columns.get(8).copied() != record.format.as_deref() {
        return false;
    }
    let format_keys = record.format.as_deref().map_or(0, |f| f.split(':').count());
    if columns
        .iter()
        .skip(9)
        .any(|sample| sample.is_empty() || sample.split(':').count() > format_keys)
    {
        return false;
    }
    let mut keys: Vec<&str> = columns[7]
        .split(';')
        .filter(|entry| !matches!(*entry, "" | "."))
        .map(|entry| entry.split_once('=').map_or(entry, |(key, _)| key))
        .collect();
    let entries = keys.len();
    keys.sort_unstable();
    keys.dedup();
    keys.len() == entries
}

/// Read a raw record, shielding literal percent signs in pre-4.3 values.
///
/// noodles decodes percent triplets in text values regardless of the input
/// version. Shield them before typed conversion can reject a literal `%FF` as
/// non-UTF-8. Numeric and GT values still go through their normal validation;
/// shielding cannot make an invalid percent-bearing number or genotype valid.
/// Keys and the first seven columns are unchanged. Callers retain `line` for
/// output encoding, rather than encoding this temporary representation again.
fn parse_raw_record(line: &str, input_version: (u32, u32)) -> std::io::Result<nvcf::Record> {
    let prepared = if input_version < (4, 3) && line.contains('%') {
        let mut text = String::with_capacity(line.len());
        let mut column = 0;
        let mut info_value = false;
        for c in line.chars() {
            match c {
                '\t' => {
                    column += 1;
                    info_value = false;
                }
                ';' if column == 7 => info_value = false,
                '=' if column == 7 => info_value = true,
                _ => {}
            }
            if c == '%' && ((column == 7 && info_value) || column >= 9) {
                text.push_str("%25");
            } else {
                text.push(c);
            }
        }
        std::borrow::Cow::Owned(text)
    } else {
        std::borrow::Cow::Borrowed(line)
    };
    let mut raw = nvcf::Record::default();
    let mut reader = nvcf::io::Reader::new(prepared.as_bytes());
    if reader.read_record(&mut raw)? == 0 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "empty",
        ));
    }
    Ok(raw)
}

/// Whether conversion exposes typed values or preserves spelling for annotation output.
#[derive(Clone, Copy, PartialEq, Eq)]
enum RecordConversionMode {
    Untyped,
    Typed,
    Annotation,
}

/// Convert a raw noodles record, read against `header`, to a [`VcfRecord`].
///
/// Shared by [`VcfReader`] and [`VcfLineParser`], so both type a line the same
/// way. `line` is the original text, before shielding pre-4.3 percent signs.
fn convert_raw_record(
    raw: &nvcf::Record,
    line: &str,
    header: &nvcf::Header,
    genome_build: GenomeBuild,
    input_version: (u32, u32),
    mode: RecordConversionMode,
) -> Result<VcfRecord, FerroError> {
    // noodles 0.73 indexes raw GT by character offset as though it were bytes.
    // Reject non-ASCII GT before entering that iterator, including on fallback.
    let raw_samples = raw.samples();
    let mut columns = raw_samples.as_ref().split('\t');
    let format = columns.next().unwrap_or_default();
    for sample in columns {
        if format
            .split(':')
            .zip(sample.split(':'))
            .any(|(key, value)| key == "GT" && !value.is_ascii())
        {
            return Err(FerroError::Io {
                msg: "Invalid VCF genotype: GT must be ASCII".to_string(),
            });
        }
    }
    let record = nvcf::variant::RecordBuf::try_from_variant_record(header, raw).map_err(|e| {
        FerroError::Io {
            msg: format!("Failed to parse VCF record: {}", e),
        }
    })?;
    let mut original_columns = line.splitn(9, '\t').skip(7);
    let original_info = original_columns.next().unwrap_or_default();
    let original_samples = original_columns.next().unwrap_or_default();
    convert_record(
        &record,
        original_info,
        original_samples,
        genome_build,
        header,
        input_version,
        mode,
    )
}

/// Iterator over VCF records
pub struct VcfRecordIterator<R> {
    reader: VcfReader<R>,
    done: bool,
}

impl<R: BufRead> Iterator for VcfRecordIterator<R> {
    type Item = Result<VcfRecord, FerroError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }

        match self.reader.read_record() {
            Ok(Some(record)) => Some(Ok(record)),
            Ok(None) => {
                self.done = true;
                None
            }
            Err(e) => {
                self.done = true;
                Some(Err(e))
            }
        }
    }
}

/// Convert a noodles VCF record to our VcfRecord type
fn convert_record(
    record: &nvcf::variant::RecordBuf,
    raw_info: &str,
    raw_samples: &str,
    genome_build: GenomeBuild,
    header: &nvcf::Header,
    input_version: (u32, u32),
    mode: RecordConversionMode,
) -> Result<VcfRecord, FerroError> {
    // Chromosome
    let chrom = record.reference_sequence_name().to_string();

    // Position (noodles uses 1-based positions)
    let pos = record
        .variant_start()
        .map(|p| p.get() as u64)
        .ok_or_else(|| FerroError::Io {
            msg: "Missing position in VCF record".to_string(),
        })?;

    // ID field
    let id = {
        let ids = record.ids();
        if ids.is_empty() {
            None
        } else {
            Some(
                ids.iter()
                    .map(|id| id.to_string())
                    .collect::<Vec<_>>()
                    .join(";"),
            )
        }
    };

    // Reference allele
    let reference = record.reference_bases().to_string();

    // Alternate alleles
    let alternate: Vec<String> = record
        .alternate_bases()
        .iter()
        .map(|a| match a {
            Ok(allele) => allele.to_string(),
            Err(_) => ".".to_string(),
        })
        .collect();

    // Quality score
    let quality = record.quality_score();

    // Filter: `PASS` is kept as `Some("PASS")`, and `None` is a missing
    // FILTER (`.`), so `VcfRecord`'s `Display` writes back what was read.
    let filter = {
        let filters = record.filters();
        if filters.is_pass() {
            Some("PASS".to_string())
        } else {
            let filter_strs: Vec<_> = filters
                .iter(header)
                .filter_map(|f| f.ok())
                .map(|filter| filter.to_string())
                .collect();
            if filter_strs.is_empty() {
                None
            } else {
                Some(filter_strs.join(";"))
            }
        }
    };

    // INFO fields retain typed meanings; strings, arrays and annotation-only
    // Character conversion retain source escaping (see `convert_info_value`).
    // Genuinely unknown keys and the untyped fallback retain raw text, with
    // percent signs encoded according to the input version.
    let raw_values: std::collections::HashMap<&str, &str> = raw_info
        .split(';')
        .filter_map(|field| field.split_once('='))
        .collect();
    let mut info = std::collections::HashMap::new();
    for (key, value) in record.info().as_ref() {
        let raw = raw_values.get(key.as_str()).copied();
        // noodles gives unknown keys an empty default map; reserved keys have
        // a version-specific definition even when no header line declares them.
        let defined = mode != RecordConversionMode::Untyped && (header.infos().contains_key(key.as_str()) ||
            !nvcf::header::record::value::Map::<nvcf::header::record::value::map::Info>::from(
                (header.file_format(), key.as_str())).description().is_empty());
        let info_value = match (value, raw) {
            (_, Some(raw)) if !defined => InfoValue::String(
                super::record::encode_retained_info_value(raw, input_version),
            ),
            (Some(v), raw) => convert_info_value(v, raw, input_version, mode),
            // A missing value (`DP=.`) is not a flag: keep the `.`.
            (None, Some(raw)) => InfoValue::String(raw.to_string()),
            (None, None) => InfoValue::Flag,
        };
        info.insert(key.to_string(), info_value);
    }

    // FORMAT keys (e.g. "GT:DP:GQ") and per-sample values.
    let samples_buf = record.samples();
    let format_keys: Vec<String> = samples_buf
        .keys()
        .as_ref()
        .iter()
        .map(|k| k.to_string())
        .collect();

    let format = if format_keys.is_empty() {
        None
    } else {
        Some(format_keys.join(":"))
    };

    // One map per sample column, in sample-column order (matching the header's
    // `sample_names()`), keyed by FORMAT field name. A field whose value is
    // missing (`.`) or absent from a short sample column is omitted from the
    // map, keeping the maps minimal. On output, `VcfRecord`'s `Display` walks
    // every FORMAT key and re-materializes any omitted key as an explicit `.`
    // placeholder. This is VCF-semantically equivalent but not byte-identical:
    // an interior missing scalar round-trips verbatim (`./.:.:.`), whereas a
    // trailing-absent field from a ragged/short sample column is re-emitted as
    // a `.` rather than dropped (e.g. input `1/1` under `GT:DP:GQ` renders back
    // as `1/1:.:.`).
    //
    // A FORMAT key the header does not define has no type, so its value is
    // kept as written in the sample column, as for INFO.
    let raw_sample_columns: Vec<&str> = raw_samples.split('\t').skip(1).collect();
    let samples: Vec<std::collections::HashMap<String, String>> = samples_buf
        .values()
        .enumerate()
        .map(|(i, sample)| {
            let raw_fields: Vec<&str> = raw_sample_columns
                .get(i)
                .map_or_else(Vec::new, |column| column.split(':').collect());
            sample
                .keys()
                .as_ref()
                .iter()
                .zip(sample.values())
                .enumerate()
                .filter_map(|(j, (key, value))| {
                    let raw = raw_fields.get(j).copied().filter(|raw| *raw != ".");
                    match raw {
                        Some(raw)
                            if key == "GT"
                                && input_version >= (4, 4)
                                && raw.starts_with(['|', '/']) =>
                        {
                            Some((key.to_string(), raw.to_string()))
                        }
                        Some(raw) if !header.formats().contains_key(key.as_str()) => Some((
                            key.to_string(),
                            encode_bare_percent(raw, input_version).into_owned(),
                        )),
                        _ => value.as_ref().map(|v| {
                            (
                                key.to_string(),
                                format_sample_value(key, v, raw, input_version),
                            )
                        }),
                    }
                })
                .collect()
        })
        .collect();

    Ok(VcfRecord {
        chrom,
        pos,
        id,
        reference,
        alternate,
        quality,
        filter,
        info,
        format,
        samples,
        genome_build,
    })
}

/// Convert a noodles INFO value to our InfoValue type
///
/// noodles percent-decodes string and character values on read. A
/// [`InfoValue::Character`] stays decoded for public readers and is encoded
/// again when written (see its `Display`). Only the private annotation-output
/// mode uses [`InfoValue::String`] when needed to retain its source escaping.
/// A character array is held encoded like a string array. An
/// [`InfoValue::String`] or [`InfoValue::StringArray`] holds the text as
/// written to the file instead, like the values the annotator adds, so
/// `VcfRecord`'s `Display` writes each unchanged: a decoded `=`, `;` or `,`
/// would otherwise end the value early. That text comes from `raw`, the value
/// as it appears in the record's INFO column, through [`encode_raw_info_value`]
/// rather than by re-encoding the decoded value: re-encoding cannot restore an
/// escape for a character [`percent_encode_info_value`] leaves literal, such
/// as `%7C` for a `|` inside one ANN subfield, which would otherwise come back
/// as an extra ANN field. Without `raw` the decoded value is re-encoded.
///
/// A float is read from `raw` as an `f64` where it can be, since noodles
/// holds it as an `f32` and widening that prints `0.1` as
/// `0.10000000149011612`; otherwise it is widened through its shortest `f32`
/// text. An array with a missing element (`AF=0.1,.`) is held as an
/// [`InfoValue::StringArray`] that keeps the `.`, so a `Number=A` or
/// `Number=R` list stays aligned with its alleles: the numeric arrays cannot
/// hold a missing element.
fn convert_info_value(
    value: &nvcf::variant::record_buf::info::field::Value,
    raw: Option<&str>,
    input_version: (u32, u32),
    mode: RecordConversionMode,
) -> InfoValue {
    use nvcf::variant::record_buf::info::field::value::Array;
    use nvcf::variant::record_buf::info::field::Value;

    // The raw text of each array element, when it lines up with the typed
    // elements.
    let raw_elements = |len: usize| -> Option<Vec<&str>> {
        let elements: Vec<&str> = raw?.split(',').collect();
        (elements.len() == len).then_some(elements)
    };

    match value {
        Value::Integer(v) => InfoValue::Integer(*v as i64),
        Value::Float(v) => InfoValue::Float(float_value(*v, raw)),
        Value::Flag => InfoValue::Flag,
        Value::Character(v) => {
            let character = InfoValue::Character(*v);
            match raw {
                // Output-only conversion retains case and redundant escapes;
                // public readers always expose the decoded Character instead.
                Some(raw) if mode == RecordConversionMode::Annotation => {
                    let encoded = encode_raw_info_value(raw, input_version);
                    if encoded == character.to_string() {
                        character
                    } else {
                        InfoValue::String(encoded)
                    }
                }
                _ => character,
            }
        }
        Value::String(v) => InfoValue::String(raw.map_or_else(
            || percent_encode_info_value(v),
            |raw| encode_raw_info_value(raw, input_version),
        )),
        Value::Array(Array::Integer(vals)) => {
            if vals.iter().all(Option::is_some) {
                InfoValue::IntegerArray(vals.iter().flatten().map(|&i| i as i64).collect())
            } else {
                InfoValue::StringArray(missing_as_dot(
                    vals.iter().map(|v| v.map(|i| i.to_string())),
                ))
            }
        }
        Value::Array(Array::Float(vals)) => {
            let raws = raw_elements(vals.len());
            let element = |i: usize| raws.as_ref().map(|r| r[i]);
            if vals.iter().all(Option::is_some) {
                InfoValue::FloatArray(
                    vals.iter()
                        .flatten()
                        .enumerate()
                        .map(|(i, &f)| float_value(f, element(i)))
                        .collect(),
                )
            } else {
                InfoValue::StringArray(missing_as_dot(
                    vals.iter()
                        .enumerate()
                        .map(|(i, v)| v.map(|f| float_value(f, element(i)).to_string())),
                ))
            }
        }
        Value::Array(Array::Character(vals)) => {
            let chars = match raw_elements(vals.len()) {
                Some(raws) => raws
                    .into_iter()
                    .map(|raw| encode_raw_info_value(raw, input_version))
                    .collect(),
                None => missing_as_dot(
                    vals.iter()
                        .map(|v| v.map(|c| percent_encode_info_value(&c.to_string()))),
                ),
            };
            InfoValue::StringArray(chars)
        }
        Value::Array(Array::String(vals)) => {
            let strs: Vec<String> = match raw_elements(vals.len()) {
                Some(raws) => raws
                    .into_iter()
                    .map(|raw| encode_raw_info_value(raw, input_version))
                    .collect(),
                None => missing_as_dot(
                    vals.iter()
                        .map(|v| v.as_deref().map(percent_encode_info_value)),
                ),
            };
            InfoValue::StringArray(strs)
        }
    }
}

/// An INFO float as an `f64`: parsed from `raw`, its text as written, when
/// that is a number, otherwise `value` widened through its shortest `f32`
/// text, so `0.1` stays `0.1`.
fn float_value(value: f32, raw: Option<&str>) -> f64 {
    raw.and_then(|raw| raw.parse::<f64>().ok())
        .filter(|parsed| *parsed as f32 == value || (parsed.is_nan() && value.is_nan()))
        .unwrap_or_else(|| value.to_string().parse().unwrap_or(value as f64))
}

/// Array elements as text, a missing element as `.`.
fn missing_as_dot(elements: impl Iterator<Item = Option<String>>) -> Vec<String> {
    elements
        .map(|v| v.unwrap_or_else(|| ".".to_string()))
        .collect()
}

/// Encode one INFO value as written in the input line for VCF 4.3 output.
///
/// In VCF 4.3+ the `%XX` escapes in `raw` are kept as written, so `%7C` stays
/// `%7C`; earlier versions escape even those percent signs. A reserved character
/// the input wrote literally, which a VCF 4.2
/// file may do (`=`, or `,` in a `Number=1` value), is encoded as
/// [`percent_encode_info_value`] would, as is a `%` that does not start an
/// escape.
fn encode_raw_info_value(raw: &str, input_version: (u32, u32)) -> String {
    let bytes = raw.as_bytes();
    let mut out = String::with_capacity(raw.len());
    let mut start = 0;
    for (i, c) in raw.char_indices() {
        let is_escape = input_version >= (4, 3)
            && c == '%'
            && bytes.get(i + 1).is_some_and(u8::is_ascii_hexdigit)
            && bytes.get(i + 2).is_some_and(u8::is_ascii_hexdigit);
        if is_escape || !matches!(c, '%' | ';' | '=' | ',' | '\r' | '\n' | '\t') {
            continue;
        }
        out.push_str(&raw[start..i]);
        out.push_str(&percent_encode_info_value(&raw[i..i + c.len_utf8()]));
        start = i + c.len_utf8();
    }
    out.push_str(&raw[start..]);
    out
}

/// Format a per-sample FORMAT field value as canonical VCF text.
///
/// Mirrors noodles' own sample-value writer: scalars use their natural string
/// form, arrays are comma-joined with missing elements rendered as `.`, and
/// genotypes are rendered VCF 4.0/4.3-style (see [`format_genotype`]). Raw FT
/// text keeps literal semicolons between filter codes while escaping each code.
fn format_sample_value(
    key: &str,
    value: &nvcf::variant::record_buf::samples::sample::Value,
    raw: Option<&str>,
    input_version: (u32, u32),
) -> String {
    use nvcf::variant::record_buf::samples::sample::value::Array;
    use nvcf::variant::record_buf::samples::sample::Value;

    // noodles decodes percent triplets even in 4.2 FORMAT strings. Use the
    // original text so literal percent signs and existing escapes stay distinct.
    let encode_component =
        |text: &str| encode_raw_info_value(text, input_version).replace(':', "%3A");
    let encode_raw = |text: &str| {
        if key == "FT" {
            // Split the source text, not decoded values: %3B is part of a code.
            text.split(';')
                .map(encode_component)
                .collect::<Vec<_>>()
                .join(";")
        } else {
            encode_component(text)
        }
    };
    if let Some(raw) = raw {
        match value {
            Value::Character(_) | Value::String(_) => return encode_raw(raw),
            Value::Array(Array::Character(_) | Array::String(_)) => {
                return raw.split(',').map(encode_raw).collect::<Vec<_>>().join(",");
            }
            _ => {}
        }
    }

    /// Render an array of optional scalars, joining with `,` and rendering
    /// missing elements as `.`.
    fn join_array<T: std::fmt::Display>(values: &[Option<T>]) -> String {
        values
            .iter()
            .map(|v| {
                v.as_ref()
                    .map_or_else(|| ".".to_string(), |x| x.to_string())
            })
            .collect::<Vec<_>>()
            .join(",")
    }

    /// noodles percent-decodes a string or character value on read; encode
    /// it again, including `:`, which separates sample fields.
    fn encode(value: &str) -> String {
        percent_encode_info_value(value).replace(':', "%3A")
    }

    match value {
        Value::Integer(v) => v.to_string(),
        Value::Float(v) => v.to_string(),
        Value::Character(v) => encode(&v.to_string()),
        Value::String(v) => encode(v),
        Value::Genotype(genotype) => format_genotype(genotype),
        Value::Array(array) => match array {
            Array::Integer(values) => join_array(values),
            Array::Float(values) => join_array(values),
            Array::Character(values) => join_array(
                &values
                    .iter()
                    .map(|v| v.map(|c| encode(&c.to_string())))
                    .collect::<Vec<_>>(),
            ),
            Array::String(values) => join_array(
                &values
                    .iter()
                    .map(|v| v.as_deref().map(encode))
                    .collect::<Vec<_>>(),
            ),
        },
    }
}

/// Render a genotype value as VCF 4.0/4.3-style text (e.g. `0/1`, `0|1`,
/// `./.`, `0|1|2`).
///
/// The first allele contributes only its position (a missing position is `.`);
/// each subsequent allele contributes its phasing separator (`|` phased, `/`
/// unphased) followed by its position. This matches noodles' `write_genotype`
/// for file formats below VCF 4.4. Explicit first-allele phase markers in
/// newer input are retained from the raw GT before this formatter is called.
fn format_genotype(
    genotype: &nvcf::variant::record_buf::samples::sample::value::Genotype,
) -> String {
    use nvcf::variant::record::samples::series::value::genotype::Phasing;

    let mut rendered = String::new();
    for (i, allele) in genotype.as_ref().iter().enumerate() {
        if i > 0 {
            rendered.push(match allele.phasing() {
                Phasing::Phased => '|',
                Phasing::Unphased => '/',
            });
        }
        match allele.position() {
            Some(position) => rendered.push_str(&position.to_string()),
            None => rendered.push('.'),
        }
    }
    rendered
}

/// Split a multi-allelic VCF record into multiple bi-allelic records.
///
/// Per-sample `FORMAT`/genotype data is **dropped** from the split records. A
/// multi-allelic genotype encodes ALT alleles by their index into the original
/// `alternate` list (e.g. `1/2` references the first and second ALTs); once the
/// record is split so each output retains a single ALT, those indices no longer
/// reference the right allele. Re-indexing genotypes correctly is non-trivial
/// (and ambiguous for fields like `AD`/`PL` whose layout depends on the allele
/// count), and no caller relies on split-record sample data, so the safe,
/// minimal behavior is to clear `format`/`samples` rather than propagate the
/// original multi-allelic genotype verbatim into each bi-allelic record.
///
/// Per-allele **INFO** fields (`Number=A`/`R`/`G`, e.g. `AF=0.1,0.2`) are
/// allele-indexed in the same way and are **carried verbatim** into each
/// bi-allelic output — they are *not* subset to the retained ALT, so split-record
/// INFO is unreliable for per-allele keys (scalar `Number=1` fields such as `DP`
/// stay correct). Subsetting them correctly needs the header's `Number=` metadata,
/// which this record-only function does not have; callers needing accurate
/// per-allele INFO must re-derive it from the original multi-allelic record.
pub fn split_multiallelic(record: &VcfRecord) -> Vec<VcfRecord> {
    if !record.is_multiallelic() {
        return vec![record.clone()];
    }

    record
        .alternate
        .iter()
        .map(|alt| {
            let mut new_record = record.clone();
            new_record.alternate = vec![alt.clone()];
            // The original genotype's ALT indices are invalid after splitting;
            // drop per-sample data rather than emit miscalled genotypes.
            new_record.format = None;
            new_record.samples = Vec::new();
            new_record
        })
        .collect()
}

#[cfg(test)]
mod tests {
    fn round4_cr_header() -> [&'static str; 3] {
        [
            "##fileformat=VCFv4.3",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        ]
    }

    fn assert_round4_line_parser_cr_refusal(annotation: bool) {
        let fields = ["chr1", "1", ".", "A", "G", ".", "PASS", ".", "GT", "0/1"];
        let mut bad_lines = vec!["chr1\t1\t.\t\r\tG\t.\t.\t.".to_string()];
        for width in [5, 6, 7, 8, 10] {
            let mut columns = fields[..width].to_vec();
            columns[3] = "\r";
            bad_lines.push(format!("{}\n", columns.join("\t")));
        }
        bad_lines.extend([
            "chr1\t1\t.\tA\rC\tG\t.\tPASS\t.".to_string(),
            "chr1\t1\t.\tA\tG\r".to_string(),
            "chr1\t1\t.\tA\tG\t.\tPASS\t.\r".to_string(),
            "chr1\t1\t.\tA\tG\t.\tPASS\t.\r\r\n".to_string(),
            "chr1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/\r1\n".to_string(),
        ]);
        let header = round4_cr_header();
        let mut results = Vec::new();
        for headers in [&header[..], &[][..]] {
            let parser = VcfLineParser::new(headers, GenomeBuild::GRCh38);
            assert_eq!(parser.has_header(), !headers.is_empty());
            for line in &bad_lines {
                let result = if annotation {
                    parser.parse_annotation_line(line)
                } else {
                    parser.parse_line(line)
                };
                results.push((parser.has_header(), line, result));
            }
        }
        for (typed, line, result) in results {
            match result {
                Err(FerroError::Parse { msg, pos, diagnostic }) => {
                    assert_eq!(pos, 0);
                    assert!(diagnostic.is_none());
                    assert_eq!(msg, "Invalid VCF line ending: stray carriage return");
                }
                result => panic!(
                    "expected CR Parse refusal: annotation={annotation} typed={typed} {line:?}: {result:?}"
                ),
            }
        }
    }

    #[test]
    fn review_round4_public_line_parser_rejects_remaining_cr_before_short_or_full_parse() {
        assert_round4_line_parser_cr_refusal(false);
    }

    #[test]
    fn review_round4_annotation_line_parser_rejects_remaining_cr_before_short_or_full_parse() {
        assert_round4_line_parser_cr_refusal(true);
    }

    #[test]
    fn review_round4_file_reader_rejects_cr_before_required_field_conversion() {
        let header = round4_cr_header().join("\n");
        let mut results = Vec::new();
        for line in [
            "chr1\t1\t.\t\r\tG\t.\t.\t.",
            "chr1\t1\t.\tA\rC\tG\t.\tPASS\t.\n",
            "chr1\t1\t.\tA\tG\t.\tPASS\t.\r",
            "chr1\t1\t.\tA\tG\t.\tPASS\t.\r\r\n",
            "chr1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/\r1\r\n",
        ] {
            let input = format!("{header}\n{line}");
            for capacity in [1, input.len()] {
                let mut reader =
                    VcfReader::new(BufReader::with_capacity(capacity, input.as_bytes())).unwrap();
                results.push((line, capacity, reader.read_record()));
            }
        }
        for (line, capacity, result) in results {
            match result {
                Err(FerroError::Io { msg }) => assert_eq!(
                    msg,
                    "Failed to parse VCF record: Invalid VCF line ending: stray carriage return"
                ),
                result => {
                    panic!("expected CR Io refusal for {line:?}, capacity={capacity}: {result:?}")
                }
            }
        }
    }

    fn assert_round5_line_parser_lf_refusal(annotation: bool) {
        let fields = ["chr1", "1", ".", "A", "G", ".", "PASS", ".", "GT", "0/1"];
        let mut bad_lines = Vec::new();
        for width in [5, 6, 7, 8, 10] {
            let bare = fields[..width].join("\t");
            bad_lines.push(format!("{bare}\n\n"));
            for column in 0..width {
                let mut columns: Vec<_> = fields[..width].iter().map(|s| s.to_string()).collect();
                columns[column].push_str("\nPRIVATE_LF_2339");
                for ending in ["", "\n", "\r\n"] {
                    bad_lines.push(format!("{}{ending}", columns.join("\t")));
                }
            }
        }
        bad_lines.push(format!("{}\n{}", fields.join("\t"), fields.join("\t")));
        let header = round4_cr_header();
        let mut results = Vec::new();
        for headers in [&header[..], &[][..]] {
            let parser = VcfLineParser::new(headers, GenomeBuild::GRCh38);
            assert_eq!(parser.has_header(), !headers.is_empty());
            for line in &bad_lines {
                let result = if annotation {
                    parser.parse_annotation_line(line)
                } else {
                    parser.parse_line(line)
                };
                results.push((parser.has_header(), line, result));
            }
        }
        for (typed, line, result) in results {
            match result {
                Err(FerroError::Parse { msg, pos, diagnostic }) => {
                    assert_eq!(pos, 0);
                    assert!(diagnostic.is_none());
                    assert_eq!(msg, "Invalid VCF line ending: stray line feed");
                    assert!(!msg.contains("PRIVATE_LF_2339"));
                }
                result => panic!(
                    "expected LF Parse refusal: annotation={annotation} typed={typed} {line:?}: {result:?}"
                ),
            }
        }
    }

    #[test]
    fn review_round5_public_line_parser_rejects_remaining_lf_before_any_field() {
        assert_round5_line_parser_lf_refusal(false);
    }

    #[test]
    fn review_round5_annotation_line_parser_rejects_remaining_lf_before_any_field() {
        assert_round5_line_parser_lf_refusal(true);
    }

    #[test]
    fn review_round5_file_reader_keeps_separate_lf_and_crlf_records() {
        let rows = [
            "chr1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/1",
            "chr1\t2\t.\tC\tT\t.\tPASS\t.\tGT\t1/1",
        ];
        for ending in ["\n", "\r\n"] {
            for final_ending in ["", ending] {
                let input = format!(
                    "{}{ending}{}{ending}{}{final_ending}",
                    round4_cr_header().join(ending),
                    rows[0],
                    rows[1]
                );
                for capacity in [1, input.len()] {
                    let mut reader =
                        VcfReader::new(BufReader::with_capacity(capacity, input.as_bytes()))
                            .unwrap();
                    for row in rows {
                        assert_eq!(reader.read_record().unwrap().unwrap().to_string(), row);
                    }
                    assert!(reader.read_record().unwrap().is_none());
                }
            }
        }
    }

    fn assert_round4_reader_terminator_controls(endings: &[&str]) {
        let fields = ["chr1", "1", ".", "A", "G", ".", "PASS", ".", "GT", "0/1"];
        let header = round4_cr_header();
        let mut line_results = Vec::new();
        let mut file_results = Vec::new();
        for width in [5, 6, 7, 8, 10] {
            let bare = fields[..width].join("\t");
            let expected = if width < 8 {
                format!("{bare}{}", "\t.".repeat(8 - width))
            } else {
                bare.clone()
            };
            for ending in endings {
                let line = format!("{bare}{ending}");
                for headers in [&header[..], &[][..]] {
                    let parser = VcfLineParser::new(headers, GenomeBuild::GRCh38);
                    assert_eq!(parser.has_header(), !headers.is_empty());
                    line_results.push((
                        line.clone(),
                        expected.clone(),
                        parser.parse_line(&line),
                        parser.parse_annotation_line(&line),
                    ));
                }
                let input = format!("{}\n{line}", header.join("\n"));
                for capacity in [1, input.len()] {
                    let mut reader =
                        VcfReader::new(BufReader::with_capacity(capacity, input.as_bytes()))
                            .unwrap();
                    file_results.push((
                        width,
                        expected.clone(),
                        reader.read_record(),
                        reader.read_record(),
                    ));
                }
            }
        }
        for (line, expected, public, annotation) in line_results {
            for record in [public, annotation] {
                assert_eq!(record.unwrap().to_string(), expected, "{line:?}");
            }
        }
        for (width, expected, first, next) in file_results {
            if width < 8 {
                match first {
                    Err(FerroError::Io { msg }) => assert_eq!(
                        msg,
                        "Failed to parse VCF record: VCF record requires at least 8 fixed columns"
                    ),
                    result => panic!("expected fixed-width Io refusal, got {result:?}"),
                }
            } else {
                assert_eq!(first.unwrap().unwrap().to_string(), expected);
            }
            assert!(next.unwrap().is_none());
        }
    }

    #[test]
    fn review_round4_reader_cr_free_unterminated_controls() {
        assert_round4_reader_terminator_controls(&[""]);
    }

    #[test]
    fn review_round4_readers_remove_exactly_one_lf_or_crlf_terminator() {
        assert_round4_reader_terminator_controls(&["\n", "\r\n"]);
    }

    #[test]
    fn review_header_text_rejects_bare_and_embedded_cr() {
        for input in [
            "##fileformat=VCFv4.3\r",
            "##fileformat=VCFv4.3\n##source=unit\r",
            "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\r",
            "##fileformat=VCFv4.3\n##source=unit\r\r\n",
            "##fileformat=VCFv4.3\n##source=un\rit\n",
        ] {
            for capacity in [1, input.len()] {
                let mut reader = BufReader::with_capacity(capacity, input.as_bytes());
                let error = read_header_lines(&mut reader)
                    .expect_err("CR remaining in owned header text must be rejected");
                assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
                assert!(!error.to_string().contains("unit"));
            }
        }
    }

    #[test]
    fn review_header_text_strips_one_terminator_and_accepts_cr_free_eof() {
        let header = [
            "##fileformat=VCFv4.3",
            "##source=unit",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        ];
        for ending in ["\n", "\r\n", ""] {
            let data = if ending.is_empty() {
                ""
            } else {
                "chr1\t1\t.\tA\tG\t.\tPASS\t.\r\n"
            };
            let input = format!("{}{ending}{data}", header.join("\n"));
            for capacity in [1, input.len()] {
                let mut reader = BufReader::with_capacity(capacity, input.as_bytes());
                let (lines, count) = read_header_lines(&mut reader).unwrap();
                assert_eq!(lines, header, "ending={ending:?}, capacity={capacity}");
                assert_eq!(count, 3);
                let mut remaining = String::new();
                std::io::Read::read_to_string(&mut reader, &mut remaining).unwrap();
                assert_eq!(remaining, data);
            }
        }
    }

    #[test]
    fn review_line_parser_rejects_empty_chrom_and_alt_before_any_conversion() {
        let bad_identities = [
            ("\t1\tbad\tA\tG", "CHROM"),
            ("chr1\t1\tbad\tA\t", "ALT"),
            ("chr1\t1\tbad\tA\tG,", "ALT"),
            ("chr1\t1\tbad\tA\t,G", "ALT"),
            ("chr1\t1\tbad\tA\tG,,T", "ALT"),
        ];
        for header in [vec![], literal_percent_header("4.3")] {
            let parser = VcfLineParser::new(&header, GenomeBuild::GRCh38);
            assert_eq!(parser.has_header(), !header.is_empty());
            for (identity, field) in bad_identities {
                for suffix in ["", "\t.\tPASS\tDP=007\tDP\t007"] {
                    let line = format!("{identity}{suffix}");
                    match parser.parse_line(&line) {
                        Err(FerroError::Parse { msg, .. }) => {
                            assert!(msg.contains(field), "{line:?}: {msg}");
                        }
                        result => {
                            panic!("expected empty-{field} Parse error: {line:?}: {result:?}")
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn review_file_reader_preserves_position_error_precedence() {
        let header = literal_percent_header("4.3").join("\n");
        for identity in ["chr1\t0\tbad\t\tG", "\t0\tbad\tA\tG", "chr1\t0\tbad\tA\t"] {
            let input = format!("{header}\n{identity}\t.\tPASS\tDP=007\tDP\t007\n");
            let mut reader = parse_vcf_string(&input).unwrap();
            match reader.read_record() {
                Err(FerroError::Io { msg }) => assert_eq!(msg, "Missing position in VCF record"),
                result => {
                    panic!("expected the existing position error for {identity:?}, got {result:?}")
                }
            }
        }
    }

    #[test]
    fn review_file_reader_rejects_empty_chrom_and_alt_members() {
        let header = literal_percent_header("4.3").join("\n");
        for identity in [
            "\t1\tbad\tA\tG",
            "chr1\t1\tbad\tA\t",
            "chr1\t1\tbad\tA\tG,",
            "chr1\t1\tbad\tA\t,G",
            "chr1\t1\tbad\tA\tG,,T",
        ] {
            let input = format!("{header}\n{identity}\t.\tPASS\tDP=007\tDP\t007\n");
            let mut reader = parse_vcf_string(&input).unwrap();
            assert!(reader.read_record().is_err(), "accepted {identity:?}");
        }
    }

    #[test]
    fn review_required_field_checks_keep_reserved_alts_and_basic_parser_permissive() {
        let header = literal_percent_header("4.3");
        let parser = VcfLineParser::new(&header, GenomeBuild::GRCh38);
        assert!(parser.has_header());
        for alt in [".", "<DEL>", "*", "<DEL>,<DUP>", "G,T"] {
            let line = format!("chr1\t1\tcontrol\tA\t{alt}\t.\tPASS\tDP=007\tDP\t007");
            let input = format!("{}\n{line}\n", header.join("\n"));
            for record in [
                parser.parse_line(&line).unwrap(),
                parse_vcf_string(&input)
                    .unwrap()
                    .read_record()
                    .unwrap()
                    .unwrap(),
            ] {
                assert_eq!(record.info["DP"], InfoValue::Integer(7));
                assert_eq!(record.samples[0]["DP"], "7");
                assert_eq!(
                    record.to_string(),
                    format!("chr1\t1\tcontrol\tA\t{alt}\t.\tPASS\tDP=7\tDP\t7")
                );
            }
        }
        for (line, chrom, reference, alternate) in [
            ("\t1\tcontrol\tA\tG", "", "A", vec!["G"]),
            ("chr1\t1\tcontrol\t\tG", "chr1", "", vec!["G"]),
            ("chr1\t1\tcontrol\tA\t", "chr1", "A", vec![""]),
            ("chr1\t1\tcontrol\tA\tG,", "chr1", "A", vec!["G", ""]),
        ] {
            for build in [GenomeBuild::GRCh37, GenomeBuild::GRCh38] {
                let record = super::super::line::parse_vcf_line_with_build(line, build).unwrap();
                assert_eq!(record.chrom, chrom);
                assert_eq!(record.reference, reference);
                assert_eq!(record.alternate, alternate);
                assert_eq!(record.genome_build, build);
            }
        }
    }

    fn filter_sample_header(version: &str, number: &str) -> Vec<String> {
        let mut header = literal_percent_header(version);
        header.insert(
            1,
            format!("##FORMAT=<ID=FT,Number={number},Type=String,Description=\"filters\">"),
        );
        header.insert(
            1,
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">".to_string(),
        );
        header
    }

    /// Both readers must execute typed conversion, not merely preserve a raw row.
    fn assert_typed_sample_record(header: &[String], line: &str, expected: &str) {
        let parser = VcfLineParser::new(header, GenomeBuild::GRCh38);
        assert!(parser.has_header());
        let input = format!("{}\n{line}\n", header.join("\n"));
        for record in [
            parser.parse_line(line).unwrap(),
            parse_vcf_string(&input)
                .unwrap()
                .read_record()
                .unwrap()
                .unwrap(),
        ] {
            assert_eq!(record.info["DP"], InfoValue::Integer(7));
            assert_eq!(record.samples[0]["DP"], "7");
            assert_eq!(record.to_string(), expected);
        }
    }

    #[test]
    fn review_declared_ft_preserves_raw_filter_separators_and_percent_version() {
        for (version, escaped) in [
            ("4.2", "q%253b10;s%2525x"),
            ("4.3", "q%3b10;s%25x"),
            ("4.4", "q%3b10;s%25x"),
        ] {
            let header = filter_sample_header(version, "1");
            for (filters, expected_filters) in [
                ("q10;s50", "q10;s50"),
                ("q%3b10;s%25x", escaped),
                ("q%x;s50", "q%25x;s50"),
                ("PASS", "PASS"),
                (".", "."),
            ] {
                let line =
                    format!("chr1\t1\tft\tA\tG\t.\tPASS\tDP=007\tGT:FT:DP\t0/1:{filters}:007");
                let expected =
                    format!("chr1\t1\tft\tA\tG\t.\tPASS\tDP=7\tGT:FT:DP\t0/1:{expected_filters}:7");
                assert_typed_sample_record(&header, &line, &expected);
            }
        }
    }

    #[test]
    fn review_ft_arrays_keep_list_delimiters_missing_entries_and_escape_spelling() {
        for (version, expected_filters) in [
            ("4.2", "x%253Ay,a%257Cb,."),
            ("4.3", "x%3Ay,a%7Cb,."),
            ("4.4", "x%3Ay,a%7Cb,."),
        ] {
            let header = filter_sample_header(version, ".");
            let line = "chr1\t1\tft\tA\tG\t.\tPASS\tDP=007\tFT:DP\tx%3Ay,a%7Cb,.:007";
            // Number=. is accepted for FT under 4.2, but selects the line
            // parser's untyped fallback under the newer header versions.
            if version == "4.2" {
                let expected =
                    format!("chr1\t1\tft\tA\tG\t.\tPASS\tDP=7\tFT:DP\t{expected_filters}:7");
                assert_typed_sample_record(&header, line, &expected);
                continue;
            }
            let parser = VcfLineParser::new(&header, GenomeBuild::GRCh38);
            assert!(!parser.has_header(), "version {version}");
            let record = parser.parse_line(line).unwrap();
            assert_eq!(record.info["DP"], InfoValue::String("007".to_string()));
            assert_eq!(record.samples[0]["DP"], "007");
            assert_eq!(record.samples[0]["FT"], expected_filters);
            assert_eq!(
                record.to_string(),
                format!("chr1\t1\tft\tA\tG\t.\tPASS\tDP=007\tFT:DP\t{expected_filters}:007")
            );

            let input = format!("{}\n{line}\n", header.join("\n"));
            match parse_vcf_string(&input) {
                Err(FerroError::Io { msg }) => {
                    assert!(msg.starts_with("Failed to parse VCF header:"), "{msg}");
                }
                Err(error) => panic!("expected header refusal, got {error}"),
                Ok(_) => panic!("file reader accepted Number=. for reserved FT"),
            }
        }
    }

    #[test]
    fn review_non_ft_format_strings_still_escape_literal_semicolons() {
        for (version, expected_text) in [
            ("4.2", "a%3Bb%253Ac"),
            ("4.3", "a%3Bb%3Ac"),
            ("4.4", "a%3Bb%3Ac"),
        ] {
            let header = literal_percent_header(version);
            let line = "chr1\t1\tnote\tA\tG\t.\tPASS\tDP=007\tN:DP\ta;b%3Ac:007";
            let expected = format!("chr1\t1\tnote\tA\tG\t.\tPASS\tDP=7\tN:DP\t{expected_text}:7");
            assert_typed_sample_record(&header, line, &expected);
        }
    }

    #[test]
    fn review_header_blank_crlf_can_cross_every_buffer_boundary() {
        let input = "\r\n##fileformat=VCFv4.3\r\n\r\n#CHROM\tPOS\r\n\r\nchr1\t1\n";
        for capacity in 1..=input.len() {
            let mut reader = BufReader::with_capacity(capacity, input.as_bytes());
            let (header, count) = read_header_lines(&mut reader).unwrap();
            assert_eq!(
                header,
                ["##fileformat=VCFv4.3", "#CHROM\tPOS"],
                "capacity {capacity}"
            );
            assert_eq!(count, 5);
            assert_eq!(
                reader.lines().collect::<Result<Vec<_>, _>>().unwrap(),
                ["chr1\t1"]
            );
        }
    }

    #[test]
    fn review_header_lone_cr_is_invalid_data() {
        for prefix in ["", "##fileformat=VCFv4.3\n", "#CHROM\tPOS\n"] {
            for suffix in ["chr1\t1\n", "", "\r\nchr1\t1\n"] {
                let input = format!("{prefix}\r{suffix}");
                for capacity in 1..=input.len() {
                    let mut reader = BufReader::with_capacity(capacity, input.as_bytes());
                    let error = read_header_lines(&mut reader).unwrap_err();
                    assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
                    assert_eq!(
                        error.to_string(),
                        "Invalid VCF line ending: CR must be followed by LF"
                    );
                }
            }
        }
    }

    #[test]
    fn review_header_one_byte_lf_crlf_and_eof_controls() {
        for ending in ["\n", "\r\n"] {
            for data in ["", "chr1\t1", "chr1\t1\n"] {
                let input = format!(
                    "{ending}##fileformat=VCFv4.3{ending}{ending}#CHROM\tPOS{ending}{ending}{data}"
                );
                let mut reader = BufReader::with_capacity(1, input.as_bytes());
                let (header, count) = read_header_lines(&mut reader).unwrap();
                assert_eq!(header, ["##fileformat=VCFv4.3", "#CHROM\tPOS"]);
                assert_eq!(count, 5);
                let mut remaining = String::new();
                std::io::Read::read_to_string(&mut reader, &mut remaining).unwrap();
                assert_eq!(remaining, data);
            }
        }
        let mut empty = BufReader::with_capacity(1, &b""[..]);
        assert_eq!(read_header_lines(&mut empty).unwrap(), (vec![], 0));
    }

    fn literal_percent_header(version: &str) -> Vec<String> {
        [
            format!("##fileformat=VCFv{version}"),
            "##INFO=<ID=NOTE,Number=1,Type=String,Description=\"text\">".to_string(),
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">".to_string(),
            "##FORMAT=<ID=N,Number=1,Type=String,Description=\"text\">".to_string(),
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"depth\">".to_string(),
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1".to_string(),
        ]
        .to_vec()
    }

    #[test]
    fn review_pre43_literal_percent_info_survives_typed_conversion() {
        let header = literal_percent_header("4.2");
        let line = "chr1\t1\t.\tA\tG\t.\tPASS\tDP=007;NOTE=x%FFy\tDP\t007";
        let expected = "chr1\t1\t.\tA\tG\t.\tPASS\tDP=7;NOTE=x%25FFy\tDP\t7";
        let record = VcfLineParser::new(&header, GenomeBuild::GRCh38)
            .parse_line(line)
            .unwrap();
        assert_eq!(record.to_string(), expected);
        assert_eq!(record.info["DP"], InfoValue::Integer(7));
    }

    #[test]
    fn review_pre43_literal_percent_format_survives_typed_conversion() {
        let header = literal_percent_header("4.2");
        let line = "chr1\t1\t.\tA\tG\t.\tPASS\tDP=007\tN:DP\tx%FFy:007";
        let record = VcfLineParser::new(&header, GenomeBuild::GRCh38)
            .parse_line(line)
            .unwrap();
        assert_eq!(
            record.to_string(),
            "chr1\t1\t.\tA\tG\t.\tPASS\tDP=7\tN:DP\tx%25FFy:7"
        );
        assert_eq!(record.info["DP"], InfoValue::Integer(7));
    }

    #[test]
    fn review_pre43_literal_percent_file_reader_survives_typed_conversion() {
        let header = literal_percent_header("4.2");
        for (info, format, sample, expected_info, expected_sample) in [
            ("DP=007;NOTE=x%FFy", "DP", "007", "DP=7;NOTE=x%25FFy", "7"),
            ("DP=007", "N:DP", "x%FFy:007", "DP=7", "x%25FFy:7"),
        ] {
            let input = format!(
                "{}\nchr1\t1\t.\tA\tG\t.\tPASS\t{info}\t{format}\t{sample}\n",
                header.join("\n")
            );
            let record = parse_vcf_string(&input)
                .unwrap()
                .read_record()
                .unwrap()
                .unwrap();
            assert_eq!(
                record.to_string(),
                format!("chr1\t1\t.\tA\tG\t.\tPASS\t{expected_info}\t{format}\t{expected_sample}")
            );
            assert_eq!(record.info["DP"], InfoValue::Integer(7));
        }
    }

    #[test]
    fn review_pre43_literal_percent_untyped_and_numeric_fallback() {
        let line = "chr1\t1\t.\tA\tG\t.\tPASS\tDP=abc;NOTE=x%FFy\tN:DP\tx%FFy:007";
        let expected = "chr1\t1\t.\tA\tG\t.\tPASS\tDP=abc;NOTE=x%25FFy\tN:DP\tx%25FFy:007";
        for header in [
            literal_percent_header("4.2"),
            vec!["##fileformat=VCFv4.2".to_string()],
        ] {
            let record = VcfLineParser::new(&header, GenomeBuild::GRCh38)
                .parse_line(line)
                .unwrap();
            assert_eq!(record.to_string(), expected);
            assert_eq!(record.info["DP"], InfoValue::String("abc".to_string()));
        }
    }

    #[test]
    fn review_pre43_literal_percent_arrays_and_unknown_keys() {
        let mut header = literal_percent_header("4.2");
        header.insert(
            1,
            "##INFO=<ID=L,Number=.,Type=String,Description=\"list\">".to_string(),
        );
        header.insert(
            1,
            "##FORMAT=<ID=L,Number=.,Type=String,Description=\"list\">".to_string(),
        );
        let line =
            "chr1\t1\t.\tA\tG\t.\tPASS\tDP=007;L=x%FFy,.,%2E;XX=x%FFy\tL:DP\tx%FFy,.,%2E:007";
        let expected =
            "chr1\t1\t.\tA\tG\t.\tPASS\tDP=7;L=x%25FFy,.,%252E;XX=x%25FFy\tL:DP\tx%25FFy,.,%252E:7";
        let record = VcfLineParser::new(&header, GenomeBuild::GRCh38)
            .parse_line(line)
            .unwrap();
        assert_eq!(record.to_string(), expected);
        assert_eq!(
            record.info["L"],
            InfoValue::StringArray(vec![
                "x%25FFy".to_string(),
                ".".to_string(),
                "%252E".to_string()
            ])
        );
        let input = format!("{}\n{line}\n", header.join("\n"));
        assert_eq!(
            parse_vcf_string(&input)
                .unwrap()
                .read_record()
                .unwrap()
                .unwrap()
                .to_string(),
            expected
        );
    }

    #[test]
    fn review_pre43_percent_does_not_make_numbers_or_genotypes_valid() {
        let header = literal_percent_header("4.2");
        let parser = VcfLineParser::new(&header, GenomeBuild::GRCh38);
        for (info, sample, expected_info, expected_sample, untyped_info) in [
            ("%31", "%31", "%2531", "%2531", "%2531"),
            ("%31", "007", "%2531", "007", "%2531"),
            ("007", "%31", "007", "%2531", "007"),
        ] {
            let line = format!("chr1\t1\t.\tA\tG\t.\tPASS\tDP={info}\tDP\t{sample}");
            let record = parser.parse_line(&line).unwrap();
            assert_eq!(
                record.info["DP"],
                InfoValue::String(untyped_info.to_string())
            );
            assert_eq!(
                record.to_string(),
                format!("chr1\t1\t.\tA\tG\t.\tPASS\tDP={expected_info}\tDP\t{expected_sample}")
            );
            let input = format!("{}\n{line}\n", header.join("\n"));
            assert!(parse_vcf_string(&input).unwrap().read_record().is_err());
        }
        let valid = "chr1\t1\t.\tA\tG\t.\tPASS\tDP=007\tDP\t007";
        let expected = "chr1\t1\t.\tA\tG\t.\tPASS\tDP=7\tDP\t7";
        let record = parser.parse_line(valid).unwrap();
        assert_eq!(record.info["DP"], InfoValue::Integer(7));
        assert_eq!(record.to_string(), expected);
        let input = format!("{}\n{valid}\n", header.join("\n"));
        assert_eq!(
            parse_vcf_string(&input)
                .unwrap()
                .read_record()
                .unwrap()
                .unwrap()
                .to_string(),
            expected
        );
        let invalid_gt = "chr1\t1\t.\tA\tG\t.\tPASS\tNOTE=x%FFy\tGT\t%30/1";
        assert!(parser.parse_line(invalid_gt).is_err());
        let input = format!("{}\n{invalid_gt}\n", header.join("\n"));
        assert!(parse_vcf_string(&input).unwrap().read_record().is_err());
    }

    #[test]
    fn review_file_reader_rejects_truncated_required_columns() {
        let fields = ["chr1", "1", ".", "A", "G", ".", "PASS", "."];
        for version in ["4.2", "4.3"] {
            for ending in ["\n", "\r\n", ""] {
                for width in [6, 7] {
                    let input = format!(
                        "##fileformat=VCFv{version}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{}{ending}",
                        fields[..width].join("\t")
                    );
                    let mut reader =
                        VcfReader::new(BufReader::with_capacity(1, input.as_bytes())).unwrap();
                    assert!(
                        matches!(reader.read_record(), Err(FerroError::Io { .. })),
                        "version={version}, ending={ending:?}, width={width}"
                    );
                    assert!(reader.read_record().unwrap().is_none());
                }
                let input = format!(
                    "##fileformat=VCFv{version}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{}{ending}",
                    fields.join("\t")
                );
                let mut reader =
                    VcfReader::new(BufReader::with_capacity(1, input.as_bytes())).unwrap();
                assert_eq!(
                    reader.read_record().unwrap().unwrap().to_string(),
                    fields.join("\t")
                );
                assert!(reader.read_record().unwrap().is_none());
            }
        }
    }

    #[test]
    fn review_file_reader_line_endings_eof_and_record_errors() {
        for ending in ["\n", "\r\n"] {
            let header = literal_percent_header("4.2").join(ending);
            let good = "chr1\t1\t.\tA\tG\t.\tPASS\tNOTE=x%FFy\tN\tx%FFy";
            let bad = "chr1\t2\t.\tA\tG\t.\tPASS\tDP=abc\tDP\t007";
            let input = format!("{header}{ending}{good}{ending}{bad}{ending}{good}");
            let mut reader = VcfReader::new(BufReader::with_capacity(1, input.as_bytes())).unwrap();
            let expected = "chr1\t1\t.\tA\tG\t.\tPASS\tNOTE=x%25FFy\tN\tx%25FFy";
            assert_eq!(reader.read_record().unwrap().unwrap().to_string(), expected);
            assert!(matches!(reader.read_record(), Err(FerroError::Io { .. })));
            assert_eq!(reader.read_record().unwrap().unwrap().to_string(), expected);
            assert!(reader.read_record().unwrap().is_none());
            assert!(reader.read_record().unwrap().is_none());

            let mut records = parse_vcf_string(&input).unwrap().records();
            assert_eq!(records.next().unwrap().unwrap().to_string(), expected);
            assert!(matches!(records.next(), Some(Err(FerroError::Io { .. }))));
            assert!(records.next().is_none());
        }
    }

    #[test]
    fn review_percent_43plus_and_headerless_escape_controls() {
        let line = "chr1\t1\t.\tA\tG\t.\tPASS\tNOTE=x%3Ay%25z\tN\tx%3Ay%25z";
        for header in [
            literal_percent_header("4.3"),
            literal_percent_header("4.4"),
            vec![],
        ] {
            let record = VcfLineParser::new(&header, GenomeBuild::GRCh38)
                .parse_line(line)
                .unwrap();
            assert_eq!(record.to_string(), line);
            if !header.is_empty() {
                let input = format!("{}\n{line}\n", header.join("\n"));
                assert_eq!(
                    parse_vcf_string(&input)
                        .unwrap()
                        .read_record()
                        .unwrap()
                        .unwrap()
                        .to_string(),
                    line
                );
            }
        }
    }

    #[test]
    fn review_duplicate_format_keys_do_not_reassign_short_sample_values() {
        let parser = VcfLineParser::new(&LINE_HEADER, GenomeBuild::GRCh38);
        let duplicate = "chr1\t100\t.\tA\tG\t30\tPASS\t.\tGT:DP:DP:GQ\t0/1:7:8";
        assert!(parser.parse_line(duplicate).is_err());
        let unique = "chr1\t100\t.\tA\tG\t30\tPASS\t.\tGT:DP:GQ\t0/1:7";
        let record = parser.parse_line(unique).unwrap();
        assert_eq!(record.samples[0]["DP"], "7");
        assert!(!record.samples[0].contains_key("GQ"));
    }

    #[test]
    fn review_typed_reader_preserves_explicit_first_allele_phasing() {
        let input = "##fileformat=VCFv4.4\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
            chr1\t1\t.\tA\tG,T\t.\t.\t.\tGT\t|0/1/2\n";
        let record = parse_vcf_string(input)
            .unwrap()
            .read_record()
            .unwrap()
            .unwrap();
        assert_eq!(record.samples[0]["GT"], "|0/1/2");
    }

    #[test]
    fn review_non_ascii_genotype_returns_error() {
        let header = [
            "##fileformat=VCFv4.3",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        ];
        let line = "chr1\t1\t.\tA\tG\t.\t.\t.\tGT\t\u{e9}/1";
        assert!(VcfLineParser::new(&header, GenomeBuild::GRCh38)
            .parse_line(line)
            .is_err());
        let input = format!("{}\n{line}\n", header.join("\n"));
        assert!(parse_vcf_string(&input).unwrap().read_record().is_err());
    }

    #[test]
    fn review_duplicate_gt_checks_every_occurrence_before_typed_conversion() {
        let header = [
            "##fileformat=VCFv4.3",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
        ];
        for samples in ["0/1:\u{e9}/1\t0/1:0/1", "0/1:0/1\t0/1:\u{e9}/1"] {
            let line = format!("chr1\t1\t.\tA\tG\t.\t.\t.\tGT:GT\t{samples}");
            assert!(VcfLineParser::new(&header, GenomeBuild::GRCh38)
                .parse_line(&line)
                .is_err());
            let input = format!("{}\n{line}\n", header.join("\n"));
            assert!(parse_vcf_string(&input).unwrap().read_record().is_err());
        }
    }

    #[test]
    fn review_reserved_info_stays_typed_but_unknown_info_stays_raw() {
        let input = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                     chr1\t1\t.\tA\tG,T\t.\t.\tDP=7;AC=1,2;XX=01,02\n";
        let record = parse_vcf_string(input)
            .unwrap()
            .read_record()
            .unwrap()
            .unwrap();
        assert_eq!(record.info["DP"], InfoValue::Integer(7));
        assert_eq!(record.info["AC"], InfoValue::IntegerArray(vec![1, 2]));
        assert_eq!(record.info["XX"], InfoValue::String("01,02".to_string()));
    }
    use super::*;

    const MINIMAL_VCF: &str = r#"##fileformat=VCFv4.3
##contig=<ID=chr1,length=249250621>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	12345	rs123	A	G	30	PASS	DP=100
chr1	12346	.	AT	A	20	.	.
chr1	12347	.	A	G,T	40	PASS	DP=50
"#;

    #[test]
    fn test_parse_vcf_string() {
        let reader = parse_vcf_string(MINIMAL_VCF).unwrap();
        assert_eq!(reader.header().contigs, vec!["chr1"]);
        assert!(reader.header().samples.is_empty());
    }

    #[test]
    fn test_read_records() {
        let mut reader = parse_vcf_string(MINIMAL_VCF).unwrap();

        // First record: SNV
        let record1 = reader.read_record().unwrap().unwrap();
        assert_eq!(record1.chrom, "chr1");
        assert_eq!(record1.pos, 12345);
        assert_eq!(record1.id, Some("rs123".to_string()));
        assert_eq!(record1.reference, "A");
        assert_eq!(record1.alternate, vec!["G"]);
        assert!(record1.is_snv());
        assert!(record1.passes_filters());

        // Second record: Deletion
        let record2 = reader.read_record().unwrap().unwrap();
        assert_eq!(record2.pos, 12346);
        assert_eq!(record2.reference, "AT");
        assert_eq!(record2.alternate, vec!["A"]);
        assert!(record2.is_deletion());
        assert!(record2.id.is_none());

        // Third record: Multi-allelic
        let record3 = reader.read_record().unwrap().unwrap();
        assert!(record3.is_multiallelic());
        assert_eq!(record3.alternate, vec!["G", "T"]);

        // EOF
        assert!(reader.read_record().unwrap().is_none());
    }

    #[test]
    fn test_records_iterator() {
        let reader = parse_vcf_string(MINIMAL_VCF).unwrap();
        let records: Vec<_> = reader.records().collect();
        assert_eq!(records.len(), 3);
        assert!(records.iter().all(|r| r.is_ok()));
    }

    #[test]
    fn test_split_multiallelic() {
        let record = VcfRecord::new(
            "chr1".to_string(),
            100,
            "A".to_string(),
            vec!["G".to_string(), "T".to_string()],
        );

        let split = split_multiallelic(&record);
        assert_eq!(split.len(), 2);
        assert_eq!(split[0].alternate, vec!["G"]);
        assert_eq!(split[1].alternate, vec!["T"]);
    }

    #[test]
    fn test_split_multiallelic_drops_sample_genotypes() {
        // A multi-allelic record whose sample carries a `1/2` genotype: the ALT
        // indices in `1/2` reference both ALTs, so they are meaningless once the
        // record is split to a single ALT. The split must drop per-sample data
        // rather than copy the wrong verbatim `1/2` into each bi-allelic record.
        const MULTI_SAMPLE_VCF: &str = r#"##fileformat=VCFv4.3
##contig=<ID=chr1,length=249250621>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	100	.	A	G,T	30	PASS	.	GT	1/2
"#;
        let mut reader = parse_vcf_string(MULTI_SAMPLE_VCF).unwrap();
        let record = reader.read_record().unwrap().unwrap();

        // Precondition: the unsplit record carries the multi-allelic genotype.
        assert!(record.is_multiallelic());
        assert_eq!(record.samples.len(), 1);
        assert_eq!(record.samples[0].get("GT").map(String::as_str), Some("1/2"));

        let split = split_multiallelic(&record);
        assert_eq!(split.len(), 2);
        assert_eq!(split[0].alternate, vec!["G"]);
        assert_eq!(split[1].alternate, vec!["T"]);

        // Per-sample data is dropped on split; no record carries the now-invalid
        // `1/2` genotype.
        for bi_allelic in &split {
            assert!(
                bi_allelic.format.is_none(),
                "FORMAT must be cleared on multi-allelic split"
            );
            assert!(
                bi_allelic.samples.is_empty(),
                "per-sample genotypes must be dropped on multi-allelic split"
            );
        }
    }

    #[test]
    fn test_split_multiallelic_carries_per_allele_info_verbatim() {
        // Per-allele INFO (`Number=A`, here `AF=0.1,0.2`) is a documented
        // limitation of `split_multiallelic`: it is carried verbatim into every
        // bi-allelic record rather than subset to the retained ALT, because
        // subsetting needs the header's `Number=` metadata this record-only
        // function lacks. Scalar `Number=1` INFO (`DP`) is unaffected. This test
        // pins the documented behavior; a future change that subsets per-allele
        // INFO should deliberately update it.
        const MULTI_INFO_VCF: &str = r#"##fileformat=VCFv4.3
##contig=<ID=chr1,length=249250621>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G,T	30	PASS	DP=50;AF=0.1,0.2
"#;
        let mut reader = parse_vcf_string(MULTI_INFO_VCF).unwrap();
        let record = reader.read_record().unwrap().unwrap();
        assert!(record.is_multiallelic());

        let split = split_multiallelic(&record);
        assert_eq!(split.len(), 2);
        assert_eq!(split[0].alternate, vec!["G"]);
        assert_eq!(split[1].alternate, vec!["T"]);

        for bi_allelic in &split {
            // Scalar `Number=1` INFO is unaffected by the split.
            assert_eq!(bi_allelic.info.get("DP"), Some(&InfoValue::Integer(50)));
            // Per-allele `Number=A` INFO is carried verbatim (documented
            // limitation): both records keep the full two-value `AF` rather than
            // the single value for their retained ALT.
            assert_eq!(
                bi_allelic.info.get("AF"),
                record.info.get("AF"),
                "per-allele INFO is carried verbatim on split (documented limitation)"
            );
        }
    }

    #[test]
    fn test_split_biallelic() {
        let record = VcfRecord::snv("chr1", 100, 'A', 'G');
        let split = split_multiallelic(&record);
        assert_eq!(split.len(), 1);
    }

    #[test]
    fn test_genome_build_propagation() {
        let reader = parse_vcf_string(MINIMAL_VCF)
            .unwrap()
            .with_genome_build(GenomeBuild::GRCh37);

        let records: Vec<_> = reader.records().filter_map(|r| r.ok()).collect();
        assert!(records
            .iter()
            .all(|r| r.genome_build == GenomeBuild::GRCh37));
    }

    #[test]
    fn test_info_parsing() {
        let reader = parse_vcf_string(MINIMAL_VCF).unwrap();
        let records: Vec<_> = reader.records().filter_map(|r| r.ok()).collect();

        // First record should have DP=100
        assert_eq!(records[0].info.get("DP"), Some(&InfoValue::Integer(100)));

        // Second record should have empty INFO
        assert!(records[1].info.is_empty() || !records[1].info.contains_key("DP"));
    }

    /// A string INFO value keeps its `%XX` escapes from read to write, so a
    /// reserved character inside a value cannot end the value, the key/value
    /// pair or the list element early when the record is written back out.
    #[test]
    fn test_string_info_values_keep_percent_encoding_through_write() {
        let vcf = "##fileformat=VCFv4.3\n\
                   ##contig=<ID=chr1,length=1000>\n\
                   ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"n\">\n\
                   ##INFO=<ID=L,Number=.,Type=String,Description=\"l\">\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   chr1\t151\t.\tA\tG\t.\tPASS\tNOTE=a%3Db%3Bc;L=x%2Cy,z\n";
        let records: Vec<_> = parse_vcf_string(vcf)
            .unwrap()
            .records()
            .collect::<Result<_, _>>()
            .unwrap();
        let line = records[0].to_string();
        let info = line.split('\t').nth(7).unwrap();
        assert_eq!(info, "L=x%2Cy,z;NOTE=a%3Db%3Bc");
    }

    /// An escape for a character the encoder leaves literal (`%7C` for `|`)
    /// is kept as written too, so a `|` inside one ANN subfield does not add a
    /// field when the record is written back out.
    #[test]
    fn test_string_info_values_keep_escapes_the_encoder_leaves_literal() {
        let vcf = "##fileformat=VCFv4.3\n\
                   ##INFO=<ID=ANN,Number=.,Type=String,Description=\"a\">\n\
                   ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"n\">\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   chr1\t151\t.\tA\tG\t.\tPASS\tANN=G|x|A%7CB|y,T|z;NOTE=p%3Eq%7Cr\n";
        let records: Vec<_> = parse_vcf_string(vcf)
            .unwrap()
            .records()
            .collect::<Result<_, _>>()
            .unwrap();
        let line = records[0].to_string();
        let info = line.split('\t').nth(7).unwrap();
        assert_eq!(info, "ANN=G|x|A%7CB|y,T|z;NOTE=p%3Eq%7Cr");
    }

    /// A VCF 4.2 input may write a reserved character literally; it is
    /// encoded on output, under the VCF 4.3 header. Even a percent triplet is
    /// literal in 4.2, so its percent sign is encoded too.
    #[test]
    fn test_string_info_values_encode_literal_reserved_characters() {
        let vcf = "##fileformat=VCFv4.2\n\
                   ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"n\">\n\
                   ##INFO=<ID=L,Number=.,Type=String,Description=\"l\">\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   chr1\t151\t.\tA\tG\t.\tPASS\tNOTE=c.2A=,x%7Cy 50%;L=a=b,c%3Dd\n";
        let records: Vec<_> = parse_vcf_string(vcf)
            .unwrap()
            .records()
            .collect::<Result<_, _>>()
            .unwrap();
        let line = records[0].to_string();
        let info = line.split('\t').nth(7).unwrap();
        assert_eq!(info, "L=a%3Db,c%253Dd;NOTE=c.2A%3D%2Cx%257Cy 50%25");
    }

    /// A string FORMAT value keeps its escapes too, `%3A` included: a decoded
    /// `:` would split the sample column into one more field than FORMAT has.
    #[test]
    fn test_string_sample_values_keep_percent_encoding_through_write() {
        let vcf = "##fileformat=VCFv4.3\n\
                   ##contig=<ID=chr1,length=1000>\n\
                   ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
                   ##FORMAT=<ID=N,Number=1,Type=String,Description=\"n\">\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
                   chr1\t151\t.\tA\tG\t.\tPASS\t.\tGT:N\t0/1:a%3Ab%3Dc\n";
        let records: Vec<_> = parse_vcf_string(vcf)
            .unwrap()
            .records()
            .collect::<Result<_, _>>()
            .unwrap();
        let line = records[0].to_string();
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns[9], "0/1:a%3Ab%3Dc");
    }

    /// noodles percent-decodes a `Character` value on the raw-record path
    /// too, so a decoded `;`, `,` or `=` in INFO, or `:` in FORMAT, is encoded
    /// again on output rather than ending the value or adding a sample field.
    /// An ordinary character is written unchanged.
    #[test]
    fn test_character_values_are_encoded_through_write() {
        let vcf = "##fileformat=VCFv4.3\n\
                   ##contig=<ID=chr1,length=1000>\n\
                   ##INFO=<ID=C,Number=1,Type=Character,Description=\"c\">\n\
                   ##INFO=<ID=O,Number=1,Type=Character,Description=\"o\">\n\
                   ##INFO=<ID=CL,Number=.,Type=Character,Description=\"l\">\n\
                   ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
                   ##FORMAT=<ID=FC,Number=1,Type=Character,Description=\"f\">\n\
                   ##FORMAT=<ID=FL,Number=.,Type=Character,Description=\"f\">\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
                   chr1\t151\t.\tA\tG\t.\tPASS\tC=%3B;CL=%3D,x;O=x\tGT:FC:FL\t0/1:%3A:%3A,y\n";
        let records: Vec<_> = parse_vcf_string(vcf)
            .unwrap()
            .records()
            .collect::<Result<_, _>>()
            .unwrap();
        let line = records[0].to_string();
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns[7], "C=%3B;CL=%3D,x;O=x");
        assert_eq!(columns[9], "0/1:%3A:%3A,y");
    }

    /// VCF with FORMAT and per-sample genotype columns for sample-value tests.
    const SAMPLE_VCF: &str = r#"##fileformat=VCFv4.3
##contig=<ID=chr1,length=249250621>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
chr1	100	.	A	G	30	PASS	.	GT:DP:GQ	0/1:35:99	1|1:40:50
chr1	200	.	C	T	30	PASS	.	GT:DP:GQ	./.:.:.	0|1:12:88
chr1	300	.	G	A	30	PASS	.	GT:DP:GQ	1/1	0/0:20:40
"#;

    #[test]
    fn test_parse_single_sample_format_values() {
        // A single record's first sample carries each FORMAT field, keyed by name.
        let mut reader = parse_vcf_string(SAMPLE_VCF).unwrap();
        let record = reader.read_record().unwrap().unwrap();

        assert_eq!(record.format.as_deref(), Some("GT:DP:GQ"));
        assert_eq!(record.samples.len(), 2);

        let s1 = &record.samples[0];
        assert_eq!(s1.get("GT").map(String::as_str), Some("0/1"));
        assert_eq!(s1.get("DP").map(String::as_str), Some("35"));
        assert_eq!(s1.get("GQ").map(String::as_str), Some("99"));
    }

    #[test]
    fn test_parse_multi_sample_values() {
        // Per-sample maps are populated in sample-column order (S1 then S2),
        // and phased genotypes (`|`) are preserved verbatim.
        let mut reader = parse_vcf_string(SAMPLE_VCF).unwrap();
        let record = reader.read_record().unwrap().unwrap();

        let s2 = &record.samples[1];
        assert_eq!(s2.get("GT").map(String::as_str), Some("1|1"));
        assert_eq!(s2.get("DP").map(String::as_str), Some("40"));
        assert_eq!(s2.get("GQ").map(String::as_str), Some("50"));

        // The two columns must not be conflated.
        assert_ne!(record.samples[0].get("GT"), record.samples[1].get("GT"));
    }

    #[test]
    fn test_parse_missing_sample_values() {
        // Missing field values (`.`) are omitted from the map; a missing-allele
        // genotype (`./.`) is a present GT value and is rendered as such.
        let mut reader = parse_vcf_string(SAMPLE_VCF).unwrap();
        reader.read_record().unwrap().unwrap(); // skip record 1
        let record = reader.read_record().unwrap().unwrap();

        let s1 = &record.samples[0];
        assert_eq!(s1.get("GT").map(String::as_str), Some("./."));
        assert!(!s1.contains_key("DP"), "missing DP should be omitted");
        assert!(!s1.contains_key("GQ"), "missing GQ should be omitted");

        let s2 = &record.samples[1];
        assert_eq!(s2.get("GT").map(String::as_str), Some("0|1"));
        assert_eq!(s2.get("DP").map(String::as_str), Some("12"));
    }

    #[test]
    fn test_parse_ragged_sample_columns() {
        // A sample column with fewer fields than FORMAT declares: trailing keys
        // are simply absent from the map (and Display renders them as `.`).
        let mut reader = parse_vcf_string(SAMPLE_VCF).unwrap();
        for _ in 0..2 {
            reader.read_record().unwrap().unwrap();
        }
        let record = reader.read_record().unwrap().unwrap();

        // S1 has only "1/1" (GT), no DP/GQ columns.
        let s1 = &record.samples[0];
        assert_eq!(s1.get("GT").map(String::as_str), Some("1/1"));
        assert!(!s1.contains_key("DP"));
        assert!(!s1.contains_key("GQ"));

        // S2 is fully populated.
        let s2 = &record.samples[1];
        assert_eq!(s2.get("GT").map(String::as_str), Some("0/0"));
        assert_eq!(s2.get("DP").map(String::as_str), Some("20"));
    }

    #[test]
    fn test_ragged_sample_column_renders_explicit_missing() {
        // A trailing-absent field from a ragged column is re-materialized by
        // Display as an explicit `.`, not reproduced byte-for-byte. The input
        // `1/1` (only GT under `GT:DP:GQ`) renders back as `1/1:.:.`:
        // VCF-semantically equivalent, but not byte-identical.
        let mut reader = parse_vcf_string(SAMPLE_VCF).unwrap();
        for _ in 0..2 {
            reader.read_record().unwrap().unwrap();
        }
        let record = reader.read_record().unwrap().unwrap();

        let rendered = format!("{}", record);
        let columns: Vec<&str> = rendered.split('\t').collect();
        // CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S1 S2
        assert_eq!(columns[8], "GT:DP:GQ");
        assert_eq!(
            columns[9], "1/1:.:.",
            "ragged column re-emits trailing-absent fields as explicit `.`"
        );
    }

    #[test]
    fn test_sites_only_still_parses() {
        // A VCF with no FORMAT/sample columns parses with no format and no
        // sample maps.
        let mut reader = parse_vcf_string(MINIMAL_VCF).unwrap();
        let record = reader.read_record().unwrap().unwrap();
        assert!(record.format.is_none());
        assert!(record.samples.is_empty());
    }

    #[test]
    fn test_sample_roundtrip_display() {
        // FORMAT and sample columns survive a parse -> Display round-trip. Uses
        // only integer/GT fields to avoid float text-formatting ambiguity.
        let mut reader = parse_vcf_string(SAMPLE_VCF).unwrap();
        let record = reader.read_record().unwrap().unwrap();

        let rendered = format!("{}", record);
        let columns: Vec<&str> = rendered.split('\t').collect();
        // CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S1 S2
        assert_eq!(columns[8], "GT:DP:GQ");
        assert_eq!(columns[9], "0/1:35:99");
        assert_eq!(columns[10], "1|1:40:50");
    }

    // ===== VcfLineParser =====

    const LINE_HEADER: [&str; 11] = [
        "##fileformat=VCFv4.2",
        "##FILTER=<ID=q10,Description=\"low\">",
        "##INFO=<ID=F,Number=1,Type=Float,Description=\"f\">",
        "##INFO=<ID=S,Number=.,Type=String,Description=\"s\">",
        "##INFO=<ID=CL,Number=.,Type=Character,Description=\"cl\">",
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"af\">",
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ac\">",
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"ad\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ];

    /// A data line read against its header becomes the same record the file
    /// reader builds, every column included.
    #[test]
    fn line_parser_matches_the_file_reader() {
        let lines = [
            "chr1\t100\trs1\tA\tG\t30\tq10\tAF=0.50\tGT\t0/1",
            "chr1\t200\t.\tC\tT\t.\t.\t.\tGT\t./.",
            "chr1\t300\t.\tG\tA\t1.5\tPASS\tAF=0.25\tGT\t1|1",
        ];
        let vcf = format!("{}\n{}\n", LINE_HEADER.join("\n"), lines.join("\n"));
        let from_file: Vec<VcfRecord> = parse_vcf_string(&vcf)
            .unwrap()
            .with_genome_build(GenomeBuild::GRCh37)
            .records()
            .collect::<Result<_, _>>()
            .unwrap();

        let parser = VcfLineParser::new(&LINE_HEADER, GenomeBuild::GRCh37);
        assert!(parser.has_header());
        let from_lines: Vec<VcfRecord> = lines
            .iter()
            .map(|line| parser.parse_line(line).unwrap())
            .collect();
        assert_eq!(from_lines, from_file);

        let written: Vec<String> = from_lines.iter().map(|r| r.to_string()).collect();
        assert_eq!(
            written,
            [
                "chr1\t100\trs1\tA\tG\t30\tq10\tAF=0.5\tGT\t0/1",
                "chr1\t200\t.\tC\tT\t.\t.\t.\tGT\t./.",
                "chr1\t300\t.\tG\tA\t1.5\tPASS\tAF=0.25\tGT\t1|1",
            ]
        );
    }

    /// Without a usable header (none, or no `#CHROM` line) every INFO and
    /// FORMAT value is untyped and written back as read: a number keeps its
    /// text (`0.50`), and a comma list keeps its commas (`AC=3,4`, `AD`
    /// `3,4,5`) rather than becoming one `%2C`-encoded string. Every sample
    /// column is kept, however many there are.
    #[test]
    fn line_parser_without_a_header_keeps_the_columns_untyped() {
        for header in [&[][..], &["##fileformat=VCFv4.2"][..]] {
            let parser = VcfLineParser::new(header, GenomeBuild::GRCh38);
            assert!(!parser.has_header());
            for line in [
                "chr1\t100\trs1\tA\tG\t30\tq10\tAF=0.50;SOMATIC\tGT:DP\t0/1:7\t1/1:3",
                "chr1\t100\trs1\tA\tG\t30\tq10\tAF=0.50\tGT\t0/1",
                "chr1\t100\trs1\tA\tG\t.\t.\t.",
                "chr1\t100\trs1\tA\tG,T\t30\tPASS\tAC=3,4;AF=0.1,.;DP=.\tGT:AD:PL\t\
                 1/2:3,4,5:0,1,2,3,4,5\t./.:.:.\t0/1:1,2,.:.",
            ] {
                let record = parser.parse_line(line).unwrap();
                assert_eq!(record.to_string(), line);
                assert_eq!(record.genome_build, GenomeBuild::GRCh38);
            }
        }
    }

    /// A header with a `#CHROM` line that does not parse (a malformed `##INFO`
    /// line) is not used: its lines are read untyped, every column kept.
    #[test]
    fn line_parser_reads_untyped_under_a_header_that_does_not_parse() {
        let header = [
            "##fileformat=VCFv4.2",
            "##INFO=<ID=DP,Number=1>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        ];
        let parser = VcfLineParser::new(&header, GenomeBuild::GRCh38);
        assert!(!parser.has_header());
        let line = "chr1\t100\trs1\tA\tG,T\t30\tq10\tAC=3,4;DP=7\tGT:AD\t1/2:3,4,5";
        assert_eq!(parser.parse_line(line).unwrap().to_string(), line);
    }

    /// A key the header does not define is untyped even under a header, so a
    /// comma list keeps its commas there too.
    #[test]
    fn line_parser_keeps_undefined_keys_as_written_under_a_header() {
        let parser = VcfLineParser::new(&LINE_HEADER, GenomeBuild::GRCh38);
        let line = "chr1\t100\t.\tA\tG,T\t30\tPASS\tAC=3,4;XX=1,2\tGT:YY\t1/2:3,4";
        assert_eq!(parser.parse_line(line).unwrap().to_string(), line);
    }

    /// Typed INFO values that `f32` widening, a dropped missing element or a
    /// missing value read as a flag used to change: `AF=0.1` stays `0.1`
    /// (not `0.10000000149011612`), a missing array element stays `.` so the
    /// list stays aligned with the ALTs, and `DP=.` stays `DP=.` (not `DP`).
    #[test]
    fn line_parser_writes_typed_info_values_back_as_read() {
        let parser = VcfLineParser::new(&LINE_HEADER, GenomeBuild::GRCh38);
        for line in [
            "chr1\t100\t.\tA\tG\t30\tPASS\tAF=0.1\tGT\t0/1",
            "chr1\t100\t.\tA\tG,T\t30\tPASS\tAF=0.1,0.2\tGT\t1/2",
            "chr1\t100\t.\tA\tG,T\t30\tPASS\tAF=0.1,.\tGT\t1/2",
            "chr1\t100\t.\tA\tG,T\t30\tPASS\tAC=.,4\tGT\t1/2",
            "chr1\t100\t.\tA\tG\t30\tPASS\tDP=.\tGT\t0/1",
            "chr1\t100\t.\tA\tG,T\t30\tPASS\tAC=3,4\tGT:AD\t1/2:1,.,3",
            "chr1\t100\t.\tA\tG\t30\tPASS\tF=0.1\tGT\t0/1",
            "chr1\t100\t.\tA\tG\t30\tPASS\tS=a,.\tGT\t0/1",
            "chr1\t100\t.\tA\tG\t30\tPASS\tCL=x,.\tGT\t0/1",
        ] {
            assert_eq!(parser.parse_line(line).unwrap().to_string(), line);
        }
        let record = parser
            .parse_line("chr1\t100\t.\tA\tG\t30\tPASS\tAF=0.1;DP=7;F=0.1;S=a,.;CL=x,.\tGT\t0/1")
            .unwrap();
        assert_eq!(record.info["AF"], InfoValue::FloatArray(vec![0.1]));
        assert_eq!(record.info["DP"], InfoValue::Integer(7));
        assert_eq!(record.info["F"], InfoValue::Float(0.1));
        let strings = |v: [&str; 2]| InfoValue::StringArray(v.map(str::to_string).to_vec());
        assert_eq!(record.info["S"], strings(["a", "."]));
        assert_eq!(record.info["CL"], strings(["x", "."]));
    }

    /// A line whose values do not match the header's definitions (`DP=abc`
    /// for an `Integer` `DP`) is read untyped rather than losing its QUAL,
    /// FILTER, INFO, FORMAT and sample columns.
    #[test]
    fn line_parser_reads_a_line_that_does_not_match_its_header_untyped() {
        let parser = VcfLineParser::new(&LINE_HEADER, GenomeBuild::GRCh38);
        let line = "chr1\t100\trs1\tA\tG\t30\tq10\tAF=0.1;DP=abc\tGT:AD\t0/1:3,4";
        let record = parser.parse_line(line).unwrap();
        assert_eq!(record.to_string(), line);
        assert_eq!(record.quality, Some(30.0));
        assert_eq!(record.filter.as_deref(), Some("q10"));
    }

    /// A line with fewer than eight columns keeps the QUAL and FILTER it has;
    /// a line the VCF reader rejects even untyped is an error rather than a
    /// record missing columns.
    #[test]
    fn line_parser_short_and_rejected_lines() {
        let parser = VcfLineParser::new(&LINE_HEADER, GenomeBuild::GRCh38);
        for line in ["chr1\t100\t.\tA\tG", "chr1\t100\t.\tA\tG\t30\tq10"] {
            let record = parser.parse_line(line).unwrap();
            assert_eq!(
                record,
                crate::vcf::parse_vcf_line_extended_with_build(line, GenomeBuild::GRCh38).unwrap(),
                "{line}"
            );
        }
        for (line, error) in [
            // POS 0 has no start for the VCF reader.
            ("chr1\t0\t.\tA\tG\t30\tq10\t.\tGT\t0/1", "Missing position"),
            // A QUAL that is not a number.
            (
                "chr1\t100\t.\tA\tG\tq30\tq10\t.\tGT\t0/1",
                "invalid float literal",
            ),
            ("chr1\t100\t.\tA\tG\tq30", "Invalid QUAL 'q30'"),
            ("bad\tline", "expected at least 5 fields"),
        ] {
            let message = parser.parse_line(line).unwrap_err().to_string();
            assert!(message.contains(error), "{line}: {message}");
        }
    }

    /// A line a typed record cannot hold, even untyped, is an error rather
    /// than a record missing columns, so a caller can keep the line as read.
    #[test]
    fn line_parser_rejects_a_line_a_record_cannot_hold() {
        let two_samples = [
            &LINE_HEADER[..LINE_HEADER.len() - 1],
            &["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2"],
        ]
        .concat();
        for header in [&two_samples[..], &[][..]] {
            let parser = VcfLineParser::new(header, GenomeBuild::GRCh38);
            for line in [
                // A `.` FORMAT with sample columns, as htslib writes it.
                "chr1\t100\t.\tA\tG\t30\tPASS\tDP=3\t.\t.\t.",
                "chr1\t100\t.\tA\tG\t30\tPASS\tDP=3\t.",
                // An empty sample column.
                "chr1\t100\t.\tA\tG\t30\tPASS\tDP=3\tGT\t0/1\t",
                // More subfields than FORMAT keys.
                "chr1\t100\t.\tA\tG\t30\tPASS\tDP=3\tGT:AD\t0/1:1,2:9\t0/1",
                // A repeated INFO key.
                "chr1\t100\t.\tA\tG\t30\tPASS\tDP=3;DP=4\tGT\t0/1\t0/1",
            ] {
                let message = parser.parse_line(line).unwrap_err().to_string();
                assert!(message.contains("cannot hold"), "{line}: {message}");
            }
        }
    }

    /// `read_header_lines` stops at the first data line without consuming it,
    /// and reads nothing from header-less input.
    #[test]
    fn read_header_lines_leaves_the_reader_at_the_first_record() {
        let mut reader = BufReader::new("##a\r\n#CHROM\tPOS\nchr1\t1\n#late\n".as_bytes());
        assert_eq!(
            read_header_lines(&mut reader).unwrap(),
            (vec!["##a".to_string(), "#CHROM\tPOS".to_string()], 2)
        );
        let rest: Vec<String> = reader.lines().collect::<Result<_, _>>().unwrap();
        assert_eq!(rest, ["chr1\t1", "#late"]);

        let mut headerless = BufReader::new("chr1\t1\n".as_bytes());
        assert_eq!(read_header_lines(&mut headerless).unwrap(), (vec![], 0));
        assert_eq!(headerless.lines().count(), 1);
    }

    /// Blank lines before, inside and after the header are skipped and
    /// counted, as htslib skips them, rather than ending the header; the
    /// header ends at its `#CHROM` line, so a `#` line after it is data.
    #[test]
    fn read_header_lines_skips_blank_lines() {
        let mut reader =
            BufReader::new("\n##a\n\r\n##b\n\n#CHROM\tPOS\n\n\r\n#late\nchr1\t1\n".as_bytes());
        let (lines, read) = read_header_lines(&mut reader).unwrap();
        assert_eq!(lines, ["##a", "##b", "#CHROM\tPOS"]);
        assert_eq!(read, 8);
        let rest: Vec<String> = reader.lines().collect::<Result<_, _>>().unwrap();
        assert_eq!(rest, ["#late", "chr1\t1"]);

        let mut blank_then_data = BufReader::new("\n\nchr1\t1\n".as_bytes());
        assert_eq!(
            read_header_lines(&mut blank_then_data).unwrap(),
            (vec![], 2)
        );
        assert_eq!(blank_then_data.lines().count(), 1);
    }
}
