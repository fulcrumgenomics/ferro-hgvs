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

use super::record::{percent_encode_info_value, InfoValue, VcfRecord};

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
        // Read the raw line first, so INFO string values can be kept as
        // written (see `convert_info_value`), then build the typed record.
        let mut raw = nvcf::Record::default();
        if self.inner.read_record(&mut raw).map_err(io_error)? == 0 {
            return Ok(None); // EOF
        }
        let record = nvcf::variant::RecordBuf::try_from_variant_record(&self.header.inner, &raw)
            .map_err(io_error)?;
        let vcf_record = convert_record(
            &record,
            raw.info().as_ref(),
            self.genome_build,
            &self.header,
        )?;
        Ok(Some(vcf_record))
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
    genome_build: GenomeBuild,
    header: &VcfHeader,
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

    // Filter
    let filter = {
        let filters = record.filters();
        if filters.is_pass() {
            None // PASS
        } else {
            let filter_strs: Vec<_> = filters
                .iter(&header.inner)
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

    // INFO fields - use the RecordBuf's typed info field directly, with each
    // value's text as written in the line for string values.
    let raw_values: std::collections::HashMap<&str, &str> = raw_info
        .split(';')
        .filter_map(|field| field.split_once('='))
        .collect();
    let mut info = std::collections::HashMap::new();
    for (key, value) in record.info().as_ref() {
        let key_str = key.to_string();
        if let Some(v) = value {
            let info_value = convert_info_value(v, raw_values.get(key.as_str()).copied());
            info.insert(key_str, info_value);
        } else {
            info.insert(key_str, InfoValue::Flag);
        }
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
    let samples: Vec<std::collections::HashMap<String, String>> = samples_buf
        .values()
        .map(|sample| {
            sample
                .keys()
                .as_ref()
                .iter()
                .zip(sample.values())
                .filter_map(|(key, value)| {
                    value
                        .as_ref()
                        .map(|v| (key.to_string(), format_sample_value(v)))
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
/// [`InfoValue::Character`] is encoded again when written (see its `Display`),
/// and a character array is held encoded like a string array. An
/// [`InfoValue::String`] or [`InfoValue::StringArray`] holds the text as
/// written to the file instead, like the values the annotator adds, so
/// `VcfRecord`'s `Display` writes each unchanged: a decoded `=`, `;` or `,`
/// would otherwise end the value early. That text comes from `raw`, the value
/// as it appears in the record's INFO column, through [`encode_raw_info_value`]
/// rather than by re-encoding the decoded value: re-encoding cannot restore an
/// escape for a character [`percent_encode_info_value`] leaves literal, such
/// as `%7C` for a `|` inside one ANN subfield, which would otherwise come back
/// as an extra ANN field. Without `raw` the decoded value is re-encoded.
fn convert_info_value(
    value: &nvcf::variant::record_buf::info::field::Value,
    raw: Option<&str>,
) -> InfoValue {
    use nvcf::variant::record_buf::info::field::Value;

    match value {
        Value::Integer(v) => InfoValue::Integer(*v as i64),
        Value::Float(v) => InfoValue::Float(*v as f64),
        Value::Flag => InfoValue::Flag,
        Value::Character(v) => InfoValue::Character(*v),
        Value::String(v) => InfoValue::String(
            raw.map_or_else(|| percent_encode_info_value(v), encode_raw_info_value),
        ),
        Value::Array(arr) => {
            use nvcf::variant::record_buf::info::field::value::Array;
            match arr {
                Array::Integer(vals) => {
                    let ints: Vec<i64> = vals.iter().filter_map(|v| v.map(|i| i as i64)).collect();
                    InfoValue::IntegerArray(ints)
                }
                Array::Float(vals) => {
                    let floats: Vec<f64> =
                        vals.iter().filter_map(|v| v.map(|f| f as f64)).collect();
                    InfoValue::FloatArray(floats)
                }
                Array::Character(vals) => {
                    let chars: Vec<String> = vals
                        .iter()
                        .filter_map(|v| v.map(|c| percent_encode_info_value(&c.to_string())))
                        .collect();
                    InfoValue::StringArray(chars)
                }
                Array::String(vals) => {
                    // A missing element (`.`) is dropped, as noodles reads it
                    // as `None`.
                    let strs: Vec<String> = match raw {
                        Some(raw) => raw
                            .split(',')
                            .filter(|v| *v != ".")
                            .map(encode_raw_info_value)
                            .collect(),
                        None => vals
                            .iter()
                            .filter_map(|v| v.as_deref().map(percent_encode_info_value))
                            .collect(),
                    };
                    InfoValue::StringArray(strs)
                }
            }
        }
    }
}

/// Encode one INFO value as written in the input line for VCF 4.3 output.
///
/// The `%XX` escapes already in `raw` are kept as written, so `%7C` stays
/// `%7C`. A reserved character the input wrote literally, which a VCF 4.2
/// file may do (`=`, or `,` in a `Number=1` value), is encoded as
/// [`percent_encode_info_value`] would, as is a `%` that does not start an
/// escape.
fn encode_raw_info_value(raw: &str) -> String {
    let bytes = raw.as_bytes();
    let mut out = String::with_capacity(raw.len());
    let mut start = 0;
    for (i, c) in raw.char_indices() {
        let is_escape = c == '%'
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
/// genotypes are rendered VCF 4.0/4.3-style (see [`format_genotype`]).
fn format_sample_value(value: &nvcf::variant::record_buf::samples::sample::Value) -> String {
    use nvcf::variant::record_buf::samples::sample::value::Array;
    use nvcf::variant::record_buf::samples::sample::Value;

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
/// for file formats below VCF 4.4 (the project emits VCF 4.3).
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
    /// encoded on output, under the VCF 4.3 header, while the escapes the
    /// input already wrote are kept.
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
        assert_eq!(info, "L=a%3Db,c%3Dd;NOTE=c.2A%3D%2Cx%7Cy 50%25");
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
}
