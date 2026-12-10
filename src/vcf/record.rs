//! VCF record representation
//!
//! This module provides a VCF record type for representing variants
//! from VCF (Variant Call Format) files.

use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fmt;

use crate::reference::transcript::GenomeBuild;

/// Whether `alt` is an ALT value the VCF specification reserves for something
/// other than a literal allele sequence, so it can never be written as an HGVS
/// variant:
///
/// - `.`, the missing value (a monomorphic site);
/// - `*`, an allele missing because of an overlapping deletion;
/// - a symbolic allele in angle brackets: `<NON_REF>`, `<*>`, `<DEL>`, …;
/// - a breakend: `G]17:198982]`, `[13:123456[T`, or a single breakend such as
///   `G.` or `.A`.
///
/// These are routine in gVCF and joint-called data. Annotation skips them
/// without reporting an [`AlleleFailure`](super::AlleleFailure); that type is
/// reserved for a literal allele that could not be converted.
pub fn is_reserved_allele(alt: &str) -> bool {
    alt == "."
        || alt == "*"
        || (alt.len() >= 2 && alt.starts_with('<') && alt.ends_with('>'))
        || alt.contains('[')
        || alt.contains(']')
        || (alt.len() >= 2 && (alt.starts_with('.') || alt.ends_with('.')))
}

/// A single VCF record representing one variant
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VcfRecord {
    /// Chromosome name (e.g., "chr1", "1", "X", "chrM")
    pub chrom: String,

    /// 1-based position of the first base in the reference allele
    pub pos: u64,

    /// Variant identifier (e.g., rsID), None if "."
    #[serde(skip_serializing_if = "Option::is_none")]
    pub id: Option<String>,

    /// Reference allele (non-empty string of ACGTN)
    pub reference: String,

    /// Alternate allele(s) - at least one for variant records
    pub alternate: Vec<String>,

    /// Phred-scaled quality score, None if "." or not present
    #[serde(skip_serializing_if = "Option::is_none")]
    pub quality: Option<f32>,

    /// FILTER column: `None` is a missing FILTER (`.`, filters not applied),
    /// `Some("PASS")` a record that passed them, and any other `Some` the
    /// failed filter name(s), `;`-separated
    #[serde(skip_serializing_if = "Option::is_none")]
    pub filter: Option<String>,

    /// INFO field key-value pairs
    #[serde(default)]
    pub info: HashMap<String, InfoValue>,

    /// FORMAT field specification (e.g., "GT:DP:GQ")
    #[serde(skip_serializing_if = "Option::is_none")]
    pub format: Option<String>,

    /// Sample genotype data, one HashMap per sample
    #[serde(default)]
    pub samples: Vec<HashMap<String, String>>,

    /// Genome build/assembly (for reference context)
    #[serde(default)]
    pub genome_build: GenomeBuild,
}

/// INFO field value types
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum InfoValue {
    /// Flag (presence indicates true)
    Flag,
    /// Integer value
    Integer(i64),
    /// Float value
    Float(f64),
    /// String value, held percent-encoded as written to the file (see
    /// [`percent_encode_info_value`]); decode it with
    /// [`percent_decode_info_value`] to read the text.
    String(String),
    /// Character value, held decoded; `Display` percent-encodes it like a
    /// string value (see [`percent_encode_info_value`]), also encoding all ASCII
    /// controls and writing a dot as `%2E` to distinguish it from a missing value.
    Character(char),
    /// Multiple integer values
    IntegerArray(Vec<i64>),
    /// Multiple float values
    FloatArray(Vec<f64>),
    /// Multiple string values, each held percent-encoded like
    /// [`InfoValue::String`].
    StringArray(Vec<String>),
}

impl fmt::Display for InfoValue {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            InfoValue::Flag => Ok(()),
            InfoValue::Integer(v) => write!(f, "{}", v),
            InfoValue::Float(v) => write!(f, "{}", v),
            InfoValue::String(v) => write!(f, "{}", v),
            InfoValue::Character('.') => write!(f, "%2E"),
            InfoValue::Character(v) if v.is_ascii_control() => write!(f, "%{:02X}", *v as u32),
            InfoValue::Character(v) => {
                write!(f, "{}", percent_encode_info_value(&v.to_string()))
            }
            InfoValue::IntegerArray(v) => {
                let s: Vec<_> = v.iter().map(|x| x.to_string()).collect();
                write!(f, "{}", s.join(","))
            }
            InfoValue::FloatArray(v) => {
                let s: Vec<_> = v.iter().map(|x| x.to_string()).collect();
                write!(f, "{}", s.join(","))
            }
            InfoValue::StringArray(v) => write!(f, "{}", v.join(",")),
        }
    }
}

/// Percent-encode one INFO value for VCF 4.3 output.
///
/// Encodes `%`, `;`, `=` and `,`, along with CR, LF and TAB, as `%XX`:
/// the characters that would end an INFO entry, a key/value pair or a list
/// value early, plus `%` itself so the escape stays unambiguous. HGVS uses
/// `=` for an identity (`c.2A=`). VCF 4.3 (section 1.2) also lists `:`, but
/// it is left literal: it is not a separator inside INFO, and HGVS_C keeps
/// its usual `NM_...:c.` form, as VEP and SnpEff write it. Encode each value
/// separately, before joining a `Number=.` list with `,` or an ANN entry with
/// `|`: those separators must stay literal. Every other character is copied
/// unchanged, including `|`, so a field inside an ANN entry must also have
/// its `|` encoded (as `%7C`) or it adds a field.
pub fn percent_encode_info_value(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    for c in value.chars() {
        match c {
            '%' => out.push_str("%25"),
            ';' => out.push_str("%3B"),
            '=' => out.push_str("%3D"),
            ',' => out.push_str("%2C"),
            '\r' => out.push_str("%0D"),
            '\n' => out.push_str("%0A"),
            '\t' => out.push_str("%09"),
            _ => out.push(c),
        }
    }
    out
}

/// Encode literal percent signs for VCF 4.3+ output, keeping existing
/// `%XX` escapes only when the input version defines them (4.3 or newer).
/// Earlier inputs treat even `%3A` as literal text, so it becomes `%253A`.
pub(crate) fn encode_bare_percent(
    text: &str,
    input_version: (u32, u32),
) -> std::borrow::Cow<'_, str> {
    let bytes = text.as_bytes();
    let mut out = String::new();
    let mut start = 0;
    for (i, _) in text.match_indices('%') {
        let is_escape = input_version >= (4, 3)
            && bytes.get(i + 1).is_some_and(u8::is_ascii_hexdigit)
            && bytes.get(i + 2).is_some_and(u8::is_ascii_hexdigit);
        if !is_escape {
            out.push_str(&text[start..i]);
            out.push_str("%25");
            start = i + 1;
        }
    }
    if start == 0 {
        return std::borrow::Cow::Borrowed(text);
    }
    out.push_str(&text[start..]);
    std::borrow::Cow::Owned(out)
}

/// Encode retained INFO text, keeping list delimiters and version-valid escapes.
/// Literal equals signs are forbidden in INFO values (VCF 4.3, section 1.6.1).
pub(crate) fn encode_retained_info_value(text: &str, input_version: (u32, u32)) -> String {
    encode_bare_percent(text, input_version).replace('=', "%3D")
}

/// Decode `%XX` escapes in one INFO value.
///
/// The inverse of [`percent_encode_info_value`]. It also decodes escapes
/// for characters that encoder leaves literal, such as `%3A` for `:` or
/// VEP's `%3E` for `>`. Split the INFO list on `,` (and an ANN entry on `|`)
/// before decoding, so an encoded `%2C` stays inside its value. A `%` not
/// followed by two hex digits is kept as written. If the decoded bytes are not
/// valid UTF-8 (for example a lone `%FF`), the value is returned undecoded.
pub fn percent_decode_info_value(value: &str) -> String {
    let bytes = value.as_bytes();
    let mut out: Vec<u8> = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            let hex = |b: u8| (b as char).to_digit(16);
            if let (Some(hi), Some(lo)) = (hex(bytes[i + 1]), hex(bytes[i + 2])) {
                out.push((hi * 16 + lo) as u8);
                i += 3;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8(out).unwrap_or_else(|_| value.to_string())
}

impl VcfRecord {
    /// Create a new VCF record with minimal required fields
    pub fn new(chrom: String, pos: u64, reference: String, alternate: Vec<String>) -> Self {
        Self {
            chrom,
            pos,
            id: None,
            reference,
            alternate,
            quality: None,
            filter: None,
            info: HashMap::new(),
            format: None,
            samples: Vec::new(),
            genome_build: GenomeBuild::default(),
        }
    }

    /// Create a VCF record for a SNV (single nucleotide variant)
    pub fn snv(chrom: &str, pos: u64, reference: char, alternate: char) -> Self {
        Self::new(
            chrom.to_string(),
            pos,
            reference.to_string(),
            vec![alternate.to_string()],
        )
    }

    /// Create a VCF record for a deletion
    pub fn deletion(chrom: &str, pos: u64, reference: &str) -> Self {
        let anchor = reference.chars().next().unwrap_or('N');
        Self::new(
            chrom.to_string(),
            pos,
            reference.to_string(),
            vec![anchor.to_string()],
        )
    }

    /// Create a VCF record for an insertion
    pub fn insertion(chrom: &str, pos: u64, anchor: char, inserted: &str) -> Self {
        Self::new(
            chrom.to_string(),
            pos,
            anchor.to_string(),
            vec![format!("{}{}", anchor, inserted)],
        )
    }

    /// Get the end position (1-based, inclusive) of the reference allele.
    ///
    /// Kept for API compatibility; prefer
    /// [`checked_end_pos`](Self::checked_end_pos). When the end is not
    /// representable as a `u64` this saturates (to `u64::MAX` for a REF that
    /// runs past it, to `0` for an empty REF at POS 0), and that value is not a
    /// correct span.
    pub fn end_pos(&self) -> u64 {
        self.checked_end_pos()
            .unwrap_or(match self.reference.len() {
                0 => 0,
                _ => u64::MAX,
            })
    }

    /// Get the end position (1-based, inclusive) of the reference allele, or
    /// `None` when it is not representable as a `u64`.
    ///
    /// The end is `pos + len(REF) - 1`. An empty REF spans no bases, so its end
    /// is `pos - 1`, one before its start. `None` is returned for a REF that
    /// runs past `u64::MAX`, and for an empty REF at POS 0. A 1-base REF at
    /// `u64::MAX` ends at `u64::MAX` and is returned as such.
    pub fn checked_end_pos(&self) -> Option<u64> {
        match self.reference.len() as u64 {
            0 => self.pos.checked_sub(1),
            len => self.pos.checked_add(len - 1),
        }
    }

    /// Check if this is a SNV (single nucleotide variant)
    pub fn is_snv(&self) -> bool {
        self.reference.len() == 1
            && self.alternate.len() == 1
            && self.alternate[0].len() == 1
            && self.reference != self.alternate[0]
    }

    /// Check if this is a simple insertion
    pub fn is_insertion(&self) -> bool {
        self.alternate.len() == 1
            && self.reference.len() == 1
            && self.alternate[0].len() > 1
            && self.alternate[0].starts_with(&self.reference)
    }

    /// Check if this is a simple deletion: the ALT base is the shared padding
    /// base, which precedes the deleted bases, or at `POS=1` (where no base
    /// precedes them) follows them.
    pub fn is_deletion(&self) -> bool {
        self.alternate.len() == 1
            && self.reference.len() > 1
            && self.alternate[0].len() == 1
            && (self.reference.starts_with(&self.alternate[0])
                || (self.pos == 1 && self.reference.ends_with(&self.alternate[0])))
    }

    /// Check if this is a complex variant (delins, MNV, etc.)
    pub fn is_complex(&self) -> bool {
        !self.is_snv() && !self.is_insertion() && !self.is_deletion()
    }

    /// Check if this is a multi-allelic variant
    pub fn is_multiallelic(&self) -> bool {
        self.alternate.len() > 1
    }

    /// Get the variant type as a string
    pub fn variant_type(&self) -> &'static str {
        if self.is_snv() {
            "SNV"
        } else if self.is_insertion() {
            "INS"
        } else if self.is_deletion() {
            "DEL"
        } else if self.is_multiallelic() {
            "MULTI"
        } else {
            "COMPLEX"
        }
    }

    /// Set the variant ID (e.g., rsID)
    pub fn with_id(mut self, id: &str) -> Self {
        self.id = Some(id.to_string());
        self
    }

    /// Set the quality score
    pub fn with_quality(mut self, quality: f32) -> Self {
        self.quality = Some(quality);
        self
    }

    /// Set the filter field
    pub fn with_filter(mut self, filter: &str) -> Self {
        self.filter = Some(filter.to_string());
        self
    }

    /// Add an INFO field
    pub fn with_info(mut self, key: &str, value: InfoValue) -> Self {
        self.info.insert(key.to_string(), value);
        self
    }

    /// Set the genome build
    pub fn with_genome_build(mut self, build: GenomeBuild) -> Self {
        self.genome_build = build;
        self
    }

    /// Get an INFO field value as a string
    pub fn get_info_str(&self, key: &str) -> Option<String> {
        self.info.get(key).map(|v| v.to_string())
    }

    /// Check if the variant passes all filters. A missing FILTER (`None`)
    /// counts as passing.
    pub fn passes_filters(&self) -> bool {
        self.filter.is_none() || self.filter.as_deref() == Some("PASS")
    }

    /// Normalize chromosome name to standard format (add "chr" prefix if missing)
    pub fn normalized_chrom(&self) -> String {
        if self.chrom.starts_with("chr") {
            self.chrom.clone()
        } else {
            format!("chr{}", self.chrom)
        }
    }

    /// Get chromosome name without "chr" prefix
    pub fn bare_chrom(&self) -> &str {
        self.chrom.strip_prefix("chr").unwrap_or(&self.chrom)
    }
}

impl fmt::Display for VcfRecord {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // Format as VCF line
        write!(
            f,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.chrom,
            self.pos,
            self.id.as_deref().unwrap_or("."),
            self.reference,
            // An empty ALT list is a monomorphic site; VCF spells it `.`, and
            // an empty column would make the line unparseable.
            if self.alternate.is_empty() {
                ".".to_string()
            } else {
                self.alternate.join(",")
            },
            self.quality.map_or(".".to_string(), |q| q.to_string()),
            // A missing FILTER stays `.`: writing it as `PASS` would claim the
            // record passed filters that were never applied (#2300).
            self.filter.as_deref().unwrap_or("."),
        )?;

        // INFO field
        if self.info.is_empty() {
            write!(f, "\t.")?;
        } else {
            // `info` is a HashMap, whose iteration order is randomized per run.
            // Emit fields sorted by key so VCF output is deterministic and
            // diffable (the field order is not semantically meaningful).
            let mut info_str: Vec<String> = self
                .info
                .iter()
                .map(|(k, v)| {
                    if matches!(v, InfoValue::Flag) {
                        k.clone()
                    } else {
                        format!("{}={}", k, v)
                    }
                })
                .collect();
            info_str.sort_by(|a, b| {
                let key_a = a.split('=').next().unwrap_or(a.as_str());
                let key_b = b.split('=').next().unwrap_or(b.as_str());
                key_a.cmp(key_b)
            });
            write!(f, "\t{}", info_str.join(";"))?;
        }

        // FORMAT and samples if present
        if let Some(format) = &self.format {
            write!(f, "\t{}", format)?;
            for sample in &self.samples {
                let fields: Vec<_> = format
                    .split(':')
                    .map(|key| sample.get(key).map(|s| s.as_str()).unwrap_or("."))
                    .collect();
                write!(f, "\t{}", fields.join(":"))?;
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reserved_alleles_are_classified() {
        for alt in [
            ".",
            "*",
            "<NON_REF>",
            "<*>",
            "<DEL>",
            "<INS:ME:ALU>",
            "G]17:198982]",
            "]13:123456]T",
            "C[2:321682[",
            "[17:198983[A",
            "G.",
            ".A",
        ] {
            assert!(is_reserved_allele(alt), "{alt} should be reserved");
        }
        for alt in ["A", "G", "ACGT", "N", "X", "", "<", "É"] {
            assert!(!is_reserved_allele(alt), "{alt} is a literal allele");
        }
    }

    /// A monomorphic site has no ALT; the ALT column must read `.`, not be
    /// empty (an empty column is not valid VCF).
    #[test]
    fn display_writes_a_missing_alt_as_dot() {
        let record = VcfRecord::new("chr1".to_string(), 100, "A".to_string(), Vec::new());
        let line = record.to_string();
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols[4], ".", "{line}");
    }

    #[test]
    fn test_percent_encode_info_value_reserved_characters() {
        assert_eq!(percent_encode_info_value("c.2A="), "c.2A%3D");
        assert_eq!(
            percent_encode_info_value("NM_1.1:c.2A=;x,y%\r\n\t"),
            "NM_1.1:c.2A%3D%3Bx%2Cy%25%0D%0A%09"
        );
        // `:` stays literal, as do `|` and `>`, which VCF 4.3 does not reserve.
        assert_eq!(percent_encode_info_value("c.1A>G|x"), "c.1A>G|x");
    }

    #[test]
    fn test_percent_decode_info_value_round_trips() {
        for value in ["c.2A=", "NM_1.1:c.2A=;x,y%\r\n\t", "c.1A>G|x", "", "100%"] {
            assert_eq!(
                percent_decode_info_value(&percent_encode_info_value(value)),
                value
            );
        }
        // Any escape decodes, including `%3A` from a writer that encodes `:`
        // and VEP's `%3E` for `>`; a `%` without two hex digits is kept.
        assert_eq!(
            percent_decode_info_value("NM_1.1%3Ac.2A%3D"),
            "NM_1.1:c.2A="
        );
        assert_eq!(percent_decode_info_value("p.Leu2%3DArg%3E"), "p.Leu2=Arg>");
        assert_eq!(percent_decode_info_value("50%x"), "50%x");
        assert_eq!(percent_decode_info_value("5%"), "5%");
    }

    #[test]
    fn test_new_record() {
        let record = VcfRecord::new(
            "chr1".to_string(),
            12345,
            "A".to_string(),
            vec!["G".to_string()],
        );

        assert_eq!(record.chrom, "chr1");
        assert_eq!(record.pos, 12345);
        assert_eq!(record.reference, "A");
        assert_eq!(record.alternate, vec!["G"]);
        assert!(record.id.is_none());
        assert!(record.quality.is_none());
        assert!(record.passes_filters());
    }

    #[test]
    fn test_snv() {
        let record = VcfRecord::snv("chr1", 100, 'A', 'G');
        assert!(record.is_snv());
        assert!(!record.is_insertion());
        assert!(!record.is_deletion());
        assert_eq!(record.variant_type(), "SNV");
    }

    #[test]
    fn test_deletion() {
        let record = VcfRecord::deletion("chr1", 100, "ATG");
        assert!(record.is_deletion());
        assert!(!record.is_snv());
        assert_eq!(record.variant_type(), "DEL");
        assert_eq!(record.reference, "ATG");
        assert_eq!(record.alternate, vec!["A"]);
    }

    #[test]
    fn right_padded_deletion_at_position_one_is_a_deletion() {
        let mut record = VcfRecord::deletion("chr1", 1, "AC");
        record.alternate = vec!["C".to_string()];
        assert!(record.is_deletion());
        assert!(!record.is_complex());
        assert_eq!(record.variant_type(), "DEL");
        // Elsewhere a right-padded REF/ALT pair is not the VCF deletion form.
        record.pos = 2;
        assert!(!record.is_deletion());
        assert_eq!(record.variant_type(), "COMPLEX");
    }

    #[test]
    fn test_insertion() {
        let record = VcfRecord::insertion("chr1", 100, 'A', "TG");
        assert!(record.is_insertion());
        assert!(!record.is_snv());
        assert_eq!(record.variant_type(), "INS");
        assert_eq!(record.reference, "A");
        assert_eq!(record.alternate, vec!["ATG"]);
    }

    #[test]
    fn test_end_pos() {
        let snv = VcfRecord::snv("chr1", 100, 'A', 'G');
        assert_eq!(snv.end_pos(), 100);

        let del = VcfRecord::deletion("chr1", 100, "ATG");
        assert_eq!(del.end_pos(), 102); // 100, 101, 102
    }

    /// #2296: `end_pos` must not overflow or underflow. A multi-base REF at
    /// `u64::MAX` and an empty REF at POS 0 have no representable end, so
    /// `checked_end_pos` returns `None` and `end_pos` saturates.
    #[test]
    fn test_end_pos_out_of_range_does_not_panic() {
        let max = u64::MAX;

        // A multi-base REF at u64::MAX runs past it.
        for reference in ["AT", "ATG"] {
            let del = VcfRecord::deletion("chr1", max, reference);
            assert_eq!(del.checked_end_pos(), None, "{reference}");
            assert_eq!(del.end_pos(), max, "{reference}");
        }
        // The last REF that fits: two bases ending exactly at u64::MAX.
        let del = VcfRecord::deletion("chr1", max - 1, "AT");
        assert_eq!(del.checked_end_pos(), Some(max));
        assert_eq!(del.end_pos(), max);

        // A 1-base REF at u64::MAX ends there. The old `pos + len - 1` added
        // before subtracting, so it overflowed on this representable case too.
        let snv = VcfRecord::snv("chr1", max, 'A', 'G');
        assert_eq!(snv.checked_end_pos(), Some(max));
        assert_eq!(snv.end_pos(), max);

        // An empty REF spans no bases: its end is one before POS.
        let empty_at_zero = VcfRecord::new("chr1".into(), 0, String::new(), vec!["A".into()]);
        assert_eq!(empty_at_zero.checked_end_pos(), None);
        assert_eq!(empty_at_zero.end_pos(), 0);
        let empty = VcfRecord::new("chr1".into(), 100, String::new(), vec!["A".into()]);
        assert_eq!(empty.checked_end_pos(), Some(99));
        assert_eq!(empty.end_pos(), 99);
    }

    #[test]
    fn test_multiallelic() {
        let record = VcfRecord::new(
            "chr1".to_string(),
            100,
            "A".to_string(),
            vec!["G".to_string(), "T".to_string()],
        );
        assert!(record.is_multiallelic());
        assert_eq!(record.variant_type(), "MULTI");
    }

    #[test]
    fn test_builder_methods() {
        let record = VcfRecord::snv("chr1", 100, 'A', 'G')
            .with_id("rs12345")
            .with_quality(30.0)
            .with_filter("PASS")
            .with_genome_build(GenomeBuild::GRCh38);

        assert_eq!(record.id, Some("rs12345".to_string()));
        assert_eq!(record.quality, Some(30.0));
        assert_eq!(record.filter, Some("PASS".to_string()));
        assert_eq!(record.genome_build, GenomeBuild::GRCh38);
    }

    #[test]
    fn test_info_value_display() {
        assert_eq!(format!("{}", InfoValue::Integer(42)), "42");
        assert_eq!(format!("{}", InfoValue::Float(1.23)), "1.23");
        assert_eq!(format!("{}", InfoValue::String("test".to_string())), "test");
        assert_eq!(
            format!("{}", InfoValue::IntegerArray(vec![1, 2, 3])),
            "1,2,3"
        );
    }

    #[test]
    fn test_chrom_normalization() {
        let record1 = VcfRecord::snv("1", 100, 'A', 'G');
        assert_eq!(record1.normalized_chrom(), "chr1");
        assert_eq!(record1.bare_chrom(), "1");

        let record2 = VcfRecord::snv("chr1", 100, 'A', 'G');
        assert_eq!(record2.normalized_chrom(), "chr1");
        assert_eq!(record2.bare_chrom(), "1");
    }

    #[test]
    fn test_display() {
        let record = VcfRecord::snv("chr1", 12345, 'A', 'G')
            .with_id("rs123")
            .with_quality(30.0);

        let s = format!("{}", record);
        assert!(s.contains("chr1"));
        assert!(s.contains("12345"));
        assert!(s.contains("rs123"));
        assert!(s.contains("A"));
        assert!(s.contains("G"));
    }

    /// A missing FILTER is written as `.`, not `PASS` (#2300): `PASS` would
    /// claim the record passed filters that were never applied.
    #[test]
    fn test_display_writes_missing_filter_as_dot() {
        let record = VcfRecord::snv("chr1", 100, 'A', 'G');
        assert_eq!(record.to_string(), "chr1\t100\t.\tA\tG\t.\t.\t.");
        assert_eq!(
            record.clone().with_filter("PASS").to_string(),
            "chr1\t100\t.\tA\tG\t.\tPASS\t."
        );
        assert_eq!(
            record.with_filter("q10;s50").to_string(),
            "chr1\t100\t.\tA\tG\t.\tq10;s50\t."
        );
    }

    #[test]
    fn test_display_info_fields_are_key_sorted() {
        // INFO is a HashMap; insertion order is irrelevant and iteration order
        // is randomized per run. The Display output must be key-sorted so VCFs
        // are reproducible/diffable regardless of insert order.
        let mut record = VcfRecord::snv("chr1", 100, 'A', 'G');
        record.info.insert(
            "TRANSCRIPT".to_string(),
            InfoValue::String("NM_1".to_string()),
        );
        record
            .info
            .insert("GENE".to_string(), InfoValue::String("BRCA1".to_string()));
        record.info.insert(
            "CONSEQUENCE".to_string(),
            InfoValue::String("missense".to_string()),
        );
        record.info.insert("DB".to_string(), InfoValue::Flag);

        let s = format!("{}", record);
        let info_col = s.split('\t').nth(7).expect("INFO column");
        assert_eq!(
            info_col,
            "CONSEQUENCE=missense;DB;GENE=BRCA1;TRANSCRIPT=NM_1"
        );

        // A non-flag key whose name is a prefix of a flag key must still sort
        // before it: "AF" (with value) < "AF1" (flag). The bare-key sort avoids
        // comparing the '=' separator against the digit '1', which would
        // otherwise place "AF1" before "AF=0.5".
        let mut record2 = VcfRecord::snv("chr1", 100, 'A', 'G');
        record2.info.insert("AF1".to_string(), InfoValue::Flag);
        record2
            .info
            .insert("AF".to_string(), InfoValue::String("0.5".to_string()));
        let s2 = format!("{}", record2);
        let info_col2 = s2.split('\t').nth(7).expect("INFO column");
        assert_eq!(info_col2, "AF=0.5;AF1");
    }

    #[test]
    fn test_passes_filters() {
        let pass1 = VcfRecord::snv("chr1", 100, 'A', 'G');
        assert!(pass1.passes_filters());

        let pass2 = VcfRecord::snv("chr1", 100, 'A', 'G').with_filter("PASS");
        assert!(pass2.passes_filters());

        let fail = VcfRecord::snv("chr1", 100, 'A', 'G').with_filter("LowQual");
        assert!(!fail.passes_filters());
    }
}
