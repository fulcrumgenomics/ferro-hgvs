//! Pinned outputs of `vcf_to_genomic_hgvs` (#2288).
//!
//! Before #2288 the reference-free VCF → `g.` conversion emitted strings the
//! crate's own parser rejects: a left-anchored insertion became a single-position
//! `g.12346insTG` and an identity became an empty `g.12346delins`. Each row pins
//! the exact emission for one input class, and every accepted row is re-parsed
//! so an unparseable emission cannot return silently.

use ferro_hgvs::hgvs::parser::parse_hgvs;
use ferro_hgvs::vcf::{vcf_to_genomic_hgvs, VcfRecord};
use ferro_hgvs::FerroError;

fn chr1(pos: u64, reference: &str, alt: &str) -> VcfRecord {
    VcfRecord::new(
        "chr1".to_string(),
        pos,
        reference.to_string(),
        vec![alt.to_string()],
    )
}

/// `(POS, REF, ALT, expected HGVS)` for records the conversion accepts.
const ACCEPTED: &[(u64, &str, &str, &str)] = &[
    // Insertions sit between their two flanking positions.
    (12345, "A", "ATG", "NC_000001.11:g.12345_12346insTG"),
    (12345, "A", "TGA", "NC_000001.11:g.12344_12345insTG"),
    (12345, "AC", "ATGC", "NC_000001.11:g.12345_12346insTG"),
    (2, "A", "TGA", "NC_000001.11:g.1_2insTG"),
    // Identity spans the untrimmed REF.
    (12345, "A", "A", "NC_000001.11:g.12345A="),
    // Mixed case folds before trimming.
    (12345, "A", "aT", "NC_000001.11:g.12345_12346insT"),
    (12345, "a", "A", "NC_000001.11:g.12345A="),
    // Unchanged edit kinds.
    (12345, "A", "G", "NC_000001.11:g.12345A>G"),
    // A deletion names no bases (#2293).
    (12345, "ATG", "A", "NC_000001.11:g.12346_12347del"),
];

/// `(POS, REF, ALT, error substring)` for records the conversion refuses.
const REFUSED: &[(u64, &str, &str, &str)] = &[
    (1, "A", "TGA", "first base"),
    (12345, "", "A", "Empty REF"),
    (0, "A", "G", "Position 0"),
    (0, "AC", "AG", "Position 0"),
];

#[test]
fn accepted_records_emit_pinned_parseable_hgvs() {
    for &(pos, reference, alt, expected) in ACCEPTED {
        let emitted = vcf_to_genomic_hgvs(&chr1(pos, reference, alt), 0)
            .unwrap_or_else(|e| panic!("{pos} {reference}/{alt}: {e}"))
            .to_string();
        assert_eq!(emitted, expected, "{pos} {reference}/{alt}");
        let reparsed = parse_hgvs(&emitted)
            .unwrap_or_else(|e| panic!("emitted {emitted:?} does not parse: {e}"));
        assert_eq!(reparsed.to_string(), emitted);
    }
}

#[test]
fn invalid_records_are_refused() {
    for &(pos, reference, alt, needle) in REFUSED {
        match vcf_to_genomic_hgvs(&chr1(pos, reference, alt), 0) {
            Err(FerroError::ConversionError { msg }) => assert!(
                msg.contains(needle),
                "{pos} {reference}/{alt}: expected {needle:?} in {msg:?}"
            ),
            other => panic!("{pos} {reference}/{alt}: expected refusal, got {other:?}"),
        }
    }
}
