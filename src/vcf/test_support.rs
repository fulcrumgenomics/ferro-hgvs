//! Fixtures shared by the `vcf` unit-test modules.

use super::record::VcfRecord;

/// A `chr1:1050` record with REF `A` and the given ALTs, inside the
/// transcripts of the `annotate`/`annotator` test databases.
pub(crate) fn record_with_alts(alts: &[&str]) -> VcfRecord {
    VcfRecord::new(
        "chr1".to_string(),
        1050,
        "A".to_string(),
        alts.iter().map(|a| a.to_string()).collect(),
    )
}
