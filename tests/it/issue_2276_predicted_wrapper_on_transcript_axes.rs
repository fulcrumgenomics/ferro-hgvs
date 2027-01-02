//! #2276: a predicted (uncertain) variant stays predicted on every projected
//! axis. The `(…)` wrapper says the change was "theoretically deduced" rather
//! than "experimentally determined" (`recommendations/general.md:12`, and `:85`
//! for the parentheses), and a single projection result must not say both.
//!
//! Before this change the `n.` axis was built from the bare edit on every path,
//! and the `c.` axis was too whenever projection went through the genome pivot,
//! so `NC_000001.11(NM_TX1.1):c.(5G>T)` projected to `c.5G>T` and `n.5G>T`
//! beside a `g.(1004G>T)` that kept its wrapper.
//!
//! One 9-base transcript, `ATGCGCTAA`, on `NC_000001.11:1000-1008`, so `c.5`
//! is `n.5` is `g.1004`.

use ferro_hgvs::data::cdot::{CdotMapper, CdotTranscript};
use ferro_hgvs::data::projection::Projector;
use ferro_hgvs::reference::mock::MockProvider;
use ferro_hgvs::reference::transcript::{Exon, ManeStatus, Strand as TxStrand, Transcript};
use ferro_hgvs::reference::Strand;
use ferro_hgvs::VariantProjector;

fn fixture() -> VariantProjector<MockProvider> {
    let mut cdot = CdotMapper::new();
    cdot.add_transcript(
        "NM_TX1.1".to_string(),
        CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("GENE1".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Plus,
            exons: vec![[1000, 1009, 0, 9]],
            cds_start: Some(0),
            cds_end: Some(9),
            gene_id: None,
            protein: None,
            exon_cigars: Vec::new(),
        },
    );
    let mut provider = MockProvider::new();
    provider.add_transcript(Transcript::new(
        "NM_TX1.1".to_string(),
        Some("GENE1".to_string()),
        TxStrand::Plus,
        "ATGCGCTAA".to_string(),
        Some(1),
        Some(9),
        vec![Exon::new(1, 1, 9)],
        Some("NC_000001.11".to_string()),
        Some(1000),
        Some(1008),
        Default::default(),
        ManeStatus::default(),
        None,
        None,
    ));
    provider.add_genomic_sequence(
        "NC_000001.11",
        format!("{}ATGCGCTAA{}", "N".repeat(999), "N".repeat(100)),
    );
    VariantProjector::new(Projector::new(cdot), provider)
}

/// The `(coding, noncoding, genomic)` axes of projecting `input` onto `NM_TX1.1`.
fn axes(input: &str) -> (Option<String>, Option<String>, Option<String>) {
    let v = ferro_hgvs::parse_hgvs(input).unwrap_or_else(|e| panic!("{input} parses: {e}"));
    let p = fixture()
        .project_variant(&v, "NM_TX1.1")
        .unwrap_or_else(|e| panic!("{input} projects: {e}"));
    (
        p.coding.map(|v| v.to_string()),
        p.noncoding.map(|v| v.to_string()),
        p.genomic.map(|v| v.to_string()),
    )
}

fn some(s: &str) -> Option<String> {
    Some(s.to_string())
}

/// Bare `NM_` input, the direct `c.` path: `c.` is the input itself, so it
/// always kept the wrapper; `n.` is reframed from it and used to drop it.
#[test]
fn a_predicted_coding_input_stays_predicted_on_the_noncoding_axis() {
    assert_eq!(
        axes("NM_TX1.1:c.(5G>T)"),
        (some("NM_TX1.1:c.(5G>T)"), some("NM_TX1.1:n.(5G>T)"), None),
    );
}

/// Parent-framed input, the genome pivot: both transcript axes used to be
/// rebuilt certain from the pivot while `g.` kept the wrapper.
#[test]
fn a_predicted_parent_framed_input_stays_predicted_on_every_axis() {
    assert_eq!(
        axes("NC_000001.11(NM_TX1.1):c.(5del)"),
        (
            some("NC_000001.11(NM_TX1.1):c.(5del)"),
            some("NC_000001.11(NM_TX1.1):n.(5del)"),
            some("NC_000001.11:g.(1004del)"),
        ),
    );
}

/// A predicted `g.` input carries its wrapper onto both transcript axes.
#[test]
fn a_predicted_genomic_input_stays_predicted_on_the_transcript_axes() {
    assert_eq!(
        axes("NC_000001.11:g.(1004G>T)"),
        (
            some("NC_000001.11(NM_TX1.1):c.(5G>T)"),
            some("NC_000001.11(NM_TX1.1):n.(5G>T)"),
            some("NC_000001.11:g.(1004G>T)"),
        ),
    );
}

/// In a cis allele the wrapper belongs to its member alone: the predicted
/// member keeps it on every axis and the observed member does not gain one.
#[test]
fn a_predicted_allele_member_stays_predicted_and_its_sibling_stays_observed() {
    assert_eq!(
        axes("NC_000001.11(NM_TX1.1):c.[(5G>T);7T>C]"),
        (
            some("NC_000001.11(NM_TX1.1):c.[(5G>T);7T>C]"),
            some("NC_000001.11(NM_TX1.1):n.[(5G>T);7T>C]"),
            some("NC_000001.11:g.[(1004G>T);1006T>C]"),
        ),
    );
}

/// The discriminating case: an observed input gains no wrapper anywhere. An
/// over-eager fix (e.g. always wrapping the transcript axes, by analogy with
/// `r.`, which is always predicted) passes every test above and fails this one.
#[test]
fn an_observed_input_gains_no_wrapper() {
    assert_eq!(
        axes("NC_000001.11(NM_TX1.1):c.5G>T"),
        (
            some("NC_000001.11(NM_TX1.1):c.5G>T"),
            some("NC_000001.11(NM_TX1.1):n.5G>T"),
            some("NC_000001.11:g.1004G>T"),
        ),
    );
}

/// The `n.` axis of `input`, checked to read back as itself.
fn noncoding(input: &str) -> String {
    let n = axes(input)
        .1
        .unwrap_or_else(|| panic!("{input} carries an n. form"));
    let read_back = ferro_hgvs::parse_hgvs(&n).unwrap_or_else(|e| panic!("{input} -> {n}: {e}"));
    assert_eq!(read_back.to_string(), n, "{input}: n. reads back as itself");
    n
}

/// Codon 2 is `CGC`, so the `n.` axis re-derives `c.4_6delinsAGA` as `4C>A` and
/// `6C>A` (#1712). In a cis allele the parts of a predicted member are each
/// marked, because `[(4C>A;6C>A)]` cannot stand inside another bracket, and the
/// observed sibling stays observed.
#[test]
fn the_parts_of_a_predicted_split_member_are_each_predicted_in_cis() {
    assert_eq!(
        noncoding("NM_TX1.1:c.[(4_6delinsAGA);8A>C]"),
        "NM_TX1.1:n.[(4C>A);(6C>A);8A>C]"
    );
    assert_eq!(
        noncoding("NC_000001.11(NM_TX1.1):c.[(4_6delinsAGA);8A>C]"),
        "NC_000001.11(NM_TX1.1):n.[(4C>A);(6C>A);8A>C]"
    );
}

/// Certainty is each member's own: two predicted members stay predicted, and an
/// observed member that splits beside a predicted one stays observed.
#[test]
fn each_member_of_a_cis_allele_keeps_its_own_certainty_when_one_splits() {
    for (input, expected) in [
        (
            "NM_TX1.1:c.[(4_6delinsAGA);(8A>C)]",
            "NM_TX1.1:n.[(4C>A);(6C>A);(8A>C)]",
        ),
        (
            "NM_TX1.1:c.[4_6delinsAGA;(8A>C)]",
            "NM_TX1.1:n.[4C>A;6C>A;(8A>C)]",
        ),
        (
            "NM_TX1.1:c.[4_6delinsAGA;8A>C]",
            "NM_TX1.1:n.[4C>A;6C>A;8A>C]",
        ),
        ("NM_TX1.1:c.[(4C>A);8A>C]", "NM_TX1.1:n.[(4C>A);8A>C]"),
    ] {
        assert_eq!(noncoding(input), expected, "{input}");
    }
}

/// In trans the parts stay together as one haplotype. They are marked one by
/// one there too: `n.[(4C>A;6C>A)];[8A>C]` does not parse, and leaving the
/// haplotype's own marker in place rendered it as the observed `[4C>A;6C>A]`.
#[test]
fn a_predicted_split_member_stays_one_predicted_haplotype_in_trans() {
    assert_eq!(
        noncoding("NM_TX1.1:c.[(4_6delinsAGA)];[8A>C]"),
        "NM_TX1.1:n.[(4C>A);(6C>A)];[8A>C]"
    );
    assert_eq!(
        noncoding("NM_TX1.1:c.[4_6delinsAGA];[(8A>C)]"),
        "NM_TX1.1:n.[4C>A;6C>A];[(8A>C)]"
    );
}

/// With unknown phase a member of several edits has no flat form, so the `n.`
/// axis is withheld with the reason, as it is for an observed member. A
/// predicted member that does not split is unaffected.
#[test]
fn a_predicted_split_member_withholds_the_noncoding_axis_of_a_phase_unknown_allele() {
    for input in [
        "NM_TX1.1:c.(4_6delinsAGA)(;)8A>C",
        "NM_TX1.1:c.4_6delinsAGA(;)(8A>C)",
    ] {
        let v = ferro_hgvs::parse_hgvs(input).expect("parses");
        let p = fixture()
            .project_variant(&v, "NM_TX1.1")
            .expect("the allele projects");
        assert!(p.coding.is_some(), "{input}: the c. axis is unaffected");
        assert_eq!(p.noncoding.map(|n| n.to_string()), None, "{input}");
        let reason = p
            .axis_decline_reasons
            .noncoding
            .expect("the decline carries its reason");
        assert!(reason.contains("several edits"), "{input}: {reason}");
    }
    assert_eq!(
        noncoding("NM_TX1.1:c.(4C>A)(;)8A>C"),
        "NM_TX1.1:n.(4C>A)(;)8A>C"
    );
}

/// A predicted member with no sibling keeps one wrapper around the whole change,
/// as the same change written without the brackets does.
#[test]
fn a_lone_predicted_split_member_keeps_the_whole_allele_wrapper() {
    for input in ["NM_TX1.1:c.(4_6delinsAGA)", "NM_TX1.1:c.[(4_6delinsAGA)]"] {
        assert_eq!(noncoding(input), "NM_TX1.1:n.[(4C>A;6C>A)]", "{input}");
    }
}
