//! Issue #2325: a `g.` position in an intron inside the 3'UTR must be numbered
//! from the flanking exon edge (`c.*N+M` / `c.*N-M`), like 5'UTR and CDS introns
//! (`docs/background/numbering.md`: "introns in the 3'UTR are numbered as normal
//! introns, starting with `c.*` nucleotide numbers").
//!
//! Before the fix, `genome_to_cds` anchored on the last CDS base and folded the
//! edge's `*N` into the offset, so `g.1025G>A` rendered as `c.*18+2G>A` and could
//! not be projected back.
//!
//! PR-CI-runnable: MockProvider two-exon fixture, no reference manifest. This is
//! the fixture from the issue, driven through [`VariantProjector`], the
//! production caller of `genome_to_cds_on_build`.

use ferro_hgvs::data::cdot::{CdotMapper, CdotTranscript};
use ferro_hgvs::data::projection::Projector;
use ferro_hgvs::reference::mock::MockProvider;
use ferro_hgvs::reference::transcript::{Exon, ManeStatus, Strand as TxStrand, Transcript};
use ferro_hgvs::reference::Strand;
use ferro_hgvs::VariantProjector;

const TX: &str = "NM_UTR.1";
const CONTIG: &str = "chr1";

/// Plus-strand two-exon transcript. 5'UTR `GCCACC` (c.-6..c.-1), CDS
/// `ATGGCTAAAGGCTGGTAA` (c.1..c.18), then 3'UTR. Exon 1 ends one base into the
/// 3'UTR, so `c.*1` is the last base of exon 1 and `c.*2` the first of exon 2.
///
/// ```text
/// exon 1: tx  1..25  g.1000..1024   (c.-6 .. c.*1)
/// intron:            g.1025..1124   (100 bp, GTAAGT...TTTCAG)
/// exon 2: tx 26..38  g.1125..1137   (c.*2 .. c.*14)
/// ```
fn fixture() -> VariantProjector<MockProvider> {
    let exon1 = "GCCACCATGGCTAAAGGCTGGTAAC";
    let intron = format!("GTAAGT{}TTTCAG", "T".repeat(88));
    let exon2 = "ACGTACGTACGTA";
    assert_eq!((exon1.len(), intron.len(), exon2.len()), (25, 100, 13));

    let mut cdot = CdotMapper::new();
    cdot.add_transcript(
        TX.to_string(),
        CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("UTRGENE".to_string()),
            contig: CONTIG.to_string(),
            strand: Strand::Plus,
            // cdot exons: [g_start (1-based), g_end (exclusive), tx_start
            // (0-based), tx_end (exclusive)].
            exons: vec![[1000, 1025, 0, 25], [1125, 1138, 25, 38]],
            cds_start: Some(6),
            cds_end: Some(24),
            gene_id: None,
            protein: None,
            exon_cigars: Vec::new(),
        },
    );

    let mut provider = MockProvider::new();
    provider.add_transcript(Transcript::new(
        TX.to_string(),
        Some("UTRGENE".to_string()),
        TxStrand::Plus,
        format!("{exon1}{exon2}"),
        Some(7),
        Some(24),
        vec![
            Exon::with_genomic(1, 1, 25, 1000, 1024),
            Exon::with_genomic(2, 26, 38, 1125, 1137),
        ],
        Some(CONTIG.to_string()),
        Some(1000),
        Some(1137),
        Default::default(),
        ManeStatus::default(),
        None,
        None,
    ));
    provider.add_genomic_sequence(
        CONTIG,
        format!(
            "{}{exon1}{intron}{exon2}{}",
            "N".repeat(999),
            "N".repeat(100)
        ),
    );
    VariantProjector::new(Projector::new(cdot), provider)
}

fn coding(vp: &VariantProjector<MockProvider>, input: &str) -> String {
    vp.project(input, TX)
        .unwrap_or_else(|e| panic!("project {input}: {e}"))
        .coding
        .unwrap_or_else(|| panic!("no c. axis for {input}"))
        .to_string()
}

fn genomic(vp: &VariantProjector<MockProvider>, input: &str) -> String {
    vp.project(input, TX)
        .unwrap_or_else(|e| panic!("project {input}: {e}"))
        .genomic
        .unwrap_or_else(|| panic!("no g. axis for {input}"))
        .to_string()
}

/// Every row of the issue's table: the `c.` names the flanking exon edge, with a
/// `+` offset from the upstream edge (`c.*1`) and a `-` offset from the
/// downstream edge (`c.*2`), and never a zero offset.
#[test]
fn utr3_intron_positions_anchor_at_the_flanking_exon_edge() {
    let vp = fixture();
    for (g, expected) in [
        ("chr1:g.1025G>A", "c.*1+1G>A"),
        ("chr1:g.1026T>A", "c.*1+2T>A"),
        ("chr1:g.1074T>A", "c.*1+50T>A"),
        ("chr1:g.1075T>A", "c.*2-50T>A"),
        ("chr1:g.1123A>T", "c.*2-2A>T"),
        ("chr1:g.1124G>A", "c.*2-1G>A"),
    ] {
        let c = coding(&vp, g);
        assert_eq!(
            c,
            format!("chr1({TX}):{expected}"),
            "{g} must anchor at the exon edge"
        );
        // The rendered c. must project back to the same g. (the old output
        // failed with "Cannot map tx position ... to genome").
        assert_eq!(genomic(&vp, &c), g, "{c} must round-trip to {g}");
    }
}

/// The issue's c. -> g. -> c. rows: a spec-form 3'UTR intronic input survives
/// the round trip unchanged.
#[test]
fn utr3_intron_c_input_round_trips() {
    let vp = fixture();
    for input in ["chr1(NM_UTR.1):c.*1+1G>A", "chr1(NM_UTR.1):c.*2-1G>A"] {
        let g = genomic(&vp, input);
        assert_eq!(coding(&vp, &g), input, "{input} via {g}");
    }
}
