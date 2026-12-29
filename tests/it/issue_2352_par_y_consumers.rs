//! PAR-Y must remain a stable identity discriminator after parsing, including
//! provider misses, version selection, and accession reconstruction.

use ferro_hgvs::cli::project::{project_axis, Axis};
use ferro_hgvs::data::cdot::CdotMapper;
use ferro_hgvs::data::projection::Projector;
use ferro_hgvs::normalize::Normalizer;
use ferro_hgvs::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
use ferro_hgvs::reference::{JsonProvider, MultiFastaProvider, ReferenceProvider};
use ferro_hgvs::{parse_hgvs, FerroError, VariantProjector};
use std::io::Write;
use std::sync::Arc;

const X: &str = "ENST00000000001.1";
const Y: &str = "ENST00000000001.1_PAR_Y";
const Y_BASE: &str = "ENST00000000001_PAR_Y";
const Y2: &str = "ENST00000000001.2_PAR_Y";
const Y10: &str = "ENST00000000001.10_PAR_Y";
const X100: &str = "ENST00000000001.100";
const PY: &str = "ENSP00000000001.1_PAR_Y";

fn transcript(id: &str, sequence: &str) -> Transcript {
    Transcript::new(
        id.to_string(),
        Some("PAR".to_string()),
        Strand::Plus,
        Some(sequence.to_string()),
        Some(1),
        Some(9),
        vec![Exon::new(1, 1, 9)],
        None,
        None,
        None,
        GenomeBuild::GRCh38,
        ManeStatus::None,
        None,
        None,
    )
}

/// Generate both FASTA and FAI, without a manifest or external indexing tool.
fn indexed_fasta(entries: &[(&str, &str)]) -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    let mut fasta = std::fs::File::create(dir.path().join("tx.fna")).unwrap();
    let mut fai = std::fs::File::create(dir.path().join("tx.fna.fai")).unwrap();
    let mut offset = 0;
    for (id, sequence) in entries {
        offset += id.len() + 2;
        writeln!(fasta, ">{id}\n{sequence}").unwrap();
        writeln!(
            fai,
            "{id}\t{}\t{offset}\t{}\t{}",
            sequence.len(),
            sequence.len(),
            sequence.len() + 1
        )
        .unwrap();
        offset += sequence.len() + 1;
    }
    dir
}

#[test]
fn review_json_par_y_transcript_fallback_ranks_numeric_versions_and_raw_keys() {
    for _ in 0..32 {
        let mut provider = JsonProvider::new();
        for id in [Y2, Y10, "ENST00000000001.010_PAR_Y"] {
            provider.add_transcript(transcript(id, "ATGAAATAA"));
            assert_eq!(provider.get_transcript(id).unwrap().id, id);
        }
        assert_eq!(provider.get_transcript(Y_BASE).unwrap().id, Y10);
        assert!(provider.get_transcript(Y).is_err());
    }
}

#[test]
fn review_json_par_y_build_lookup_ranks_siblings_but_prefers_exact_keys() {
    for exact_bare in [false, true] {
        for _ in 0..32 {
            let mut provider = JsonProvider::new();
            for id in [Y2, Y10, "ENST00000000001.010_PAR_Y"] {
                provider.add_transcript_on_build("GRCh37", transcript(id, "ATGAAATAA"));
            }
            provider.add_transcript_on_build(
                "GRCh38",
                transcript("ENST00000000001.100_PAR_Y", "ATGCCCTAA"),
            );
            if exact_bare {
                provider.add_transcript_on_build("GRCh37", transcript(Y_BASE, "ATGTTTTAA"));
            }
            let input = parse_hgvs(&format!("NC_000024.9({Y_BASE}):n.4A>C")).unwrap();
            assert_eq!(
                provider.get_transcript_for_variant(&input).unwrap().id,
                if exact_bare { Y_BASE } else { Y10 }
            );
            let exact = parse_hgvs(&format!("NC_000024.9({Y2}):n.4A>C")).unwrap();
            assert_eq!(provider.get_transcript_for_variant(&exact).unwrap().id, Y2);
        }
    }
}

#[cfg(feature = "mmap")]
#[test]
fn review_mmap_par_y_fallback_ranks_numeric_versions_and_raw_keys() {
    for _ in 0..32 {
        let (mut provider, _dir) = mmap_provider(Y2);
        for id in [Y10, "ENST00000000001.010_PAR_Y"] {
            provider.add_transcript(transcript(id, "ATGAAATAA"));
        }
        assert_eq!(provider.get_transcript(Y_BASE).unwrap().id, Y10);
        assert_eq!(provider.get_transcript(Y2).unwrap().id, Y2);
        // mmap retains its existing versioned-miss fallback within this identity.
        assert_eq!(provider.get_transcript(Y).unwrap().id, Y10);
    }
}

#[cfg(feature = "mmap")]
#[test]
fn review_mmap_par_y_missing_version_prefers_explicit_zero_over_bare_key() {
    const ZERO: &str = "ENST00000000001.0_PAR_Y";
    for _ in 0..32 {
        let (mut provider, _dir) = mmap_provider(Y_BASE);
        provider.add_transcript(transcript(ZERO, "ATGCCCTAA"));
        let selected = provider.get_transcript(Y).unwrap();
        assert_eq!(selected.id, ZERO);
        assert_eq!(selected.sequence.as_deref(), Some("ATGCCCTAA"));
        assert_eq!(provider.get_transcript(Y_BASE).unwrap().id, Y_BASE);
        assert_eq!(provider.get_transcript(ZERO).unwrap().id, ZERO);
    }
}

#[test]
fn review_json_par_y_protein_sequence_and_length_use_the_same_ranked_sibling() {
    for _ in 0..32 {
        let mut provider = JsonProvider::new();
        provider.add_protein("ENSP00000000001.2_PAR_Y", "AA");
        provider.add_protein("ENSP00000000001.10_PAR_Y", "MMMM");
        provider.add_protein("ENSP00000000001.010_PAR_Y", "WWWWW");
        assert_eq!(
            provider
                .get_protein_length("ENSP00000000001_PAR_Y")
                .unwrap(),
            4
        );
        assert_eq!(
            provider
                .get_protein_sequence("ENSP00000000001_PAR_Y", 0, 4)
                .unwrap(),
            "MMMM"
        );
        assert_eq!(
            provider
                .get_protein_length("ENSP00000000001.2_PAR_Y")
                .unwrap(),
            2
        );
        assert_eq!(
            provider
                .get_protein_sequence("ENSP00000000001.2_PAR_Y", 0, 2)
                .unwrap(),
            "AA"
        );
        assert_eq!(provider.get_protein_length(PY).unwrap(), 0);
        assert!(provider.get_protein_sequence(PY, 0, 1).is_err());
    }
}

#[cfg(feature = "mmap")]
fn mmap_provider(
    id: &str,
) -> (
    ferro_hgvs::reference::fasta::MmapFastaProvider,
    tempfile::TempDir,
) {
    let dir = indexed_fasta(&[(id, "ATGAAATAA")]);
    let mut provider =
        ferro_hgvs::reference::fasta::MmapFastaProvider::new(dir.path().join("tx.fna")).unwrap();
    provider.add_transcript(transcript(id, "ATGAAATAA"));
    (provider, dir)
}

#[cfg(feature = "mmap")]
#[test]
fn mmap_missing_y_declines_instead_of_serving_x() {
    let (provider, _dir) = mmap_provider(X);
    let input = parse_hgvs("ENST00000000001.1_PAR_Y:c.4A>C").unwrap();
    let result = provider.get_transcript_for_accession(input.accession().unwrap());
    assert!(
        matches!(result, Err(FerroError::ReferenceNotFound { .. })),
        "{result:?}"
    );
}

#[cfg(feature = "mmap")]
#[test]
fn mmap_missing_x_declines_instead_of_serving_y() {
    let (provider, _dir) = mmap_provider(Y);
    let input = parse_hgvs("ENST00000000001.1:c.4A>C").unwrap();
    let result = provider.get_transcript_for_accession(input.accession().unwrap());
    assert!(
        matches!(result, Err(FerroError::ReferenceNotFound { .. })),
        "{result:?}"
    );
}

#[cfg(feature = "mmap")]
#[test]
fn mmap_bare_y_resolves_versioned_y() {
    let (provider, _dir) = mmap_provider(Y);
    let input = parse_hgvs("ENST00000000001_PAR_Y:c.4A>C").unwrap();
    let tx = provider
        .get_transcript_for_accession(input.accession().unwrap())
        .unwrap();
    assert_eq!(tx.id, Y);
    assert_eq!(tx.sequence.as_deref(), Some("ATGAAATAA"));
}

#[test]
fn multi_fasta_missing_twins_decline_in_both_directions() {
    for (stored, requested) in [(X, Y), (Y, X)] {
        let dir = indexed_fasta(&[(stored, "ATGAAATAA")]);
        let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
        let input = parse_hgvs(&format!("{requested}:c.4A>C")).unwrap();
        let result = provider.get_transcript_for_accession(input.accession().unwrap());
        assert!(
            matches!(result, Err(FerroError::ReferenceNotFound { .. })),
            "{stored} -> {requested}: {result:?}"
        );
    }
}

fn ranked_fasta() -> (MultiFastaProvider, tempfile::TempDir) {
    let dir = indexed_fasta(&[(Y2, "ATGAAATAA"), (Y10, "ATGCCCTAA"), (X100, "ATGGGGTAA")]);
    let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
    (provider, dir)
}

#[test]
fn multi_fasta_bare_y_uses_highest_numeric_y_not_x() {
    let (provider, _dir) = ranked_fasta();
    let input = parse_hgvs("ENST00000000001_PAR_Y:n.4A>C").unwrap();
    let tx = provider
        .get_transcript_for_accession(input.accession().unwrap())
        .unwrap();
    assert_eq!(tx.id, Y10);
    assert_eq!(tx.sequence.as_deref(), Some("ATGCCCTAA"));
    let x = provider.get_transcript("ENST00000000001").unwrap();
    assert_eq!(x.id, X100);
    assert_eq!(x.sequence.as_deref(), Some("ATGGGGTAA"));
}

#[test]
fn multi_fasta_explicit_version_fallback_stays_within_y() {
    let (provider, _dir) = ranked_fasta();
    let tx = provider.get_transcript(Y).unwrap();
    assert_eq!(
        tx.id, Y10,
        "existing permissive fallback must stay within Y"
    );
    assert_eq!(tx.sequence.as_deref(), Some("ATGCCCTAA"));
    assert_eq!(
        provider.get_transcript(Y2).unwrap().sequence.as_deref(),
        Some("ATGAAATAA")
    );
}

#[test]
fn multi_fasta_normalizer_still_refuses_unavailable_explicit_y_version() {
    let (provider, _dir) = ranked_fasta();
    assert!(!provider.has_transcript_version_exact(Y));
    let normalizer = Normalizer::new(Arc::new(provider));
    let input = parse_hgvs("ENST00000000001.1_PAR_Y:n.4A>C").unwrap();
    let error = normalizer.normalize(&input).unwrap_err();
    assert!(
        matches!(error, FerroError::TranscriptVersionNotExact { ref requested } if requested == Y),
        "{error:?}"
    );
}

#[test]
fn json_bare_y_transcript_lookup_does_not_lose_tag() {
    for include_x in [false, true] {
        let mut provider = JsonProvider::new();
        provider.add_transcript(transcript(Y, "ATGCCCTAA"));
        if include_x {
            provider.add_transcript(transcript(X, "ATGAAATAA"));
        }
        let input = parse_hgvs("ENST00000000001_PAR_Y:n.4C>A").unwrap();
        let tx = provider
            .get_transcript_for_accession(input.accession().unwrap())
            .unwrap();
        assert_eq!(tx.id, Y);
        assert_eq!(tx.sequence.as_deref(), Some("ATGCCCTAA"));
        // JsonProvider, unlike MultiFastaProvider, refuses explicit-version misses.
        assert!(provider.get_transcript(Y2).is_err());
    }
    let mut x_only = JsonProvider::new();
    x_only.add_transcript(transcript(X, "ATGAAATAA"));
    assert!(x_only.get_transcript(Y_BASE).is_err());
    assert!(x_only.get_transcript(Y).is_err());
}

#[test]
fn json_bare_y_build_keyed_lookup_uses_build_specific_y() {
    let mut provider = JsonProvider::new();
    provider.add_transcript(transcript(Y, "ATGAAATAA"));
    provider.add_transcript_on_build("GRCh38", transcript(Y, "ATGCCCTAA"));
    provider.add_transcript_on_build("GRCh38", transcript(X, "ATGGGGTAA"));
    let input = parse_hgvs("NC_000024.10(ENST00000000001_PAR_Y):n.4C>A").unwrap();
    let tx = provider
        .get_transcript_for_accession(input.accession().unwrap())
        .unwrap();
    assert_eq!(tx.id, Y);
    assert_eq!(tx.sequence.as_deref(), Some("ATGCCCTAA"));
}

#[test]
fn json_bare_y_partial_build_registration_does_not_use_agnostic_y() {
    let mut provider = JsonProvider::new();
    provider.add_transcript(transcript(Y, "ATGAAATAA"));
    provider.add_transcript_on_build("GRCh37", transcript(Y, "ATGCCCTAA"));
    let input = parse_hgvs("NC_000024.10(ENST00000000001_PAR_Y):n.4A>C").unwrap();
    let result = provider.get_transcript_for_accession(input.accession().unwrap());
    match result {
        Err(FerroError::ReferenceNotFound { id }) => assert_eq!(
            id,
            "ENST00000000001_PAR_Y (no build-keyed record for GRCh38)"
        ),
        other => panic!("expected missing build-keyed Y, got {other:?}"),
    }
}

#[test]
fn json_bare_y_protein_sequence_lookup_preserves_identity_and_version_policy() {
    let mut provider = JsonProvider::new();
    provider.add_protein("ENSP00000000001.1", "MAAAA");
    provider.add_protein(PY, "MK");
    assert_eq!(
        provider
            .get_protein_sequence("ENSP00000000001_PAR_Y", 0, 2)
            .unwrap(),
        "MK"
    );
    assert!(provider
        .get_protein_sequence("ENSP00000000001.2_PAR_Y", 0, 2)
        .is_err());
    assert_eq!(
        provider
            .get_protein_sequence("ENSP00000000001", 0, 2)
            .unwrap(),
        "MA"
    );
}

#[test]
fn json_bare_y_protein_length_lookup_preserves_identity() {
    let mut provider = JsonProvider::new();
    provider.add_protein("ENSP00000000001.1", "MAAAA");
    provider.add_protein(PY, "MK");
    assert_eq!(
        provider
            .get_protein_length("ENSP00000000001_PAR_Y")
            .unwrap(),
        2
    );
    assert_eq!(provider.get_protein_length("ENSP00000000001").unwrap(), 5);
    assert_eq!(
        provider
            .get_protein_length("ENSP00000000001.2_PAR_Y")
            .unwrap(),
        0
    );
}

fn projector() -> VariantProjector<JsonProvider> {
    let mut provider = JsonProvider::new();
    provider.add_transcript(transcript(Y, "ATGAAATAA").with_protein_id(Some(PY.to_string())));
    VariantProjector::new(Projector::new(CdotMapper::new()), provider)
}

#[test]
fn direct_projection_reconstructs_typed_y_transcript_without_gene_selector() {
    let input = parse_hgvs("ENST00000000001.1_PAR_Y:n.4A>C").unwrap();
    let projection = projector().project_variant(&input, Y).unwrap();
    let coding = projection
        .coding
        .expect("coding transcript must yield c. axis");
    let accession = coding.accession().unwrap();
    assert_eq!(accession.prefix.as_ref(), "ENST");
    assert_eq!(accession.number, "00000000001_PAR_Y");
    assert_eq!(accession.version, Some(1));
    assert!(accession.ensembl_style);
    assert!(accession.is_transcript_reference());
    assert_eq!(coding.to_string(), "ENST00000000001.1_PAR_Y:c.4A>C");
    let reparsed = parse_hgvs(&coding.to_string()).unwrap();
    assert_eq!(coding.accession(), reparsed.accession());
}

#[test]
fn direct_projection_reconstructs_typed_y_protein() {
    let input = parse_hgvs("ENST00000000001.1_PAR_Y:n.4A>C").unwrap();
    let projection = projector().project_variant(&input, Y).unwrap();
    let protein = projection
        .protein
        .expect("Lys2Gln consequence must be available");
    let accession = protein.accession().unwrap();
    assert_eq!(accession.prefix.as_ref(), "ENSP");
    assert_eq!(accession.number, "00000000001_PAR_Y");
    assert_eq!(accession.version, Some(1));
    assert!(accession.ensembl_style);
    assert_eq!(protein.to_string(), "ENSP00000000001.1_PAR_Y:p.(Lys2Gln)");
    let reparsed = parse_hgvs(&protein.to_string()).unwrap();
    assert_eq!(protein.accession(), reparsed.accession());
}

#[test]
fn cli_project_rejects_x_selector_for_y_input_with_identity_mismatch() {
    let input = parse_hgvs("ENST00000000001.1_PAR_Y:n.4A>C").unwrap();
    let error = project_axis(&projector(), &input, Axis::Coding, Some(X)).unwrap_err();
    assert_eq!(
        error.to_string(),
        "--transcript ENST00000000001.1 does not match the input's transcript ENST00000000001.1_PAR_Y"
    );
}

mod phase3 {
    use super::*;

    const OPAQUE: &str = "ENST00000000001_PAR_Y.100";
    const OPAQUE_MISSING: &str = "ENST00000000001_PAR_Y.99";
    const OPAQUE_PROTEIN: &str = "ENSP00000000001_PAR_Y.100";
    const PADDED: &str = "ENST00000000001.02_PAR_Y";
    const PROTEIN2: &str = "ENSP00000000001.2_PAR_Y";
    const PADDED_PROTEIN: &str = "ENSP00000000001.02_PAR_Y";

    #[cfg(feature = "mmap")]
    #[test]
    fn mmap_missing_recognized_y_cannot_resolve_opaque_tag_before_version() {
        let (provider, _dir) = mmap_provider(OPAQUE);
        assert_eq!(provider.get_transcript(OPAQUE).unwrap().id, OPAQUE);
        // Mmap retains its permissive fallback within the legacy category.
        assert_eq!(provider.get_transcript(OPAQUE_MISSING).unwrap().id, OPAQUE);
        for id in [Y, Y_BASE] {
            let input = parse_hgvs(&format!("{id}:n.4A>C")).unwrap();
            let result = provider.get_transcript_for_accession(input.accession().unwrap());
            assert!(
                matches!(result, Err(FerroError::ReferenceNotFound { .. })),
                "recognized {id} must not resolve opaque metadata: {result:?}"
            );
        }
    }

    #[cfg(feature = "mmap")]
    #[test]
    fn mmap_mixed_records_keep_recognized_and_legacy_fallbacks_separate() {
        let dir = indexed_fasta(&[(Y2, "ATGAAATAA"), (OPAQUE, "ATGCCCTAA")]);
        let mut provider =
            ferro_hgvs::reference::fasta::MmapFastaProvider::new(dir.path().join("tx.fna"))
                .unwrap();
        provider.add_transcript(transcript(Y2, "ATGAAATAA"));
        provider.add_transcript(transcript(OPAQUE, "ATGCCCTAA"));
        let y = provider.get_transcript(Y).unwrap();
        assert_eq!(y.id, Y2);
        assert_eq!(y.sequence.as_deref(), Some("ATGAAATAA"));
        let opaque = provider.get_transcript(OPAQUE_MISSING).unwrap();
        assert_eq!(opaque.id, OPAQUE);
        assert_eq!(opaque.sequence.as_deref(), Some("ATGCCCTAA"));
    }

    #[test]
    fn multi_fasta_missing_recognized_y_cannot_resolve_opaque_tag_before_version() {
        let dir = indexed_fasta(&[(OPAQUE, "ATGCCCTAA")]);
        let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
        assert_eq!(provider.get_transcript(OPAQUE).unwrap().id, OPAQUE);
        assert_eq!(provider.get_transcript(OPAQUE_MISSING).unwrap().id, OPAQUE);
        for id in [Y, Y_BASE] {
            let input = parse_hgvs(&format!("{id}:n.4A>C")).unwrap();
            let result = provider.get_transcript_for_accession(input.accession().unwrap());
            assert!(
                matches!(result, Err(FerroError::ReferenceNotFound { .. })),
                "recognized {id} must not resolve opaque metadata: {result:?}"
            );
        }
    }

    #[test]
    fn prepared_index_retains_recognized_y_winner_beside_higher_opaque_version() {
        let dir = indexed_fasta(&[(Y2, "ATGAAATAA"), (OPAQUE, "ATGCCCTAA")]);
        let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
        for id in [Y_BASE, Y] {
            let tx = provider.get_transcript(id).unwrap();
            assert_eq!(tx.id, Y2, "recognized bucket lost its winner for {id}");
            assert_eq!(tx.sequence.as_deref(), Some("ATGAAATAA"));
        }
        for id in [OPAQUE, OPAQUE_MISSING] {
            let tx = provider.get_transcript(id).unwrap();
            assert_eq!(tx.id, OPAQUE);
            assert_eq!(tx.sequence.as_deref(), Some("ATGCCCTAA"));
        }
    }

    #[test]
    fn json_bare_recognized_y_cannot_resolve_opaque_tag_before_version() {
        let mut provider = JsonProvider::new();
        provider.add_transcript(transcript(OPAQUE, "ATGCCCTAA"));
        assert_eq!(provider.get_transcript(OPAQUE).unwrap().id, OPAQUE);
        assert!(provider.get_transcript(OPAQUE_MISSING).is_err());
        let input = parse_hgvs("ENST00000000001_PAR_Y:n.4A>C").unwrap();
        let result = provider.get_transcript_for_accession(input.accession().unwrap());
        assert!(
            matches!(result, Err(FerroError::ReferenceNotFound { .. })),
            "{result:?}"
        );
        provider.add_transcript(transcript(Y2, "ATGAAATAA"));
        let resolved = provider.get_transcript(Y_BASE).unwrap();
        assert_eq!(resolved.id, Y2);
        assert_eq!(resolved.sequence.as_deref(), Some("ATGAAATAA"));
    }

    #[test]
    fn json_opaque_build_registration_does_not_capture_recognized_y() {
        for build in ["GRCh38", "GRCh37"] {
            let mut provider = JsonProvider::new();
            provider.add_transcript(transcript(Y2, "ATGAAATAA"));
            provider.add_transcript_on_build(build, transcript(OPAQUE, "ATGCCCTAA"));
            let input = parse_hgvs("NC_000024.10(ENST00000000001_PAR_Y):n.4A>C").unwrap();
            let resolved = provider
                .get_transcript_for_accession(input.accession().unwrap())
                .unwrap();
            assert_eq!(resolved.id, Y2, "opaque {build} registration is unrelated");
            assert_eq!(resolved.sequence.as_deref(), Some("ATGAAATAA"));
        }
    }

    #[test]
    fn json_recognized_protein_sequence_cannot_resolve_opaque_tag_before_version() {
        let mut provider = JsonProvider::new();
        provider.add_protein(OPAQUE_PROTEIN, "MP");
        assert_eq!(
            provider.get_protein_sequence(OPAQUE_PROTEIN, 0, 2).unwrap(),
            "MP"
        );
        assert!(provider
            .get_protein_sequence("ENSP00000000001_PAR_Y.99", 0, 2)
            .is_err());
        let result = provider.get_protein_sequence("ENSP00000000001_PAR_Y", 0, 2);
        assert!(
            matches!(result, Err(FerroError::ProteinReferenceNotAvailable { .. })),
            "{result:?}"
        );
    }

    #[test]
    fn json_recognized_protein_length_cannot_resolve_opaque_tag_before_version() {
        let mut provider = JsonProvider::new();
        provider.add_protein(OPAQUE_PROTEIN, "MP");
        assert_eq!(provider.get_protein_length(OPAQUE_PROTEIN).unwrap(), 2);
        assert_eq!(
            provider
                .get_protein_length("ENSP00000000001_PAR_Y")
                .unwrap(),
            0
        );
    }

    #[test]
    fn cli_rejects_opaque_selector_for_recognized_y_with_identity_reason() {
        let input = parse_hgvs("ENST00000000001.1_PAR_Y:n.4A>C").unwrap();
        let error = project_axis(&projector(), &input, Axis::Coding, Some(OPAQUE)).unwrap_err();
        assert_eq!(
            error.to_string(),
            "--transcript ENST00000000001_PAR_Y.100 does not match the input's transcript ENST00000000001.1_PAR_Y"
        );
    }

    #[test]
    fn phase4_explicit_version_can_resolve_bare_recognized_record_only_where_previously_allowed() {
        let dir = indexed_fasta(&[(Y_BASE, "ATGAAATAA")]);
        let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
        assert_eq!(provider.get_transcript(Y).unwrap().id, Y_BASE);
        let mut json = JsonProvider::new();
        json.add_transcript(transcript(Y_BASE, "ATGAAATAA"));
        assert!(json.get_transcript(Y).is_err());
    }

    #[cfg(feature = "mmap")]
    #[test]
    fn phase4_mmap_explicit_version_still_resolves_bare_recognized_record() {
        let (provider, _dir) = mmap_provider(Y_BASE);
        assert_eq!(provider.get_transcript(Y).unwrap().id, Y_BASE);
    }

    #[test]
    fn phase4_padded_protein_guard_covers_initiator_indel_cis_and_rna_routes() {
        let mut provider = JsonProvider::new();
        provider.add_transcript(
            transcript(Y2, "ATGAAATAA").with_protein_id(Some(PADDED_PROTEIN.to_string())),
        );
        let projector = VariantProjector::new(Projector::new(CdotMapper::new()), provider);
        for description in [
            "ENST00000000001.2_PAR_Y:n.1A>G",
            "ENST00000000001.2_PAR_Y:n.4_6del",
            "ENST00000000001.2_PAR_Y:n.[4A>C;5A>G]",
            "ENST00000000001.2_PAR_Y:r.4a>c",
        ] {
            let input = parse_hgvs(description).unwrap();
            let result = projector.project_variant(&input, Y2).unwrap();
            assert!(result.coding.is_some(), "{description}");
            assert!(result.noncoding.is_some(), "{description}");
            assert!(
                result.protein.is_none(),
                "{description}: {:?}",
                result.protein
            );
            let reason = result.axis_decline_reasons.protein.expect(description);
            assert!(reason.contains(PADDED_PROTEIN), "{description}: {reason}");
            assert!(reason.contains(PROTEIN2), "{description}: {reason}");
        }
    }

    #[test]
    fn phase4_padded_protein_guard_covers_genome_pivot_without_dropping_transcript_axes() {
        let mut provider = JsonProvider::new();
        let mut tx = transcript(Y2, "ATGAAATAA").with_protein_id(Some(PADDED_PROTEIN.to_string()));
        tx.exons = vec![Exon::with_genomic(1, 1, 9, 1000, 1008)];
        tx.chromosome = Some("NC_000024.10".to_string());
        tx.genomic_start = Some(1000);
        tx.genomic_end = Some(1008);
        provider.add_transcript(tx);
        provider.add_genomic_sequence("NC_000024.10", format!("{}ATGAAATAA", "N".repeat(999)));
        let mapper = CdotMapper::from_transcripts(provider.all_transcripts());
        let projector = VariantProjector::new(Projector::new(mapper), provider);
        let input = parse_hgvs("NC_000024.10:g.1003A>C").unwrap();
        let result = projector.project_variant(&input, Y2).unwrap();
        assert!(result.coding.is_some());
        assert!(result.noncoding.is_some());
        assert!(result.protein.is_none());
        let reason = result.axis_decline_reasons.protein.unwrap();
        assert!(reason.contains(PADDED_PROTEIN), "{reason}");
        assert!(reason.contains(PROTEIN2), "{reason}");
    }

    /// Both raw keys exist and carry different bases and genomic placements.
    /// Canonicalization cannot silently substitute one for the other.
    fn padded_metadata_projector() -> VariantProjector<JsonProvider> {
        let mut provider = JsonProvider::new();
        for (id, sequence, start) in [(Y2, "ATGAAATAA", 1000), (PADDED, "ATGCCCTAA", 2000)] {
            let mut tx = transcript(id, sequence).with_protein_id(Some(PROTEIN2.to_string()));
            tx.exons = vec![Exon::with_genomic(1, 1, 9, start, start + 8)];
            tx.chromosome = Some("NC_000024.10".to_string());
            tx.genomic_start = Some(start);
            tx.genomic_end = Some(start + 8);
            provider.add_transcript(tx);
        }
        assert_eq!(
            provider.get_transcript(Y2).unwrap().sequence.as_deref(),
            Some("ATGAAATAA")
        );
        assert_eq!(
            provider.get_transcript(PADDED).unwrap().sequence.as_deref(),
            Some("ATGCCCTAA")
        );
        let mut genome = "N".repeat(999);
        genome.push_str("ATGAAATAA");
        genome.push_str(&"N".repeat(991));
        genome.push_str("ATGCCCTAA");
        genome.push_str(&"N".repeat(100));
        provider.add_genomic_sequence("NC_000024.10", genome);
        let mapper = CdotMapper::from_transcripts(provider.all_transcripts());
        VariantProjector::new(Projector::new(mapper), provider)
    }

    #[test]
    fn padded_description_still_canonicalizes_and_projects_to_canonical_loaded_target() {
        let input = parse_hgvs("ENST00000000001.02_PAR_Y:n.4A>C").unwrap();
        assert_eq!(input.to_string(), "ENST00000000001.2_PAR_Y:n.4A>C");
        assert_eq!(input.accession().unwrap().version, Some(2));
        let result = padded_metadata_projector()
            .project_variant(&input, Y2)
            .unwrap();
        assert_eq!(result.transcript_id, Y2);
        let coding = result.coding.unwrap();
        assert_eq!(coding.to_string(), "ENST00000000001.2_PAR_Y:c.4A>C");
        assert_eq!(coding.accession().unwrap().prefix.as_ref(), "ENST");
        assert_eq!(coding.accession().unwrap().version, Some(2));
        assert_eq!(
            result.protein.unwrap().to_string(),
            "ENSP00000000001.2_PAR_Y:p.(Lys2Gln)"
        );
        assert!(result.normalization_warnings.is_empty());
    }

    fn assert_padded_target_identity_decline(error: FerroError) {
        match error {
            FerroError::UnsupportedProjection { reason } => {
                assert!(
                    reason.contains(PADDED),
                    "raw loaded key must be identified: {reason}"
                );
                assert!(
                    reason.contains(Y2),
                    "distinct canonical key must be identified: {reason}"
                );
            }
            other => panic!("expected identity-specific projection refusal, got {other:?}"),
        }
    }

    #[test]
    fn padded_raw_loaded_target_declines_in_public_normalizing_projection() {
        // This reference-free edit is inside the padded record's own placement.
        let input = parse_hgvs("NC_000024.10:g.2005del").unwrap();
        let error = padded_metadata_projector()
            .project_variant(&input, PADDED)
            .unwrap_err();
        assert_padded_target_identity_decline(error);
    }

    #[test]
    fn padded_raw_loaded_target_declines_in_public_normalized_projection() {
        let input = parse_hgvs("NC_000024.10:g.2005del").unwrap();
        let error = padded_metadata_projector()
            .project_normalized(&input, PADDED)
            .unwrap_err();
        assert_padded_target_identity_decline(error);
    }

    #[test]
    fn padded_protein_metadata_declines_only_protein_with_identity_reason() {
        let mut provider = JsonProvider::new();
        provider.add_transcript(
            transcript(Y2, "ATGAAATAA").with_protein_id(Some(PADDED_PROTEIN.to_string())),
        );
        // Both protein keys are real and have different sequences: renaming is unsafe.
        provider.add_protein(PROTEIN2, "MP");
        provider.add_protein(PADDED_PROTEIN, "MK");
        let projector = VariantProjector::new(Projector::new(CdotMapper::new()), provider);
        let input = parse_hgvs("ENST00000000001.2_PAR_Y:n.4A>C").unwrap();
        let result = projector.project_variant(&input, Y2).unwrap();
        assert_eq!(
            result.coding.unwrap().to_string(),
            "ENST00000000001.2_PAR_Y:c.4A>C"
        );
        assert_eq!(
            result.noncoding.unwrap().to_string(),
            "ENST00000000001.2_PAR_Y:n.4A>C"
        );
        assert!(
            result.protein.is_none(),
            "unsafe p. result escaped: {:?}",
            result.protein
        );
        let reason = result
            .axis_decline_reasons
            .protein
            .expect("protein identity decline needs a reason");
        assert!(reason.contains(PADDED_PROTEIN), "{reason}");
        assert!(reason.contains(PROTEIN2), "{reason}");
    }
}

mod phase5 {
    use super::*;
    use ferro_hgvs::hgvs::variant::HgvsVariant;
    use ferro_hgvs::VariantProjection;

    const PADDED_TX: &str = "ENST00000000001.02_PAR_Y";
    const PROTEIN: &str = "ENSP00000000001.2_PAR_Y";
    const PADDED_PROTEIN: &str = "ENSP00000000001.02_PAR_Y";
    const GENOME: &str = "NC_000024.10";

    fn coding_tx(id: &str, sequence: &str, cds_end: u64, protein: Option<&str>) -> Transcript {
        let end = sequence.len() as u64;
        let mut tx = Transcript::new(
            id.to_string(),
            Some("PAR".to_string()),
            Strand::Plus,
            Some(sequence.to_string()),
            Some(1),
            Some(cds_end),
            vec![Exon::with_genomic(1, 1, end, 1000, 999 + end)],
            Some(GENOME.to_string()),
            Some(1000),
            Some(999 + end),
            GenomeBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        );
        tx.protein_id = protein.map(str::to_string);
        tx
    }

    #[test]
    fn review_fanout_reports_all_par_y_identity_refusals_but_keeps_empty_loci() {
        // A transcript input keeps enumeration in the Ensembl source bucket.
        let input = parse_hgvs(&format!("{GENOME}({Y2}):n.4A>G")).unwrap();
        let canonical = placed_projector(coding_tx(Y2, "ATGAAATAA", 9, None), true, true);
        canonical.project_normalized(&input, Y2).unwrap();
        assert_eq!(canonical.project_normalized_all(&input).unwrap().len(), 1);
        let padded = placed_projector(coding_tx(PADDED_TX, "ATGAAATAA", 9, None), true, true);
        let result = padded.project_normalized_all(&input);
        assert!(
            matches!(&result, Err(FerroError::UnsupportedProjection { reason }) if reason.contains(PADDED_TX)),
            "{result:?}"
        );
        // A bare NC_ input enumerates RefSeq candidates, so the empty-locus
        // control uses a RefSeq transcript that does overlap an in-exon edit.
        let refseq = placed_projector(coding_tx("NM_900001.1", "ATGAAATAA", 9, None), true, true);
        let overlapping = parse_hgvs(&format!("{GENOME}:g.1003A>G")).unwrap();
        let found: Vec<String> = refseq
            .project_normalized_all(&overlapping)
            .unwrap()
            .into_iter()
            .map(|projection| projection.transcript_id)
            .collect();
        assert_eq!(found, ["NM_900001.1"]);
        let outside = parse_hgvs(&format!("{GENOME}:g.1C>G")).unwrap();
        assert!(refseq.project_normalized_all(&outside).unwrap().is_empty());
    }

    #[test]
    fn review_fanout_retains_a_valid_sibling_beside_a_refused_par_y_key() {
        const VALID: &str = "ENST00000000002.1_PAR_Y";
        let transcripts = [
            coding_tx(PADDED_TX, "ATGAAATAA", 9, None),
            coding_tx(VALID, "ATGAAATAA", 9, None),
        ];
        let mapper = CdotMapper::from_transcripts(transcripts.iter());
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence(GENOME, format!("C{}ATGAAATAA", "N".repeat(998)));
        for transcript in transcripts {
            provider.add_transcript(transcript);
        }
        let projector = VariantProjector::new(Projector::new(mapper), provider);
        let input = parse_hgvs(&format!("{GENOME}({VALID}):n.4A>G")).unwrap();
        let projections = projector.project_normalized_all(&input).unwrap();
        assert_eq!(projections.len(), 1);
        assert_eq!(
            projections[0]
                .coding
                .as_ref()
                .unwrap()
                .accession()
                .unwrap()
                .transcript_accession(),
            VALID
        );
    }

    #[test]
    fn review_fanout_suppresses_mixed_identity_and_unrelated_failures() {
        const OTHER: &str = "ENST00000000002.1_PAR_Y";
        let transcripts = [
            coding_tx(PADDED_TX, "ATGAAATAA", 9, None),
            coding_tx(OTHER, "ATGAAATAA", 9, None),
        ];
        let mapper = CdotMapper::from_transcripts(transcripts.iter());
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence(GENOME, format!("C{}ATGAAATAA", "N".repeat(998)));
        for transcript in transcripts {
            provider.add_transcript(transcript);
        }
        let projector = VariantProjector::new(Projector::new(mapper), provider);
        let input = parse_hgvs(&format!("{GENOME}({Y2}):n.4A>G")).unwrap();
        let identity = projector.project_normalized(&input, PADDED_TX).unwrap_err();
        assert!(
            matches!(identity, FerroError::UnsupportedProjection { ref reason }
            if reason.starts_with("cannot project raw PAR-Y reference "))
        );
        let unrelated = projector.project_normalized(&input, OTHER).unwrap_err();
        assert!(
            matches!(unrelated, FerroError::UnsupportedProjection { ref reason }
            if reason.contains("transcript_id") && !reason.contains("cannot project raw PAR-Y reference")),
            "{unrelated:?}"
        );
        assert!(projector.project_normalized_all(&input).unwrap().is_empty());
    }

    fn placed_projector(
        tx: Transcript,
        with_provider_tx: bool,
        with_cdot: bool,
    ) -> VariantProjector<JsonProvider> {
        let mut provider = JsonProvider::new();
        // A nonrepeating first base also makes the parent-resolved pter control stable.
        provider.add_genomic_sequence(
            GENOME,
            format!("C{}{}", "N".repeat(998), tx.sequence.as_deref().unwrap()),
        );
        let cdot = if with_cdot {
            CdotMapper::from_transcripts(std::iter::once(&tx))
        } else {
            CdotMapper::new()
        };
        if with_provider_tx {
            provider.add_transcript(tx);
        }
        VariantProjector::new(Projector::new(cdot), provider)
    }

    fn project<P: ReferenceProvider + Clone>(
        projector: &VariantProjector<P>,
        input: &HgvsVariant,
        target: &str,
        normalize: bool,
    ) -> Result<VariantProjection, FerroError> {
        if normalize {
            projector.project_variant(input, target)
        } else {
            projector.project_normalized(input, target)
        }
    }

    fn assert_two_members(variant: &HgvsVariant) {
        match variant {
            HgvsVariant::Allele(allele) => assert_eq!(allele.variants.len(), 2, "{variant}"),
            _ => panic!("witness must remain a two-member allele, got {variant}"),
        }
    }

    fn assert_transcript_alleles(result: &VariantProjection, accession: &str, edits: &str) {
        let coding = result.coding.as_ref().expect("coding allele");
        let noncoding = result.noncoding.as_ref().expect("noncoding allele");
        assert_two_members(coding);
        assert_two_members(noncoding);
        assert_eq!(coding.to_string(), format!("{accession}:c.{edits}"));
        assert_eq!(noncoding.to_string(), format!("{accession}:n.{edits}"));
        for variant in [coding, noncoding] {
            let HgvsVariant::Allele(allele) = variant else {
                unreachable!()
            };
            assert_eq!(allele.phase, ferro_hgvs::hgvs::variant::AllelePhase::Cis);
        }
    }

    fn assert_protein_identity_decline(result: &VariantProjection) {
        assert!(
            result.protein.is_none(),
            "unsafe protein escaped: {:?}",
            result.protein
        );
        let reason = result
            .axis_decline_reasons
            .protein
            .as_deref()
            .expect("protein identity reason");
        assert!(reason.contains(PADDED_PROTEIN), "{reason}");
        assert!(reason.contains(PROTEIN), "{reason}");
    }

    fn assert_transcript_identity_decline(error: FerroError) {
        match error {
            FerroError::UnsupportedProjection { reason } => {
                assert!(reason.contains(PADDED_TX), "{reason}");
                assert!(reason.contains(Y2), "{reason}");
            }
            other => panic!("expected resolved transcript identity refusal, got {other:?}"),
        }
    }

    #[rstest::rstest]
    #[case::residue("ATGCGATGGTAA", "[6A>G;9G>T]", false)]
    #[case::net_frameshift("ATGAAACCCGGGTAA", "[6del;10G>A]", true)]
    #[case::compensated_frameshift("ATGGATTATTGCTAA", "[4del;11_12del]", false)]
    #[case::terminator_moved("ATGGTAAAAGGGCCCTAA", "[4_5delinsTA;9A>G]", false)]
    fn cis_cannot_resurrect_declined_protein(
        #[case] sequence: &str,
        #[case] edits: &str,
        #[case] expected_frameshift: bool,
        #[values(false, true)] normalize: bool,
    ) {
        let input = parse_hgvs(&format!("{Y2}:c.{edits}")).unwrap();
        assert_two_members(&input);
        let projector = placed_projector(
            coding_tx(Y2, sequence, sequence.len() as u64, Some(PADDED_PROTEIN)),
            true,
            true,
        );
        let result = project(&projector, &input, Y2, normalize).unwrap();
        let expected_edits = if normalize && edits == "[4_5delinsTA;9A>G]" {
            "[4del;12dup]"
        } else {
            edits
        };
        assert_transcript_alleles(&result, Y2, expected_edits);
        assert_protein_identity_decline(&result);
        // Alleles retain their combined cis frame policy, not member-wise OR.
        assert_eq!(result.is_frameshift, expected_frameshift);
    }

    #[rstest::rstest]
    fn absent_protein_metadata_still_allows_cis_transcript_fallback(
        #[values(false, true)] normalize: bool,
    ) {
        let projector = placed_projector(coding_tx(Y2, "ATGCGATGGTAA", 12, None), true, true);
        let input = parse_hgvs(&format!("{Y2}:c.[6A>G;9G>T]")).unwrap();
        let result = project(&projector, &input, Y2, normalize).unwrap();
        assert_transcript_alleles(&result, Y2, "[6A>G;9G>T]");
        assert_eq!(
            result.protein.unwrap().to_string(),
            format!("{Y2}:p.(Trp3Cys)")
        );
        assert!(result.axis_decline_reasons.protein.is_none());
    }

    fn split_codon_projector(protein: &str) -> VariantProjector<JsonProvider> {
        let sequence = "ATGGATTATTGCTAA";
        let mut tx = coding_tx(Y2, sequence, 15, Some(protein));
        tx.exons = vec![
            Exon::with_genomic(1, 1, 4, 1000, 1003),
            Exon::with_genomic(2, 5, 15, 1100, 1110),
        ];
        tx.genomic_end = Some(1110);
        let cdot = CdotMapper::from_transcripts(std::iter::once(&tx));
        let mut provider = JsonProvider::new();
        provider.add_transcript(tx);
        provider.add_genomic_sequence(
            GENOME,
            format!(
                "{}ATGG{}{}",
                "N".repeat(999),
                "N".repeat(96),
                &sequence[4..]
            ),
        );
        VariantProjector::new(Projector::new(cdot), provider)
    }

    #[rstest::rstest]
    fn split_codon_cis_cannot_resurrect_declined_protein(#[values(false, true)] normalize: bool) {
        // The unchanged middle codon base is across an exon junction. Unlike
        // adjacent n. substitutions, this witness survives coding coalescence.
        let input = parse_hgvs(&format!("{GENOME}:g.[1003G>C;1101T>A]")).unwrap();
        assert_two_members(&input);
        let control = project(&split_codon_projector(PROTEIN), &input, Y2, normalize).unwrap();
        assert_transcript_alleles(&control, &format!("{GENOME}({Y2})"), "[4G>C;6T>A]");
        assert_eq!(
            control.protein.unwrap().to_string(),
            format!("{PROTEIN}:p.(Asp2Gln)")
        );
        let result = project(
            &split_codon_projector(PADDED_PROTEIN),
            &input,
            Y2,
            normalize,
        )
        .unwrap();
        assert_transcript_alleles(&result, &format!("{GENOME}({Y2})"), "[4G>C;6T>A]");
        assert_protein_identity_decline(&result);
    }

    #[rstest::rstest]
    fn terminator_reconstruction_control(#[values(false, true)] normalize: bool) {
        let projector = placed_projector(
            coding_tx(Y2, "ATGGTAAAAGGGCCCTAA", 18, Some(PROTEIN)),
            true,
            true,
        );
        let input = parse_hgvs(&format!("{Y2}:c.[4_5delinsTA;9A>G]")).unwrap();
        let result = project(&projector, &input, Y2, normalize).unwrap();
        assert_transcript_alleles(
            &result,
            Y2,
            if normalize {
                "[4del;12dup]"
            } else {
                "[4_5delinsTA;9A>G]"
            },
        );
        assert_eq!(
            result.protein.unwrap().to_string(),
            format!("{PROTEIN}:p.(Val2Ter)")
        );
    }

    #[rstest::rstest]
    fn initiation_deletion_without_protein_uses_nucleotide_frame(
        #[values("c", "n", "g")] axis: &str,
        #[values(1, 2)] position: u64,
        #[values(false, true)] normalize: bool,
    ) {
        let projector = placed_projector(
            coding_tx(Y2, "ATGAAATAA", 9, Some(PADDED_PROTEIN)),
            true,
            true,
        );
        let description = if axis == "g" {
            format!("{GENOME}:g.{}del", 999 + position)
        } else {
            format!("{Y2}:{axis}.{position}del")
        };
        let input = parse_hgvs(&description).unwrap();
        assert!(!matches!(input, HgvsVariant::Allele(_)));
        let result = project(&projector, &input, Y2, normalize).unwrap();
        let accession = if axis == "g" {
            format!("{GENOME}({Y2})")
        } else {
            Y2.to_string()
        };
        assert_eq!(
            result.coding.as_ref().unwrap().to_string(),
            format!("{accession}:c.{position}del")
        );
        assert_eq!(
            result.noncoding.as_ref().unwrap().to_string(),
            format!("{accession}:n.{position}del")
        );
        assert!(result.affects_init);
        assert_protein_identity_decline(&result);
        assert!(
            result.is_frameshift,
            "one-base deletion with no protein: {result:?}"
        );
    }

    #[rstest::rstest]
    fn canonical_initiation_protein_retains_consequence_based_flag(#[values(1, 2)] position: u64) {
        let projector = placed_projector(coding_tx(Y2, "ATGAAATAA", 9, Some(PROTEIN)), true, true);
        let input = parse_hgvs(&format!("{Y2}:c.{position}del")).unwrap();
        let result = projector.project_normalized(&input, Y2).unwrap();
        assert!(result.affects_init);
        assert!(result.protein.is_some());
        assert!(!result.is_frameshift);
    }

    #[rstest::rstest]
    #[case::coding("ENST00000000001_PAR_Y:c.*4A>C")]
    #[case::noncoding("ENST00000000001_PAR_Y:n.13A>C")]
    #[case::cis_utr("ENST00000000001_PAR_Y:c.[*4A>C;*6T>G]")]
    fn optional_axes_cannot_swallow_resolved_transcript_identity(
        #[case] description: &str,
        #[values(false, true)] normalize: bool,
    ) {
        let projector =
            placed_projector(coding_tx(PADDED_TX, "ATGAAATAAACGACT", 9, None), true, true);
        let input = parse_hgvs(description).unwrap();
        let error = project(&projector, &input, Y_BASE, normalize).unwrap_err();
        assert_transcript_identity_decline(error);
    }

    #[rstest::rstest]
    fn cdot_only_raw_padded_metadata_cannot_escape_via_utr_passthrough(
        #[values(false, true)] normalize: bool,
    ) {
        // No sequence-provider record exists: validating provider keys alone
        // cannot protect the metadata identity selected by cdot.
        let projector = placed_projector(
            coding_tx(PADDED_TX, "ATGAAATAAACGACT", 9, None),
            false,
            true,
        );
        let input = parse_hgvs(&format!("{Y_BASE}:c.*4A>C")).unwrap();
        assert_transcript_identity_decline(
            project(&projector, &input, Y_BASE, normalize).unwrap_err(),
        );
    }

    #[rstest::rstest]
    #[case::ordinary("NM_OPTIONAL.1", "NM_OPTIONAL.1")]
    #[case::tagged(Y2, Y_BASE)]
    fn cdot_only_canonical_utr_does_not_require_optional_sequence(
        #[case] stored: &str,
        #[case] requested: &str,
        #[values(false, true)] normalize: bool,
    ) {
        let projector =
            placed_projector(coding_tx(stored, "ATGAAATAAACGACT", 9, None), false, true);
        let input = parse_hgvs(&format!("{requested}:c.*4A>C")).unwrap();
        let result = project(&projector, &input, requested, normalize).unwrap();
        assert_eq!(
            result.coding.unwrap().to_string(),
            format!("{requested}:c.*4A>C")
        );
        assert!(result.noncoding.is_none());
        assert!(result.rna.is_none());
        assert!(result.protein.is_none());
    }

    #[rstest::rstest]
    fn bare_genome_target_without_exact_span_remains_reference_not_found(
        #[values(false, true)] normalize: bool,
    ) {
        // Metadata fallback alone cannot satisfy the genome path's exact-key
        // span lookup. This setup never reaches an optional transcript fetch.
        let projector =
            placed_projector(coding_tx(PADDED_TX, "ATGAAATAAACGACT", 9, None), true, true);
        let input = parse_hgvs(&format!("{GENOME}:g.1012A>C")).unwrap();
        let error = project(&projector, &input, Y_BASE, normalize).unwrap_err();
        assert!(
            matches!(error, FerroError::ReferenceNotFound { ref id } if id == Y_BASE),
            "{error:?}"
        );
    }

    #[cfg(feature = "mmap")]
    fn genome_utr_mmap_projector(
        stored: &str,
    ) -> (
        VariantProjector<Arc<ferro_hgvs::reference::fasta::MmapFastaProvider>>,
        tempfile::TempDir,
    ) {
        let sequence = "ATGAAATAAACGACT";
        let canonical = coding_tx(Y2, sequence, 9, None);
        let cdot = CdotMapper::from_transcripts(std::iter::once(&canonical));
        assert!(cdot.transcript_genome_span(Y2).is_some());
        let genome = format!("C{}{}", "N".repeat(998), sequence);
        let dir = indexed_fasta(&[(GENOME, &genome), (stored, sequence)]);
        let mut provider =
            ferro_hgvs::reference::fasta::MmapFastaProvider::new(dir.path().join("tx.fna"))
                .unwrap();
        provider.add_transcript(coding_tx(stored, sequence, 9, None));
        // Exact cdot identity and span are independent of the provider's
        // permitted same-category fallback. Pin the raw returned record.
        assert_eq!(provider.get_transcript(Y2).unwrap().id, stored);
        (
            VariantProjector::new(Projector::new(cdot), Arc::new(provider)),
            dir,
        )
    }

    #[cfg(feature = "mmap")]
    #[rstest::rstest]
    fn genome_utr_optional_axes_cannot_swallow_padded_provider_record(
        #[values(false, true)] normalize: bool,
    ) {
        let input = parse_hgvs(&format!("{GENOME}:g.1012A>C")).unwrap();
        let (canonical, _canonical_files) = genome_utr_mmap_projector(Y2);
        let control = project(&canonical, &input, Y2, normalize).unwrap();
        assert_eq!(
            control.coding.unwrap().to_string(),
            format!("{GENOME}({Y2}):c.*4A>C")
        );
        assert_eq!(
            control.noncoding.unwrap().to_string(),
            format!("{GENOME}({Y2}):n.13A>C")
        );
        assert!(control.protein.is_none());
        let (padded, _padded_files) = genome_utr_mmap_projector(PADDED_TX);
        assert_transcript_identity_decline(project(&padded, &input, Y2, normalize).unwrap_err());
    }

    #[rstest::rstest]
    fn pter_provider_fallback_cannot_swallow_resolved_transcript_identity(
        #[values(false, true)] normalize: bool,
    ) {
        let projector =
            placed_projector(coding_tx(PADDED_TX, "ATGAAATAAACG", 9, None), true, false);
        let input = parse_hgvs(&format!("{GENOME}({Y_BASE}):c.pterdel")).unwrap();
        assert_transcript_identity_decline(
            project(&projector, &input, Y_BASE, normalize).unwrap_err(),
        );
    }

    #[rstest::rstest]
    fn ordinary_pter_keeps_missing_transcript_metadata_optional(
        #[values(false, true)] normalize: bool,
    ) {
        let projector = placed_projector(
            coding_tx("NM_OPTIONAL.1", "ATGAAATAAACG", 9, None),
            false,
            false,
        );
        let input = parse_hgvs(&format!("{GENOME}(NM_OPTIONAL.1):c.pterdel")).unwrap();
        let result = project(&projector, &input, "NM_OPTIONAL.1", normalize).unwrap();
        assert!(result.coding.is_some());
        assert_eq!(
            result.genomic.unwrap().to_string(),
            format!("{GENOME}:g.1del")
        );
    }

    mod phase7 {
        use super::*;

        fn dual_build_json(canonical: &str, padded: &str) -> String {
            let mut records = serde_json::Map::new();
            for (id, marker) in [(canonical, "canonical-marker"), (padded, "padded-marker")] {
                records.insert(id.to_string(), serde_json::json!({
                    "gene_name": marker, "start_codon": 0, "stop_codon": 9,
                    "genome_builds": {
                        "GRCh38": {"contig": GENOME, "strand": "+", "exons": [[999, 1014, 1, 1, 15, "M15"]]},
                        "GRCh37": {"contig": "NC_000024.9", "strand": "+", "exons": [[999, 1014, 1, 1, 15, "M15"]]}
                    }
                }));
            }
            serde_json::json!({"transcripts": records}).to_string()
        }

        #[rstest::rstest]
        fn parented_grch37_cdot_only_equal_padding_projects_but_higher_padding_refuses(
            #[values("cold", "bin", "rkyv")] backend: &str,
            #[values(false, true)] higher: bool,
        ) {
            for stable in 1..=64 {
                let canonical = format!("ENST{stable:011}.2_PAR_Y");
                let padded = format!("ENST{stable:011}.0{}_PAR_Y", if higher { 3 } else { 2 });
                let bare = format!("ENST{stable:011}_PAR_Y");
                let json = dual_build_json(&canonical, &padded);
                let mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
                let dir = tempfile::tempdir().unwrap();
                let mapper = match backend {
                    "cold" => mapper,
                    "bin" => {
                        let path = dir.path().join("cdot.bin");
                        mapper.to_bincode_file(&path).unwrap();
                        CdotMapper::from_bincode_file(path).unwrap()
                    }
                    "rkyv" => {
                        let path = dir.path().join("cdot.rkyv");
                        mapper.to_rkyv_file(&path).unwrap();
                        CdotMapper::from_rkyv_file(path).unwrap()
                    }
                    _ => unreachable!(),
                };
                let mut provider = JsonProvider::new();
                provider.add_genomic_sequence(
                    "NC_000024.9",
                    format!("C{}ATGAAATAAACGACT", "N".repeat(998)),
                );
                assert!(provider.get_transcript(&bare).is_err());
                let projector = VariantProjector::new(Projector::new(mapper), provider);
                let input = parse_hgvs(&format!("NC_000024.9({bare}):c.*4A>C")).unwrap();
                let result = projector.project_normalized(&input, &bare);
                if higher {
                    let FerroError::UnsupportedProjection { reason } = result.unwrap_err() else {
                        panic!("higher padded version must cause identity refusal")
                    };
                    assert!(reason.contains(&padded), "{reason}");
                    assert!(
                        reason.contains(&format!("ENST{stable:011}.3_PAR_Y")),
                        "{reason}"
                    );
                } else {
                    let result = result.unwrap();
                    assert_eq!(
                        result.coding.unwrap().to_string(),
                        format!("NC_000024.9({bare}):c.*4A>C")
                    );
                    assert!(result.noncoding.is_none());
                    assert!(result.protein.is_none());
                }
            }
        }

        fn opposing_build_json(padded_on_alt: bool) -> String {
            let mut value: serde_json::Value =
                serde_json::from_str(&dual_build_json(Y2, PADDED_TX)).unwrap();
            for (id, padded) in [(Y2, false), (PADDED_TX, true)] {
                let alternate = padded == padded_on_alt;
                let build = if alternate { "GRCh37" } else { "GRCh38" };
                let unused_build = if alternate { "GRCh38" } else { "GRCh37" };
                let record = &mut value["transcripts"][id];
                record["gene_name"] = serde_json::json!(match (alternate, padded) {
                    (true, true) => "alt-padded-marker",
                    (true, false) => "alt-canonical-marker",
                    (false, true) => "primary-padded-marker",
                    (false, false) => "primary-canonical-marker",
                });
                let builds = record["genome_builds"].as_object_mut().unwrap();
                assert!(builds.remove(unused_build).is_some());
                assert!(builds.contains_key(build));
            }
            value.to_string()
        }

        fn assert_opposing_build_records(mapper: &CdotMapper, padded_on_alt: bool) {
            let (primary, alternate, primary_marker, alternate_marker) = if padded_on_alt {
                (
                    Y2,
                    PADDED_TX,
                    "primary-canonical-marker",
                    "alt-padded-marker",
                )
            } else {
                (
                    PADDED_TX,
                    Y2,
                    "primary-padded-marker",
                    "alt-canonical-marker",
                )
            };
            assert!(mapper.get_transcript_exact(primary).is_some());
            assert!(mapper.get_transcript_exact(alternate).is_none());
            for (build, selected, missing, marker, contig) in [
                ("GRCh38", primary, alternate, primary_marker, GENOME),
                (
                    "GRCh37",
                    alternate,
                    primary,
                    alternate_marker,
                    "NC_000024.9",
                ),
            ] {
                let exact = mapper
                    .get_transcript_on_build_exact(selected, build)
                    .unwrap();
                assert_eq!(exact.gene_name.as_deref(), Some(marker));
                assert_eq!(exact.contig, contig);
                assert!(mapper
                    .get_transcript_on_build_exact(missing, build)
                    .is_none());
                let fallback = mapper.get_transcript_on_build(Y_BASE, build).unwrap();
                assert_eq!(fallback.gene_name.as_deref(), Some(marker));
                assert_eq!(fallback.contig, contig);
            }
        }

        #[rstest::rstest]
        #[case::padded_grch37_canonical_grch38(true)]
        #[case::canonical_grch37_padded_grch38(false)]
        fn opposing_build_parented_grch37_preflight_uses_selected_identity(
            #[case] padded_on_alt: bool,
            #[values("cold", "bin", "rkyv")] backend: &str,
        ) {
            let json = opposing_build_json(padded_on_alt);
            let mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
            assert_opposing_build_records(&mapper, padded_on_alt);
            let dir = tempfile::tempdir().unwrap();
            let mapper = match backend {
                "cold" => mapper,
                "bin" => {
                    let path = dir.path().join("opposing.bin");
                    mapper.to_bincode_file(&path).unwrap();
                    CdotMapper::from_bincode_file(path).unwrap()
                }
                "rkyv" => {
                    let path = dir.path().join("opposing.rkyv");
                    mapper.to_rkyv_file(&path).unwrap();
                    CdotMapper::from_rkyv_file(path).unwrap()
                }
                _ => unreachable!(),
            };
            assert_opposing_build_records(&mapper, padded_on_alt);
            let mut provider = JsonProvider::new();
            provider.add_genomic_sequence(
                "NC_000024.9",
                format!("C{}ATGAAATAAACGACT", "N".repeat(998)),
            );
            assert!(provider.get_transcript(Y_BASE).is_err());
            assert!(provider.get_transcript(Y2).is_err());
            assert!(provider.get_transcript(PADDED_TX).is_err());
            let projector = VariantProjector::new(Projector::new(mapper), provider);
            let input = parse_hgvs(&format!("NC_000024.9({Y_BASE}):c.*4A>C")).unwrap();
            let result = projector.project_normalized(&input, Y_BASE);
            if padded_on_alt {
                assert_transcript_identity_decline(result.unwrap_err());
            } else {
                let result = result.unwrap();
                assert_eq!(
                    result.coding.unwrap().to_string(),
                    format!("NC_000024.9({Y_BASE}):c.*4A>C")
                );
                assert!(result.noncoding.is_none());
                assert!(result.protein.is_none());
            }
        }

        fn synthesis_projector(
            stored: &str,
        ) -> (VariantProjector<Arc<MultiFastaProvider>>, tempfile::TempDir) {
            let sequence = "ATGAAATAAACGACT";
            let genome = format!("C{}{}", "N".repeat(998), sequence);
            let dir = indexed_fasta(&[(GENOME, &genome)]);
            let mapper = CdotMapper::from_transcripts(std::iter::once(&coding_tx(
                stored, sequence, 9, None,
            )));
            let path = dir.path().join("provider.bin");
            mapper.to_bincode_file(&path).unwrap();
            let provider = MultiFastaProvider::with_cdot(dir.path().join("tx.fna"), path).unwrap();
            assert_eq!(provider.get_sequence(GENOME, 999, 1014).unwrap(), sequence);
            assert!(provider
                .cdot_mapper()
                .unwrap()
                .get_transcript(stored)
                .is_some());
            // The projector deliberately cannot inspect the provider's cdot by
            // looking in its own independently empty mapper.
            (
                VariantProjector::new(Projector::new(CdotMapper::new()), Arc::new(provider)),
                dir,
            )
        }

        #[rstest::rstest]
        fn provider_only_genome_synthesis_cannot_erase_padded_metadata_identity(
            #[values(false, true)] normalize: bool,
        ) {
            let (projector, _files) = synthesis_projector(PADDED_TX);
            let input = parse_hgvs(&format!("{Y_BASE}:c.*4A>C")).unwrap();
            assert_transcript_identity_decline(
                project(&projector, &input, Y_BASE, normalize).unwrap_err(),
            );
        }

        #[rstest::rstest]
        #[case::tagged(Y2, Y_BASE)]
        #[case::ordinary("NM_CONTROL.2", "NM_CONTROL")]
        fn canonical_provider_only_synthesis_keeps_utr_projection(
            #[case] stored: &str,
            #[case] requested: &str,
            #[values(false, true)] normalize: bool,
        ) {
            let (projector, _files) = synthesis_projector(stored);
            let input = parse_hgvs(&format!("{requested}:c.*4A>C")).unwrap();
            let result = project(&projector, &input, requested, normalize).unwrap();
            assert_eq!(
                result.coding.unwrap().to_string(),
                format!("{requested}:c.*4A>C")
            );
            assert_eq!(
                result.noncoding.unwrap().to_string(),
                format!("{requested}:n.13A>C")
            );
            assert!(result.protein.is_none());
        }

        #[cfg(feature = "mmap")]
        fn termini_projector(
            with_cdot: bool,
        ) -> (
            VariantProjector<Arc<ferro_hgvs::reference::fasta::MmapFastaProvider>>,
            tempfile::TempDir,
        ) {
            let sequence = "ATGAAATAAACGACT";
            let genome = format!("C{}{}", "N".repeat(998), sequence);
            let dir = indexed_fasta(&[(GENOME, &genome), (PADDED_TX, sequence)]);
            let mut provider =
                ferro_hgvs::reference::fasta::MmapFastaProvider::new(dir.path().join("tx.fna"))
                    .unwrap();
            provider.add_transcript(coding_tx(PADDED_TX, sequence, 9, None));
            assert_eq!(provider.get_transcript(Y2).unwrap().id, PADDED_TX);
            let cdot = if with_cdot {
                CdotMapper::from_transcripts(std::iter::once(&coding_tx(Y2, sequence, 9, None)))
            } else {
                CdotMapper::new()
            };
            (
                VariantProjector::new(Projector::new(cdot), Arc::new(provider)),
                dir,
            )
        }

        #[cfg(feature = "mmap")]
        #[rstest::rstest]
        fn metadata_only_terminus_allele_does_not_consume_padded_provider(
            #[values(false, true)] normalize: bool,
        ) {
            let (projector, _files) = termini_projector(true);
            for (terminus, position) in [("pter", 1), ("qter", 1014)] {
                let input = parse_hgvs(&format!("{GENOME}({Y2}):c.{terminus}del")).unwrap();
                let leaf = project(&projector, &input, Y2, normalize).unwrap();
                assert_eq!(
                    leaf.coding.unwrap().to_string(),
                    format!("{GENOME}({Y2}):c.{terminus}del")
                );
                assert_eq!(
                    leaf.genomic.unwrap().to_string(),
                    format!("{GENOME}:g.{position}del")
                );
                assert!(leaf.protein.is_none());
            }
            let input = parse_hgvs(&format!("{GENOME}({Y2}):c.[pterdel;qterdel]")).unwrap();
            assert_two_members(&input);
            let result = project(&projector, &input, Y2, normalize).unwrap();
            assert_two_members(result.coding.as_ref().unwrap());
            assert_two_members(result.genomic.as_ref().unwrap());
            assert_eq!(
                result.coding.unwrap().to_string(),
                format!("{GENOME}({Y2}):c.[pterdel;qterdel]")
            );
            assert_eq!(
                result.genomic.unwrap().to_string(),
                format!("{GENOME}:g.[1del;1014del]")
            );
            assert!(result.protein.is_none());
            assert!(!result.is_frameshift);
        }

        fn phase8_rna_projector(
            cdot_id: &str,
            protein: Option<&str>,
            available: bool,
        ) -> VariantProjector<JsonProvider> {
            let mut provider = JsonProvider::new();
            if available {
                provider.add_transcript(coding_tx(Y2, "ATGAAATAAACGACT", 9, protein));
            }
            let metadata = coding_tx(cdot_id, "ATGAAATAAACGACT", 9, protein);
            let mapper = CdotMapper::from_transcripts(std::iter::once(&metadata));
            VariantProjector::new(Projector::new(mapper), provider)
        }

        fn phase8_rna_input(target: &str, edits: &str) -> HgvsVariant {
            let input = parse_hgvs(&format!("{target}:r.{edits}")).unwrap();
            assert_two_members(&input);
            if edits.contains("];[") {
                let HgvsVariant::Allele(outer) = &input else {
                    unreachable!()
                };
                assert!(matches!(
                    outer.variants.first(),
                    Some(HgvsVariant::Allele(_))
                ));
            }
            input
        }

        fn assert_phase8_rna_aggregate_axes_and_flags(result: &VariantProjection) {
            assert!(result.genomic.is_none());
            assert!(result.coding.is_none());
            assert!(result.noncoding.is_none());
            assert!(result.rna.is_none());
            assert!(!result.is_frameshift);
            assert!(!result.is_intronic);
            assert!(!result.is_utr);
            assert!(!result.affects_init);
        }

        #[rstest::rstest]
        #[case::missing_protein_metadata(None)]
        #[case::canonical_protein(Some(PROTEIN))]
        #[case::padded_protein(Some(PADDED_PROTEIN))]
        fn phase8_rna_available_canonical_reference_preserves_measured_aggregate_behavior(
            #[case] protein: Option<&str>,
            #[values(Y_BASE, Y2)] target: &str,
            #[values("[spl;0]", "[spl;0];[spl?]")] edits: &str,
            #[values(false, true)] normalize: bool,
        ) {
            let projector = phase8_rna_projector(Y2, protein, true);
            let input = phase8_rna_input(target, edits);
            let result = project(&projector, &input, target, normalize).unwrap();
            assert_phase8_rna_aggregate_axes_and_flags(&result);
            if protein == Some(PADDED_PROTEIN) {
                assert_protein_identity_decline(&result);
                assert_eq!(result.axis_decline_reasons.protein.as_deref(), Some(
                    "cannot project raw PAR-Y reference ENSP00000000001.02_PAR_Y: HGVS renders it as ENSP00000000001.2_PAR_Y; distinct loaded reference keys cannot be silently renamed"
                ));
            } else if edits.contains("];[") {
                assert!(result.protein.is_none());
                assert_eq!(result.axis_decline_reasons.protein.as_deref(), Some(
                    "`r.spl?` is an RNA-level effect, not a sequence change, so it has no representation on this axis"
                ));
            } else {
                assert_eq!(
                    result.protein.as_ref().unwrap().to_string(),
                    format!("{}:p.?", protein.unwrap_or(target))
                );
                assert!(result.axis_decline_reasons.protein.is_none());
            }
        }

        #[rstest::rstest]
        #[case::missing_protein_metadata(None)]
        #[case::canonical_protein(Some(PROTEIN))]
        #[case::padded_protein(Some(PADDED_PROTEIN))]
        fn phase8_rna_available_provider_cannot_hide_consumed_padded_cdot_identity(
            #[case] protein: Option<&str>,
            #[values(Y_BASE, Y2)] target: &str,
            #[values("[spl;0]", "[spl;0];[spl?]")] edits: &str,
            #[values(false, true)] normalize: bool,
        ) {
            // The provider record is canonical and can supply a translation
            // bundle. The independently padded cdot record is consumed by the
            // shared cis builder even when an outer trans allele has no p. axis.
            let projector = phase8_rna_projector(PADDED_TX, protein, true);
            let input = phase8_rna_input(target, edits);
            assert_transcript_identity_decline(
                project(&projector, &input, target, normalize).unwrap_err(),
            );
        }

        #[rstest::rstest]
        #[case::missing_protein_metadata(None)]
        #[case::canonical_protein(Some(PROTEIN))]
        #[case::padded_protein(Some(PADDED_PROTEIN))]
        fn phase8_rna_unavailable_provider_keeps_cdot_metadata_unused(
            #[case] protein: Option<&str>,
            #[values(Y2, PADDED_TX)] cdot_id: &str,
            #[values(Y_BASE, Y2)] target: &str,
            #[values("[spl;0]", "[spl;0];[spl?]")] edits: &str,
            #[values(false, true)] normalize: bool,
        ) {
            let projector = phase8_rna_projector(cdot_id, protein, false);
            let input = phase8_rna_input(target, edits);
            let result = project(&projector, &input, target, normalize).unwrap();
            assert_phase8_rna_aggregate_axes_and_flags(&result);
            assert!(result.protein.is_none());
            let effect = if normalize { "0" } else { "spl" };
            assert_eq!(result.axis_decline_reasons.protein, Some(format!(
                "`r.{effect}` is an RNA-level effect, not a sequence change, so it has no representation on this axis"
            )));
        }

        fn assert_same_axes(actual: &VariantProjection, expected: &VariantProjection) {
            for (actual, expected) in [
                (&actual.genomic, &expected.genomic),
                (&actual.coding, &expected.coding),
                (&actual.noncoding, &expected.noncoding),
                (&actual.protein, &expected.protein),
                (&actual.rna, &expected.rna),
            ] {
                assert_eq!(
                    actual.as_ref().map(ToString::to_string),
                    expected.as_ref().map(ToString::to_string)
                );
            }
            assert_eq!(actual.is_frameshift, expected.is_frameshift);
            assert_eq!(actual.is_intronic, expected.is_intronic);
            assert_eq!(actual.is_utr, expected.is_utr);
            assert_eq!(actual.affects_init, expected.affects_init);
        }

        fn assert_rna_only_leaves<P: ReferenceProvider + Clone>(
            projector: &VariantProjector<P>,
            input: &HgvsVariant,
            target: &str,
        ) {
            if let HgvsVariant::Allele(allele) = input {
                for member in &allele.variants {
                    assert_rna_only_leaves(projector, member, target);
                }
            } else {
                assert!(matches!(input, HgvsVariant::Rna(_)));
                let leaf = projector.project_normalized(input, target).unwrap();
                assert!(leaf.rna.is_some());
                assert!(leaf.coding.is_none());
                assert!(leaf.noncoding.is_none());
                assert!(leaf.genomic.is_none());
                assert!(leaf.protein.is_none());
            }
        }

        #[cfg(feature = "mmap")]
        #[rstest::rstest]
        #[case::flat("[spl;0]")]
        #[case::nested("[spl;0];[spl?]")]
        fn input_derived_rna_effect_aggregation_does_not_consume_unused_metadata(
            #[case] edits: &str,
            #[values("provider", "cdot")] unused: &str,
        ) {
            let input = parse_hgvs(&format!("{Y_BASE}:r.{edits}")).unwrap();
            assert_two_members(&input);
            if edits.contains("];[") {
                let HgvsVariant::Allele(outer) = &input else {
                    unreachable!()
                };
                assert!(matches!(
                    outer.variants.first(),
                    Some(HgvsVariant::Allele(_))
                ));
            }
            let empty =
                VariantProjector::new(Projector::new(CdotMapper::new()), JsonProvider::new());
            assert_rna_only_leaves(&empty, &input, Y_BASE);
            let baseline = empty.project_normalized(&input, Y_BASE).unwrap();
            // Preserve existing aggregate RNA assembly, rather than inventing
            // a new RNA axis while testing independence from unused metadata.
            let canonical =
                placed_projector(coding_tx(Y2, "ATGAAATAAACGACT", 9, None), false, true);
            let control = canonical.project_normalized(&input, Y_BASE).unwrap();
            assert_same_axes(&control, &baseline);
            if unused == "provider" {
                let (padded, _files) = termini_projector(true);
                assert_rna_only_leaves(&padded, &input, Y_BASE);
                let result = padded.project_normalized(&input, Y_BASE).unwrap();
                assert_same_axes(&result, &baseline);
            } else {
                let padded = placed_projector(
                    coding_tx(PADDED_TX, "ATGAAATAAACGACT", 9, None),
                    false,
                    true,
                );
                assert_rna_only_leaves(&padded, &input, Y_BASE);
                let result = padded.project_normalized(&input, Y_BASE).unwrap();
                assert_same_axes(&result, &baseline);
            }
        }

        #[cfg(feature = "mmap")]
        #[rstest::rstest]
        #[case::mixed(true, "[pterdel;*4A>C]")]
        #[case::provider_backed_all_termini(false, "[pterdel;qterdel]")]
        fn terminus_allele_does_not_skip_identity_when_provider_is_needed(
            #[case] with_cdot: bool,
            #[case] edits: &str,
            #[values(false, true)] normalize: bool,
        ) {
            let (projector, _files) = termini_projector(with_cdot);
            let required_leaves: &[&str] = if with_cdot {
                &["*4A>C"]
            } else {
                &["pterdel", "qterdel"]
            };
            for edit in required_leaves {
                let leaf = parse_hgvs(&format!("{GENOME}({Y2}):c.{edit}")).unwrap();
                assert_transcript_identity_decline(
                    project(&projector, &leaf, Y2, normalize).unwrap_err(),
                );
            }
            let input = parse_hgvs(&format!("{GENOME}({Y2}):c.{edits}")).unwrap();
            assert_two_members(&input);
            assert_transcript_identity_decline(
                project(&projector, &input, Y2, normalize).unwrap_err(),
            );
        }
    }

    #[rstest::rstest]
    fn bare_request_rejects_padded_returned_record_on_repeated_public_calls(
        #[values(false, true)] normalize: bool,
    ) {
        let projector = placed_projector(coding_tx(PADDED_TX, "ATGCCCTAA", 9, None), true, false);
        let input = parse_hgvs(&format!("{Y_BASE}:n.4C>A")).unwrap();
        for _ in 0..2 {
            assert_transcript_identity_decline(
                project(&projector, &input, Y_BASE, normalize).unwrap_err(),
            );
        }
    }
}
