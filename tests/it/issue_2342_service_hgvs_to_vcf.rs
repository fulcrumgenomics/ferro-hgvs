#![cfg(feature = "web-service")]
//! The public reverse handler must recover real genomic alleles, not format HGVS edits.

use axum::{extract::State, response::Json};
use ferro_hgvs::data::cdot::CdotMapper;
use ferro_hgvs::reference::mock::JsonProvider;
use ferro_hgvs::reference::transcript::{
    Exon, GenomeBuild as ReferenceBuild, ManeStatus, Transcript,
};
use ferro_hgvs::reference::{ReferenceProvider, Strand};
use ferro_hgvs::service::config::ServiceConfig;
use ferro_hgvs::service::handlers::vcf_convert::{hgvs_to_vcf, vcf_to_hgvs};
use ferro_hgvs::service::server::{AppState, HealthCache};
use ferro_hgvs::service::tools::ToolManager;
use ferro_hgvs::service::types::{
    GenomeBuild, HgvsToVcfRequest, HgvsToVcfResponse, VcfToHgvsRequest,
};
use std::sync::Arc;

const GENOME: &str = "ACGTTGCACTGATCGANCGTACGA";

/// The diagnostic beside a `c.` description when the state has no reference
/// provider to read codons from.
const NO_PROTEIN_SEQUENCE: &str =
    "Protein prediction unavailable: the selected transcript sequence could not be read";

fn state(genomic: bool, transcripts: bool) -> AppState {
    state_on_build(genomic, transcripts, ReferenceBuild::GRCh38)
}

fn state_on_build(genomic: bool, transcripts: bool, build: ReferenceBuild) -> AppState {
    let mut provider = JsonProvider::new();
    let mut reference_transcripts = Vec::new();
    if genomic {
        provider.add_genomic_sequence("chr1", GENOME);
        let accession = match build {
            ReferenceBuild::GRCh37 => "NC_000001.10",
            ReferenceBuild::GRCh38 => "NC_000001.11",
            ReferenceBuild::Unknown => panic!("fixture requires a known genome build"),
        };
        provider.add_genomic_sequence(accession, GENOME);
    }
    if transcripts {
        provider.mark_non_version_exact("NM_PLUS.2");
        for (id, strand) in [("NM_PLUS.1", Strand::Plus), ("NM_MINUS.1", Strand::Minus)] {
            let sequence = if strand == Strand::Plus {
                GENOME.to_string()
            } else {
                ferro_hgvs::sequence::reverse_complement(GENOME)
            };
            let tx = Transcript::new(
                id.to_string(),
                None,
                strand,
                Some(sequence),
                Some(3),
                Some(20),
                vec![Exon::with_genomic(1, 1, 24, 1, 24)],
                Some("chr1".to_string()),
                Some(1),
                Some(24),
                build,
                ManeStatus::None,
                None,
                None,
            );
            provider.add_transcript(tx.clone());
            reference_transcripts.push(tx);
        }
    }
    AppState {
        tool_manager: Arc::new(ToolManager::empty()),
        config: Arc::new(ServiceConfig::default()),
        health_cache: HealthCache::default(),
        cdot: transcripts.then(|| {
            Arc::new(CdotMapper::from_transcripts_with_build(
                reference_transcripts.iter(),
                &build.to_string(),
            ))
        }),
        reference: Some(Arc::new(provider)),
        liftover: None,
    }
}

async fn convert(state: &AppState, hgvs: &str) -> HgvsToVcfResponse {
    hgvs_to_vcf(
        State(state.clone()),
        Json(HgvsToVcfRequest {
            hgvs: hgvs.to_string(),
            build: GenomeBuild::GRCh38,
        }),
    )
    .await
    .expect("record errors belong in the response")
    .0
}

async fn assert_record(state: &AppState, hgvs: &str, expected: (u64, &str, &str)) {
    let response = convert(state, hgvs).await;
    assert!(response.error.is_none(), "{hgvs}: {:?}", response.error);
    let json = serde_json::to_value(&response).unwrap();
    assert_eq!(json.as_object().unwrap().len(), 3);
    assert!(json.get("processing_time_ms").unwrap().is_u64());
    assert_eq!(json["vcf"].as_object().unwrap().len(), 5);
    assert_eq!(json["vcf"]["ref"], expected.1);
    let record = response.vcf.expect(hgvs);
    assert_eq!(response.input, hgvs);
    assert_eq!(record.chrom, "chr1", "{hgvs}");
    assert_eq!(record.build, "GRCh38");
    assert_eq!(
        (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
        expected,
        "{hgvs}"
    );
    let offset = (record.pos - 1) as usize;
    assert_eq!(
        &GENOME[offset..offset + record.ref_allele.len()],
        record.ref_allele,
        "REF at {hgvs}"
    );
}

/// Corresponding genomic, plus c./n., and minus c./n. spellings. CDS starts at tx 3.
async fn axes(edits: [&str; 5], expected: (u64, &str, &str)) {
    let state = state(true, true);
    let prefixes = [
        "NC_000001.11:g.",
        "NM_PLUS.1:c.",
        "NM_PLUS.1:n.",
        "NM_MINUS.1:c.",
        "NM_MINUS.1:n.",
    ];
    let mut failures = Vec::new();
    for (prefix, edit) in prefixes.into_iter().zip(edits) {
        let hgvs = format!("{prefix}{edit}");
        let response = convert(&state, &hgvs).await;
        let matches = response.error.is_none()
            && response.vcf.as_ref().is_some_and(|record| {
                record.chrom == "chr1"
                    && record.build == "GRCh38"
                    && (record.pos, record.ref_allele.as_str(), record.alt.as_str()) == expected
            });
        println!(
            "CENSUS\t{}\t{hgvs}\t{response:?}",
            if matches { "PASS" } else { "FAIL" }
        );
        if !matches {
            failures.push((hgvs, response));
        }
    }
    assert!(failures.is_empty(), "expected {expected:?}: {failures:?}");
}

mod review_round6 {
    use super::*;

    #[tokio::test]
    async fn forward_refuses_nonliteral_alts_for_nc_and_numeric_contigs() {
        let state = state(true, false);
        let mut failures = Vec::new();
        for chrom in ["NC_000001.11", "1"] {
            for reference in ["A", "AC"] {
                for alt in ["<DEL>", "*", "A]2:9]", "[2:9[A", "A,T", "."] {
                    let response = vcf_to_hgvs(
                        State(state.clone()),
                        Json(VcfToHgvsRequest {
                            chrom: chrom.into(),
                            pos: 8,
                            ref_allele: reference.into(),
                            alt: alt.into(),
                            build: GenomeBuild::GRCh38,
                            transcript: None,
                        }),
                    )
                    .await
                    .expect("unsupported alleles must receive a record diagnostic")
                    .0;
                    if response.error.is_none()
                        || response.hgvs_g.is_some()
                        || response.hgvs_c.is_some()
                        || response.hgvs_p.is_some()
                    {
                        failures.push(format!("{chrom} {reference}>{alt}: {response:?}"));
                    }
                }
            }
        }
        assert!(failures.is_empty(), "invalid ALT formatting: {failures:?}");
    }

    #[tokio::test]
    async fn forward_preserves_literal_alts_including_t_for_nc_and_numeric_contigs() {
        let state = state(true, false);
        for chrom in ["NC_000001.11", "1"] {
            for (reference, alt, edit) in [
                ("A", "T", "8A>T"),
                ("A", "AT", "8_9insT"),
                ("AC", "A", "9del"),
                ("AC", "T", "8_9delinsT"),
                ("AC", "TN", "8_9delinsTN"),
            ] {
                let response = vcf_to_hgvs(
                    State(state.clone()),
                    Json(VcfToHgvsRequest {
                        chrom: chrom.into(),
                        pos: 8,
                        ref_allele: reference.into(),
                        alt: alt.into(),
                        build: GenomeBuild::GRCh38,
                        transcript: None,
                    }),
                )
                .await
                .unwrap()
                .0;
                assert!(
                    response.error.is_none(),
                    "{chrom} {reference}>{alt}: {response:?}"
                );
                assert_eq!(response.hgvs_g, Some(format!("NC_000001.11:g.{edit}")));
                assert_eq!(response.vcf.ref_allele, reference);
                assert_eq!(response.vcf.alt, alt);
            }
        }
    }

    #[tokio::test]
    async fn reverse_preserves_authored_claims_until_exact_reference_validation() {
        let state = state(true, false);
        let mut failures = Vec::new();
        for edit in [
            "7_8del3",
            "7_8dup3",
            "7_8delTTinsAA",
            "7_8del3insAA",
            "7_8TT>AA",
            "7_8invTT",
            "7_8inv3",
        ] {
            let input = format!("NC_000001.11:g.{edit}");
            let response = convert(&state, &input).await;
            if response.vcf.is_some() || response.error.is_none() {
                failures.push(format!("{input}: {response:?}"));
            }
        }
        assert!(failures.is_empty(), "lost authored claims: {failures:?}");
    }

    #[tokio::test]
    async fn reverse_keeps_matching_and_suffix_free_authored_claim_controls() {
        let state = state(true, false);
        for edit in ["7_8del", "7_8del2"] {
            assert_record(&state, &format!("NC_000001.11:g.{edit}"), (6, "GCA", "G")).await;
        }
        for edit in ["7_8dup", "7_8dup2"] {
            assert_record(&state, &format!("NC_000001.11:g.{edit}"), (8, "A", "ACA")).await;
        }
        for edit in ["7_8delinsAA", "7_8delCAinsAA", "7_8del2insAA", "7_8CA>AA"] {
            assert_record(&state, &format!("NC_000001.11:g.{edit}"), (7, "CA", "AA")).await;
        }
        for edit in ["7_8inv", "7_8invCA", "7_8inv2"] {
            assert_record(&state, &format!("NC_000001.11:g.{edit}"), (7, "CA", "TG")).await;
        }
    }
}

mod review_round4 {
    use super::*;
    use ferro_hgvs::FerroError;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[derive(Clone, Copy)]
    enum ReadMode {
        Present,
        Missing,
        Io,
        Short,
        MissingBase,
    }

    struct ProbeReference {
        mode: ReadMode,
        reads: Arc<AtomicUsize>,
    }

    impl ReferenceProvider for ProbeReference {
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            Err(FerroError::ReferenceNotFound { id: id.into() })
        }
        fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
            panic!("exact service reads must not use a generic fallback")
        }
        fn get_genomic_sequence_exact(
            &self,
            accession: &str,
            start: u64,
            end: u64,
        ) -> Result<String, FerroError> {
            self.reads.fetch_add(1, Ordering::Relaxed);
            match self.mode {
                ReadMode::Missing => {
                    return Err(FerroError::ReferenceNotFound {
                        id: accession.into(),
                    })
                }
                ReadMode::Io => {
                    return Err(FerroError::Io {
                        msg: "private reference/secret.fa".into(),
                    })
                }
                ReadMode::Short => return Ok(String::new()),
                ReadMode::MissingBase if start != end => {
                    return Err(FerroError::ReferenceNotFound {
                        id: accession.into(),
                    });
                }
                _ => {}
            }
            if end < start || end > GENOME.len() as u64 {
                return Err(FerroError::InvalidCoordinates {
                    msg: "outside exact record".into(),
                });
            }
            let sequence = if accession == "NC_000001.10" {
                "C".repeat(GENOME.len())
            } else {
                GENOME.to_string()
            };
            Ok(sequence[start as usize..end as usize].to_string())
        }
    }

    fn probing_state(mode: ReadMode) -> (AppState, Arc<AtomicUsize>) {
        let reads = Arc::new(AtomicUsize::new(0));
        let mut state = state(false, false);
        state.reference = Some(Arc::new(ProbeReference {
            mode,
            reads: reads.clone(),
        }));
        (state, reads)
    }

    async fn reverse(state: &AppState, input: &str, build: GenomeBuild) -> HgvsToVcfResponse {
        hgvs_to_vcf(
            State(state.clone()),
            Json(HgvsToVcfRequest {
                hgvs: input.into(),
                build,
            }),
        )
        .await
        .expect("record errors must not become HTTP task failures")
        .0
    }

    #[tokio::test]
    async fn authored_substitution_checks_exact_bounds() {
        let (state, _) = probing_state(ReadMode::Present);
        for input in ["NC_000001.11:g.25A>G", "NC_000001.11:g.24_25A>G"] {
            let outside = convert(&state, input).await;
            assert!(outside.vcf.is_none(), "{outside:?}");
            assert!(outside.error.is_some());
        }
    }

    #[tokio::test]
    async fn authored_substitution_propagates_hard_and_integrity_errors() {
        for mode in [ReadMode::Io, ReadMode::Short, ReadMode::MissingBase] {
            let (state, reads) = probing_state(mode);
            let response = convert(&state, "NC_000001.11:g.8A>G").await;
            assert!(response.vcf.is_none(), "{response:?}");
            let error = response
                .error
                .expect("hard/integrity failure must be explicit");
            assert!(!error.contains("secret.fa"), "{error}");
            assert!(reads.load(Ordering::Relaxed) > 0);
        }
    }

    #[tokio::test]
    async fn authored_substitution_accepts_a_matching_present_reference() {
        let (state, reads) = probing_state(ReadMode::Present);
        assert_record(&state, "NC_000001.11:g.8A>G", (8, "A", "G")).await;
        assert!(reads.load(Ordering::Relaxed) > 0);
    }

    #[tokio::test]
    async fn authored_substitution_refuses_a_mismatching_present_reference() {
        let (state, reads) = probing_state(ReadMode::Present);
        let response = convert(&state, "NC_000001.11:g.8T>G").await;
        assert!(response.vcf.is_none(), "{response:?}");
        assert_eq!(
            response.error.as_deref(),
            Some("Authored reference bases do not match the selected reference")
        );
        assert!(reads.load(Ordering::Relaxed) > 0);
    }

    #[tokio::test]
    async fn authored_substitution_keeps_authored_bases_when_exact_reference_is_missing() {
        let (state, reads) = probing_state(ReadMode::Missing);
        let response = convert(&state, "NC_000001.11:g.8T>G").await;
        assert!(response.error.is_none(), "{response:?}");
        let record = response.vcf.unwrap();
        assert_eq!(
            (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
            (8, "T", "G")
        );
        assert!(reads.load(Ordering::Relaxed) > 0);
    }

    #[tokio::test]
    async fn versioned_other_build_is_refused_before_any_reference_read() {
        for (wrong, build) in [
            ("NC_000001.10", GenomeBuild::GRCh38),
            ("NC_000001.11", GenomeBuild::GRCh37),
        ] {
            let (state, reads) = probing_state(ReadMode::Present);
            let response = reverse(&state, &format!("{wrong}:g.8_9insAG"), build).await;
            assert!(response.vcf.is_none(), "{response:?}");
            assert!(
                response
                    .error
                    .as_deref()
                    .is_some_and(|e| e.contains("genome build")),
                "{response:?}"
            );
            assert_eq!(reads.load(Ordering::Relaxed), 0);
        }
        for (nc, build, base) in [
            ("NC_000001.10", GenomeBuild::GRCh37, "C"),
            ("NC_000001.11", GenomeBuild::GRCh38, "A"),
            ("NC_012920.1", GenomeBuild::GRCh37, "A"),
            ("NC_012920.1", GenomeBuild::GRCh38, "A"),
        ] {
            let (state, _) = probing_state(ReadMode::Present);
            let response = reverse(&state, &format!("{nc}:g.8_9insAG"), build).await;
            assert!(response.error.is_none(), "{response:?}");
            let record = response.vcf.unwrap();
            assert_eq!(record.build, build.as_str());
            assert_eq!(
                (record.pos, record.ref_allele, record.alt),
                (8, base.into(), format!("{base}AG"))
            );
        }
    }

    #[tokio::test]
    async fn whole_entity_identity_never_becomes_a_placeholder_locus() {
        let (state, reads) = probing_state(ReadMode::Present);
        let response = convert(&state, "NC_000001.11:g.=").await;
        assert!(response.vcf.is_none(), "{response:?}");
        assert!(
            response
                .error
                .as_deref()
                .is_some_and(|e| e.contains("Whole-entity identity")),
            "{response:?}"
        );
        assert_eq!(reads.load(Ordering::Relaxed), 0);
        assert_record(&state, "NC_000001.11:g.1=", (1, "A", "A")).await;
    }

    #[tokio::test]
    async fn transcript_whole_entity_identity_does_not_become_a_point_record() {
        let state = state(true, true);
        for axis in ["c", "n"] {
            let response = convert(&state, &format!("NM_PLUS.1:{axis}.=")).await;
            assert!(response.vcf.is_none(), "{response:?}");
            assert!(response.error.is_some(), "{response:?}");
        }
        assert_record(&state, "NM_PLUS.1:c.1=", (3, "G", "G")).await;
        assert_record(&state, "NM_PLUS.1:n.1=", (1, "A", "A")).await;
    }

    #[tokio::test]
    async fn insertion_validates_the_right_flank_at_record_end() {
        let state = state(true, false);
        let response = convert(&state, "NC_000001.11:g.24_25insAG").await;
        assert!(response.vcf.is_none(), "{response:?}");
        assert!(response.error.is_some());
        assert_record(&state, "NC_000001.11:g.23_24insAG", (23, "G", "GAG")).await;
    }

    #[tokio::test]
    async fn position_one_indels_use_valid_vcf_anchoring() {
        let state = state(true, false);
        assert_record(&state, "NC_000001.11:g.1delA", (1, "AC", "C")).await;
        assert_record(&state, "NC_000001.11:g.1_2delAC", (1, "ACG", "G")).await;
        assert_record(&state, "NC_000001.11:g.1delinsAG", (1, "A", "AG")).await;
        assert_record(&state, "NC_000001.11:g.1_2delinsT", (1, "AC", "T")).await;
        let mut single = super::state(false, false);
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.11", "A");
        single.reference = Some(Arc::new(provider));
        assert_record(&single, "NC_000001.11:g.1delinsAG", (1, "A", "AG")).await;
        for input in ["NC_000001.11:g.1del", "NC_000001.11:g.1_2insAG"] {
            let missing_flank = convert(&single, input).await;
            assert!(missing_flank.vcf.is_none(), "{missing_flank:?}");
            assert!(missing_flank.error.is_some());
        }
        let whole = convert(&state, "NC_000001.11:g.1_24del").await;
        assert!(whole.vcf.is_none(), "{whole:?}");
        assert!(whole.error.is_some());
    }

    /// The forward handler keeps the replacement span for a padded insertion at
    /// the contig's last base, so its output converts back on the same
    /// reference; an insertion with a base after POS keeps its insertion form.
    #[tokio::test]
    async fn insertion_at_the_last_contig_base_keeps_the_replacement_span() {
        let mut single = super::state(false, false);
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.11", "A");
        single.reference = Some(Arc::new(provider));
        let genomic = |state: AppState, pos: u64, reference: &str, alt: &str| {
            let (reference, alt) = (reference.to_string(), alt.to_string());
            async move {
                vcf_to_hgvs(
                    State(state),
                    Json(VcfToHgvsRequest {
                        chrom: "NC_000001.11".into(),
                        pos,
                        ref_allele: reference,
                        alt,
                        build: GenomeBuild::GRCh38,
                        transcript: None,
                    }),
                )
                .await
                .unwrap()
                .0
                .hgvs_g
            }
        };
        let emitted = genomic(single.clone(), 1, "A", "AG").await;
        assert_eq!(emitted.as_deref(), Some("NC_000001.11:g.1delinsAG"));
        assert_record(&single, emitted.as_deref().unwrap(), (1, "A", "AG")).await;
        // With a following base, or without a reference to check, the
        // insertion form is unchanged.
        let full = state(true, false);
        assert_eq!(
            genomic(full.clone(), 1, "A", "AG").await.as_deref(),
            Some("NC_000001.11:g.1_2insG")
        );
        assert_record(&full, "NC_000001.11:g.1_2insG", (1, "A", "AG")).await;
        assert_eq!(
            genomic(super::state(false, false), 1, "A", "AG")
                .await
                .as_deref(),
            Some("NC_000001.11:g.1_2insG")
        );
    }

    #[tokio::test]
    async fn typed_transcript_numeric_sex_aliases_match_the_same_exact_placement() {
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000023.11", GENOME);
        let tx = Transcript::new(
            "NM_ALIAS.1".into(),
            None,
            Strand::Plus,
            Some(GENOME.into()),
            Some(1),
            Some(24),
            vec![Exon::with_genomic(1, 1, 24, 1, 24)],
            Some("NC_000023.11".into()),
            Some(1),
            Some(24),
            ReferenceBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        );
        provider.add_transcript(tx.clone());
        for separate_mapper in [true, false] {
            let mut state = state(false, false);
            state.reference = Some(Arc::new(provider.clone()));
            state.cdot = separate_mapper
                .then(|| Arc::new(CdotMapper::from_transcripts_with_build([&tx], "GRCh38")));
            for chrom in ["chrX", "chr23", "23"] {
                let input = format!("GRCh38({chrom})(NM_ALIAS.1):c.8_9insAG");
                let response = convert(&state, &input).await;
                assert!(response.error.is_none(), "{input}: {response:?}");
                let record = response.vcf.unwrap();
                assert_eq!(
                    (
                        record.chrom.as_str(),
                        record.pos,
                        record.ref_allele.as_str(),
                        record.alt.as_str()
                    ),
                    ("NC_000023.11", 8, "A", "AAG")
                );
            }
            let mismatch = convert(&state, "GRCh38(chr24)(NM_ALIAS.1):c.8_9insAG").await;
            assert!(mismatch.vcf.is_none(), "{mismatch:?}");
        }
    }

    #[tokio::test]
    async fn forward_transcript_selection_uses_requested_build_and_contig() {
        for placement in [Some("NC_000001.10"), Some("NC_000002.11"), None] {
            let mut builds = serde_json::json!({"GRCh38": {"contig":"NC_000001.11", "strand":"+",
                "exons":[[20,32,1,0,12,"M12"]]}});
            if let Some(contig) = placement {
                builds["GRCh37"] =
                    serde_json::json!({"contig":contig,"strand":"+","exons":[[0,12,1,0,12,"M12"]]});
            }
            let json = serde_json::json!({"transcripts":{"NM_PARENT.1":{
                "gene_name":"TEST","start_codon":0,"stop_codon":12,"genome_builds":builds}}});
            let mut state = state(false, false);
            state.cdot = Some(Arc::new(
                CdotMapper::from_reader(json.to_string().as_bytes()).unwrap(),
            ));
            for (build, chrom, pos, expected) in [
                (
                    GenomeBuild::GRCh37,
                    "chr1",
                    5,
                    placement == Some("NC_000001.10"),
                ),
                (
                    GenomeBuild::GRCh37,
                    "NC_000001.10",
                    5,
                    placement == Some("NC_000001.10"),
                ),
                (GenomeBuild::GRCh38, "chr1", 25, true),
            ] {
                let response = vcf_to_hgvs(
                    State(state.clone()),
                    Json(VcfToHgvsRequest {
                        chrom: chrom.into(),
                        pos,
                        ref_allele: "A".into(),
                        alt: "G".into(),
                        build,
                        transcript: Some("NM_PARENT.1".into()),
                    }),
                )
                .await
                .unwrap()
                .0;
                let nc = if build == GenomeBuild::GRCh37 {
                    "NC_000001.10"
                } else {
                    "NC_000001.11"
                };
                assert_eq!(response.hgvs_g, Some(format!("{nc}:g.{pos}A>G")));
                if expected {
                    assert_eq!(
                        response.hgvs_c.as_deref(),
                        Some("NM_PARENT.1:c.5A>G"),
                        "{response:?}"
                    );
                    assert!(response.hgvs_p.is_none(), "{response:?}");
                    assert_eq!(
                        response.error.as_deref(),
                        Some(NO_PROTEIN_SEQUENCE),
                        "{response:?}"
                    );
                } else {
                    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
                    assert!(response
                        .error
                        .is_some_and(|error| error != NO_PROTEIN_SEQUENCE));
                }
            }
        }
    }
}

mod review_round5 {
    use super::*;
    use ferro_hgvs::FerroError;
    use std::sync::Mutex;

    fn source_axis_state(strand: Strand, spliced: bool, separate_mapper: bool) -> AppState {
        let genome = if spliced { "ACGTTTTTACGA" } else { "ACGTACGA" };
        let sequence = match (spliced, strand) {
            (false, Strand::Plus) => "ACGAACGA",
            (false, Strand::Minus) => "TCGTTCGT",
            (true, Strand::Plus) => "ACGTACGA",
            (true, Strand::Minus) => "TCGTACGT",
            _ => unreachable!("fixture requires an oriented transcript"),
        };
        let exons = if spliced {
            match strand {
                Strand::Plus => vec![
                    Exon::with_genomic(1, 1, 4, 1, 4),
                    Exon::with_genomic(2, 5, 8, 9, 12),
                ],
                Strand::Minus => vec![
                    Exon::with_genomic(1, 1, 4, 9, 12),
                    Exon::with_genomic(2, 5, 8, 1, 4),
                ],
                _ => unreachable!(),
            }
        } else {
            vec![Exon::with_genomic(1, 1, 8, 1, 8)]
        };
        let tx = Transcript::new(
            "NM_SOURCE.1".into(),
            None,
            strand,
            Some(sequence.into()),
            Some(1),
            Some(8),
            exons,
            Some("chr1".into()),
            Some(1),
            Some(genome.len() as u64),
            ReferenceBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        );
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.11", genome);
        provider.add_transcript(tx.clone());
        let mut state = state(false, false);
        state.reference = Some(Arc::new(provider));
        state.cdot = separate_mapper
            .then(|| Arc::new(CdotMapper::from_transcripts_with_build([&tx], "GRCh38")));
        state
    }

    #[tokio::test]
    async fn source_matching_deletions_validate_before_genomic_projection() {
        let mut failures = Vec::new();
        for spliced in [false, true] {
            for strand in [Strand::Plus, Strand::Minus] {
                let (interval, matching, mismatched, expected) = match (spliced, strand) {
                    (false, Strand::Plus) => ("3_4", "GA", "GT", (2, "CGT", "C")),
                    (false, Strand::Minus) => ("5_6", "TC", "AC", (2, "CGT", "C")),
                    (true, Strand::Plus) => ("2_6", "CGTAC", "AGTAC", (1, "ACGTTTTTAC", "A")),
                    (true, Strand::Minus) => ("2_6", "CGTAC", "AGTAC", (2, "CGTTTTTACG", "C")),
                    _ => unreachable!(),
                };
                for separate_mapper in [false, true] {
                    let state = source_axis_state(strand, spliced, separate_mapper);
                    for axis in ["c", "n"] {
                        for payload in [matching, "", mismatched] {
                            let input = format!("NM_SOURCE.1:{axis}.{interval}del{payload}");
                            let response = convert(&state, &input).await;
                            let correct = if payload == mismatched {
                                response.vcf.is_none() && response.error.is_some()
                            } else {
                                response.error.is_none()
                                    && response.vcf.as_ref().is_some_and(|record| {
                                        (
                                            record.pos,
                                            record.ref_allele.as_str(),
                                            record.alt.as_str(),
                                        ) == expected
                                    })
                            };
                            if !correct {
                                failures.push(format!(
                                    "spliced={spliced} strand={strand:?} mapper={separate_mapper} {input}: {response:?}"
                                ));
                            }
                        }
                    }
                }
            }
        }
        assert!(
            failures.is_empty(),
            "source deletion failures: {failures:?}"
        );
    }

    #[tokio::test]
    async fn source_disagreeing_or_spliced_duplications_are_declined() {
        let mut failures = Vec::new();
        for spliced in [false, true] {
            for strand in [Strand::Plus, Strand::Minus] {
                let (interval, matching, mismatched) = match (spliced, strand) {
                    (false, Strand::Plus) => ("3_4", "GA", "GT"),
                    (false, Strand::Minus) => ("5_6", "TC", "AC"),
                    (true, _) => ("2_6", "CGTAC", "AGTAC"),
                    _ => unreachable!(),
                };
                for separate_mapper in [false, true] {
                    let state = source_axis_state(strand, spliced, separate_mapper);
                    for axis in ["c", "n"] {
                        for payload in [matching, "", mismatched] {
                            let input = format!("NM_SOURCE.1:{axis}.{interval}dup{payload}");
                            let response = convert(&state, &input).await;
                            if response.vcf.is_some() || response.error.is_none() {
                                failures.push(format!(
                                    "spliced={spliced} strand={strand:?} mapper={separate_mapper} {input}: {response:?}"
                                ));
                            }
                        }
                    }
                }
            }
        }
        assert!(
            failures.is_empty(),
            "source duplication failures: {failures:?}"
        );
    }

    #[tokio::test]
    async fn explicit_genomic_parents_keep_payload_validation_in_the_parent_frame() {
        for separate_mapper in [false, true] {
            for strand in [Strand::Plus, Strand::Minus] {
                let state = source_axis_state(strand, false, separate_mapper);
                let (interval, genomic_payload, transcript_payload) = if strand == Strand::Plus {
                    ("3_4", "GT", "GA")
                } else {
                    ("5_6", "AC", "TC")
                };
                for axis in ["c", "n"] {
                    for (edit, expected) in [("del", (2, "CGT", "C")), ("dup", (4, "T", "TGT"))] {
                        for payload in ["", genomic_payload] {
                            let input = format!(
                                "NC_000001.11(NM_SOURCE.1):{axis}.{interval}{edit}{payload}"
                            );
                            let response = convert(&state, &input).await;
                            assert!(response.error.is_none(), "{input}: {response:?}");
                            let record = response.vcf.unwrap();
                            assert_eq!(
                                (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                                expected,
                                "{input} strand={strand:?} mapper={separate_mapper}"
                            );
                        }
                        let input = format!(
                            "NC_000001.11(NM_SOURCE.1):{axis}.{interval}{edit}{transcript_payload}"
                        );
                        let response = convert(&state, &input).await;
                        assert!(
                            response.vcf.is_none() && response.error.is_some(),
                            "{input}: {response:?}"
                        );
                    }
                }
            }
        }
    }

    #[tokio::test]
    async fn bare_intronic_payloads_refuse_without_changing_suffix_free_deletions() {
        for separate_mapper in [false, true] {
            for strand in [Strand::Plus, Strand::Minus] {
                let state = source_axis_state(strand, true, separate_mapper);
                let (payload, expected) = if strand == Strand::Plus {
                    ("T", (4, "TT", "T"))
                } else {
                    ("A", (7, "TT", "T"))
                };
                for axis in ["c", "n"] {
                    for prefix in ["NM_SOURCE.1", "NC_000001.11(NM_SOURCE.1)"] {
                        let input = format!("{prefix}:{axis}.4+1del");
                        let response = convert(&state, &input).await;
                        assert!(response.error.is_none(), "{input}: {response:?}");
                        let record = response.vcf.unwrap();
                        assert_eq!(
                            (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                            expected
                        );
                    }
                    for edit in ["del", "dup"] {
                        let input = format!("NM_SOURCE.1:{axis}.4+1{edit}{payload}");
                        let response = convert(&state, &input).await;
                        assert!(
                            response.vcf.is_none() && response.error.is_some(),
                            "{input}: {response:?}"
                        );
                        let input = format!("NC_000001.11(NM_SOURCE.1):{axis}.4+1{edit}{payload}");
                        let response = convert(&state, &input).await;
                        assert!(response.error.is_none(), "{input}: {response:?}");
                        let record = response.vcf.unwrap();
                        let expected = if edit == "del" {
                            expected
                        } else if strand == Strand::Plus {
                            (5, "T", "TT")
                        } else {
                            (8, "T", "TT")
                        };
                        assert_eq!(
                            (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                            expected
                        );
                    }
                }
            }
        }
    }

    #[tokio::test]
    async fn source_payload_reads_are_bounded_without_unqualified_sequence_lookup() {
        let mut state = source_axis_state(Strand::Plus, false, true);
        let selected = (*state
            .reference
            .as_ref()
            .unwrap()
            .get_transcript("NM_SOURCE.1")
            .unwrap())
        .clone();
        let mut provider = JsonProvider::new();
        provider.add_transcript(selected);
        provider.add_genomic_sequence("NC_000001.11", "ACGTACGA");
        let generic_reads = Arc::new(Mutex::new(Vec::new()));
        state.reference = Some(Arc::new(SourceBindingProvider {
            inner: provider,
            generic_reads: generic_reads.clone(),
            bare_source: None,
            lookup_error: None,
        }));
        for edit in ["delGA", "dup"] {
            for axis in ["c", "n"] {
                let input = format!("NM_SOURCE.1:{axis}.1_1000002{edit}");
                let response = convert(&state, &input).await;
                assert!(
                    response.vcf.is_none() && response.error.is_some(),
                    "{input}: {response:?}"
                );
                assert!(
                    generic_reads.lock().unwrap().is_empty(),
                    "oversized source interval was read"
                );
            }
        }
        for axis in ["c", "n"] {
            let response = convert(&state, &format!("NM_SOURCE.1:{axis}.3_4delGA")).await;
            assert!(response.error.is_none(), "{response:?}");
            let record = response.vcf.unwrap();
            assert_eq!(
                (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                (2, "CGT", "C")
            );
        }
        assert!(
            generic_reads.lock().unwrap().is_empty(),
            "source binding escaped during realignment"
        );
    }

    struct SourceBindingProvider {
        inner: JsonProvider,
        generic_reads: Arc<Mutex<Vec<String>>>,
        bare_source: Option<&'static str>,
        lookup_error: Option<Arc<std::sync::atomic::AtomicUsize>>,
    }

    impl ReferenceProvider for SourceBindingProvider {
        // The fixture records carry their own (deposited) sequences.
        fn has_deposited_transcript_sequence(&self, id: &str) -> bool {
            self.inner.has_deposited_transcript_sequence(id)
        }
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            let id = if id == "NM_SOURCE" || id == "MYTX" {
                self.bare_source.unwrap_or(id)
            } else {
                id
            };
            self.inner.get_transcript(id)
        }
        fn get_transcript_for_variant(
            &self,
            variant: &ferro_hgvs::hgvs::variant::HgvsVariant,
        ) -> Result<Arc<Transcript>, FerroError> {
            if let Some(attempts) = &self.lookup_error {
                attempts.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                return Err(FerroError::Io {
                    msg: "private source/lookup.fa".into(),
                });
            }
            if ["NM_SOURCE", "MYTX"]
                .contains(&variant.accession().unwrap().transcript_accession().as_str())
            {
                if let Some(id) = self.bare_source {
                    return self.inner.get_transcript(id);
                }
            }
            self.inner.get_transcript_for_variant(variant)
        }
        fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
            self.generic_reads.lock().unwrap().push(id.into());
            let id = if id == "NM_SOURCE" || id == "MYTX" {
                self.bare_source.unwrap_or(id)
            } else {
                id
            };
            self.inner.get_sequence(id, start, end)
        }
        fn get_genomic_sequence_exact(
            &self,
            id: &str,
            start: u64,
            end: u64,
        ) -> Result<String, FerroError> {
            self.inner.get_genomic_sequence_exact(id, start, end)
        }
        fn has_genomic_data(&self) -> bool {
            true
        }
        fn has_transcript_version_exact(&self, id: &str) -> bool {
            self.inner.has_transcript_version_exact(id)
        }
    }

    fn suffix_free_deletion_state(
        strand: Strand,
        source_mode: &str,
        separate_mapper: bool,
    ) -> (AppState, Arc<Mutex<Vec<String>>>) {
        let genome = if strand == Strand::Plus {
            "CAATGCGCTAA"
        } else {
            "ATGCGCTAACTT"
        };
        let oriented = |sequence: &str| {
            if strand == Strand::Plus {
                sequence.to_string()
            } else {
                ferro_hgvs::sequence::reverse_complement(sequence)
            }
        };
        let selected = Transcript::new(
            "NM_GAP.1".into(),
            None,
            strand,
            Some(oriented("ATGCGCTAACT")),
            Some(1),
            Some(11),
            vec![Exon::with_genomic(1, 1, 11, 1, genome.len() as u64)],
            Some("chr1".into()),
            Some(1),
            Some(genome.len() as u64),
            ReferenceBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        );
        let mut default = selected.clone();
        // The unqualified plus-strand sequence equals the genome, suppressing
        // the correction that the build-selected transcript requires.
        default.sequence = Some(oriented(genome));
        let mut source = selected.clone();
        match source_mode {
            "bound" => {}
            "missing" => source.sequence = None,
            "short" => source.sequence = Some("A".into()),
            _ => panic!("unknown source mode"),
        }
        let mut provider = JsonProvider::new();
        provider.add_transcript(default);
        provider.add_transcript_on_build("GRCh38", source);
        provider.add_genomic_sequence("NC_000001.11", genome);
        let generic_reads = Arc::new(Mutex::new(Vec::new()));
        let mut state = state(false, false);
        state.cdot = separate_mapper.then(|| {
            Arc::new(CdotMapper::from_transcripts_with_build(
                [&selected],
                "GRCh38",
            ))
        });
        state.reference = Some(Arc::new(SourceBindingProvider {
            inner: provider,
            generic_reads: generic_reads.clone(),
            bare_source: None,
            lookup_error: None,
        }));
        (state, generic_reads)
    }

    #[tokio::test]
    async fn suffix_free_exonic_deletion_realigns_from_build_selected_source() {
        let mut failures = Vec::new();
        for separate_mapper in [false, true] {
            for (strand, expected) in [
                (Strand::Plus, (6, "CG", "C")),
                (Strand::Minus, (6, "CT", "C")),
            ] {
                let (state, generic_reads) =
                    suffix_free_deletion_state(strand, "bound", separate_mapper);
                for axis in ["c", "n"] {
                    generic_reads.lock().unwrap().clear();
                    let input = format!("NM_GAP.1:{axis}.5del");
                    let response = convert(&state, &input).await;
                    let correct = response.error.is_none()
                        && response.vcf.as_ref().is_some_and(|record| {
                            (record.pos, record.ref_allele.as_str(), record.alt.as_str())
                                == expected
                        });
                    if !correct || !generic_reads.lock().unwrap().is_empty() {
                        failures.push(format!(
                            "{input} {strand:?} mapper={separate_mapper}: {response:?}; generic={:?}",
                            generic_reads.lock().unwrap()
                        ));
                    }
                }
            }
        }
        assert!(
            failures.is_empty(),
            "unbound suffix-free realignment: {failures:?}"
        );
    }

    #[tokio::test]
    async fn suffix_free_exonic_deletion_refuses_unreadable_selected_source() {
        let mut failures = Vec::new();
        for separate_mapper in [false, true] {
            for strand in [Strand::Plus, Strand::Minus] {
                for mode in ["missing", "short"] {
                    let (state, generic_reads) =
                        suffix_free_deletion_state(strand, mode, separate_mapper);
                    for axis in ["c", "n"] {
                        generic_reads.lock().unwrap().clear();
                        let input = format!("NM_GAP.1:{axis}.5del");
                        let response = convert(&state, &input).await;
                        if response.vcf.is_some()
                            || response.error.is_none()
                            || !generic_reads.lock().unwrap().is_empty()
                        {
                            failures.push(format!(
                                "{mode} {input} {strand:?} mapper={separate_mapper}: {response:?}; generic={:?}",
                                generic_reads.lock().unwrap()
                            ));
                        }
                    }
                }
            }
        }
        assert!(
            failures.is_empty(),
            "selected-source fallback: {failures:?}"
        );
    }

    #[tokio::test]
    async fn build_selected_source_sequence_stays_bound_during_validation_and_projection() {
        let mut state = source_axis_state(Strand::Plus, false, true);
        let selected = (*state
            .reference
            .as_ref()
            .unwrap()
            .get_transcript("NM_SOURCE.1")
            .unwrap())
        .clone();
        let mut default = selected.clone();
        default.sequence = Some("ACGTACGA".into());
        let mut provider = JsonProvider::new();
        provider.add_transcript(default);
        provider.add_transcript_on_build("GRCh38", selected);
        provider.add_genomic_sequence("NC_000001.11", "ACGTACGA");
        let generic_reads = Arc::new(Mutex::new(Vec::new()));
        state.reference = Some(Arc::new(SourceBindingProvider {
            inner: provider,
            generic_reads: generic_reads.clone(),
            bare_source: None,
            lookup_error: None,
        }));
        let mut failures = Vec::new();
        for axis in ["c", "n"] {
            for (edit, expected) in [
                ("delGA", Some((2, "CGT", "C"))),
                ("delGT", None),
                ("dupGA", None),
                ("dupGT", None),
                ("dup", None),
            ] {
                generic_reads.lock().unwrap().clear();
                let input = format!("NM_SOURCE.1:{axis}.3_4{edit}");
                let response = convert(&state, &input).await;
                let correct = match expected {
                    Some(expected) => {
                        response.error.is_none()
                            && response.vcf.as_ref().is_some_and(|record| {
                                (record.pos, record.ref_allele.as_str(), record.alt.as_str())
                                    == expected
                            })
                    }
                    None => response.vcf.is_none() && response.error.is_some(),
                };
                if !correct || !generic_reads.lock().unwrap().is_empty() {
                    failures.push(format!(
                        "{input}: {response:?}; generic={:?}",
                        generic_reads.lock().unwrap()
                    ));
                }
            }
        }
        assert!(failures.is_empty(), "unbound source reads: {failures:?}");
    }

    #[tokio::test]
    async fn an_unversioned_source_reads_the_mapper_selected_version() {
        let baseline = source_axis_state(Strand::Plus, false, true);
        let mut first = (*baseline
            .reference
            .unwrap()
            .get_transcript("NM_SOURCE.1")
            .unwrap())
        .clone();
        first.sequence = Some("ACGTACGA".into());
        let mut second = first.clone();
        second.id = "NM_SOURCE.2".into();
        second.sequence = Some("ACGAACGA".into());
        second.cds_start = Some(2);
        let mapper = Arc::new(CdotMapper::from_transcripts_with_build(
            [&first, &second],
            "GRCh38",
        ));
        // The mapper selects `.2`, whichever version the provider would give
        // for the versionless ID.
        for bare_source in ["NM_SOURCE.1", "NM_SOURCE.2"] {
            for reverse_insertion in [false, true] {
                let mut provider = JsonProvider::new();
                for tx in if reverse_insertion {
                    [&second, &first]
                } else {
                    [&first, &second]
                } {
                    provider.add_transcript(tx.clone());
                }
                provider.add_genomic_sequence("NC_000001.11", "ACGTACGA");
                let generic_reads = Arc::new(Mutex::new(Vec::new()));
                let mut state = state(false, false);
                state.cdot = Some(mapper.clone());
                state.reference = Some(Arc::new(SourceBindingProvider {
                    inner: provider,
                    generic_reads: generic_reads.clone(),
                    bare_source: Some(bare_source),
                    lookup_error: None,
                }));
                for (input, accepted) in [
                    ("NM_SOURCE:c.2_3delGA", true),
                    ("NM_SOURCE:n.3_4delGA", true),
                    ("NM_SOURCE:c.2_3delCG", false),
                    ("NM_SOURCE:n.3_4delGT", false),
                    ("NM_SOURCE.2:c.2_3delGA", true),
                    ("NM_SOURCE.2:n.3_4delGA", true),
                ] {
                    generic_reads.lock().unwrap().clear();
                    let response = convert(&state, input).await;
                    assert_eq!(
                        response.error.is_none(),
                        accepted,
                        "bare={bare_source} {input}: {response:?}"
                    );
                    if accepted {
                        let record = response.vcf.unwrap();
                        assert_eq!(
                            (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                            (2, "CGT", "C")
                        );
                    } else {
                        assert!(response.vcf.is_none(), "{response:?}");
                    }
                    assert!(
                        generic_reads.lock().unwrap().is_empty(),
                        "generic source read escaped binding"
                    );
                }
            }
        }
    }

    /// cdot holds only `.1` and the provider also holds a newer `.2`, which it
    /// returns for the versionless ID. A versionless request must read `.1`, the
    /// version its coordinates were mapped with; `.2` has two more leading bases.
    #[tokio::test]
    async fn an_unversioned_request_reads_the_cdot_version_not_a_newer_provider_version() {
        let baseline = source_axis_state(Strand::Plus, false, true);
        let first = (*baseline
            .reference
            .as_ref()
            .unwrap()
            .get_transcript("NM_SOURCE.1")
            .unwrap())
        .clone();
        let mut second = first.clone();
        second.id = "NM_SOURCE.2".into();
        second.sequence = Some("TTACGAAC".into());
        let state_with = |sources: &[&Transcript]| {
            let mut provider = JsonProvider::new();
            for tx in sources {
                provider.add_transcript((*tx).clone());
            }
            provider.add_genomic_sequence("NC_000001.11", "ACGTACGA");
            let reads = Arc::new(Mutex::new(Vec::new()));
            let mut state = state(false, false);
            state.cdot = baseline.cdot.clone();
            state.reference = Some(Arc::new(SourceBindingProvider {
                inner: provider,
                generic_reads: reads.clone(),
                bare_source: Some("NM_SOURCE.2"),
                lookup_error: None,
            }));
            (state, reads)
        };
        let (both, reads) = state_with(&[&first, &second]);
        for axis in ["c", "n"] {
            for (edit, accepted) in [
                ("2C>G", true),
                // `.2` has `T` there.
                ("2T>G", false),
                ("3_4delGA", true),
                ("3_4delAC", false),
                ("5_6insT", true),
            ] {
                reads.lock().unwrap().clear();
                let bare = convert(&both, &format!("NM_SOURCE:{axis}.{edit}")).await;
                assert_eq!(bare.vcf.is_some(), accepted, "{axis}.{edit}: {bare:?}");
                let bare_reads = reads.lock().unwrap().clone();
                assert!(
                    bare_reads.iter().all(|id| id == "NM_SOURCE.1"),
                    "{axis}.{edit} read {bare_reads:?}"
                );
                if edit.contains("ins") {
                    assert!(!bare_reads.is_empty(), "{axis}.{edit} read no source bases");
                }
                let pinned = convert(&both, &format!("NM_SOURCE.1:{axis}.{edit}")).await;
                let allele = |response: &HgvsToVcfResponse| {
                    response
                        .vcf
                        .as_ref()
                        .map(|record| (record.pos, record.ref_allele.clone(), record.alt.clone()))
                };
                assert_eq!(allele(&bare), allele(&pinned), "{axis}.{edit}");
                assert_eq!(bare.error, pinned.error, "{axis}.{edit}");
            }
        }
        // Without `.1` the provider cannot supply the mapped version, so its
        // `.2` must not stand in for it; nor may cdot's `.1` for an explicit
        // `.2`.
        let (newer_only, _) = state_with(&[&second]);
        for axis in ["c", "n"] {
            for edit in ["2C>G", "2T>G", "3_4delGA", "3_4delAC", "5_6insT"] {
                for id in ["NM_SOURCE", "NM_SOURCE.1", "NM_SOURCE.3"] {
                    let response = convert(&newer_only, &format!("{id}:{axis}.{edit}")).await;
                    assert!(
                        response.vcf.is_none() && response.error.is_some(),
                        "{id}:{axis}.{edit}: {response:?}"
                    );
                }
            }
        }
    }

    /// The same for a custom accession, which the grammar reads only up to the
    /// `:` that delimits it, so its selected key needs that delimiter to parse.
    #[tokio::test]
    async fn an_unversioned_custom_accession_reads_the_cdot_version() {
        let baseline = source_axis_state(Strand::Plus, false, true);
        let mut first = (*baseline
            .reference
            .as_ref()
            .unwrap()
            .get_transcript("NM_SOURCE.1")
            .unwrap())
        .clone();
        first.id = "MYTX.1".into();
        let mut second = first.clone();
        second.id = "MYTX.2".into();
        second.sequence = Some("TTACGAAC".into());
        let mut provider = JsonProvider::new();
        provider.add_transcript(first.clone());
        provider.add_transcript(second);
        provider.add_genomic_sequence("NC_000001.11", "ACGTACGA");
        let reads = Arc::new(Mutex::new(Vec::new()));
        let mut state = state(false, false);
        state.cdot = Some(Arc::new(CdotMapper::from_transcripts_with_build(
            [&first],
            "GRCh38",
        )));
        state.reference = Some(Arc::new(SourceBindingProvider {
            inner: provider,
            generic_reads: reads.clone(),
            bare_source: Some("MYTX.2"),
            lookup_error: None,
        }));
        for axis in ["c", "n"] {
            for (edit, accepted) in [
                ("2C>G", true),
                ("2T>G", false),
                ("3_4delGA", true),
                ("3_4delAC", false),
                ("5_6insT", true),
            ] {
                reads.lock().unwrap().clear();
                let bare = convert(&state, &format!("MYTX:{axis}.{edit}")).await;
                assert_eq!(bare.vcf.is_some(), accepted, "{axis}.{edit}: {bare:?}");
                let bare_reads = reads.lock().unwrap().clone();
                assert!(
                    bare_reads.iter().all(|id| id == "MYTX.1"),
                    "{axis}.{edit} read {bare_reads:?}"
                );
                let pinned = convert(&state, &format!("MYTX.1:{axis}.{edit}")).await;
                let allele = |response: &HgvsToVcfResponse| {
                    response
                        .vcf
                        .as_ref()
                        .map(|record| (record.pos, record.ref_allele.clone(), record.alt.clone()))
                };
                assert_eq!(allele(&bare), allele(&pinned), "{axis}.{edit}");
            }
        }
    }

    /// A flat cdot row that does not name its build is loaded under the
    /// reader's, so nothing shows that its exons are on GRCh38. Its `chr1` must
    /// not be read as the GRCh38 contig, for any edit; an exact `NC_` contig, or
    /// a row that names its build, places it.
    #[tokio::test]
    async fn a_cdot_row_of_unestablished_build_is_not_placed_by_a_chromosome_name() {
        for (contig, build, placed) in [
            ("chr1", None, false),
            ("1", None, false),
            ("NC_000001.11", None, true),
            ("chr1", Some("GRCh38"), true),
        ] {
            let mut row = serde_json::json!({
                "contig": contig, "strand": "+", "exons": [[1, 9, 0, 8]],
                "cds_start": 0, "cds_end": 8
            });
            if let Some(build) = build {
                row["genome_build"] = build.into();
            }
            let json = serde_json::json!({ "transcripts": { "NM_SOURCE.1": row } }).to_string();
            let mut state = source_axis_state(Strand::Plus, false, false);
            state.cdot = Some(Arc::new(
                CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap(),
            ));
            for input in [
                "NM_SOURCE.1:n.5_6insT",
                "NM_SOURCE.1:n.3_4del",
                "NM_SOURCE.1:n.2C>G",
                "NM_SOURCE:n.5_6insT",
                "NC_000001.11(NM_SOURCE.1):n.5_6insT",
            ] {
                let response = convert(&state, input).await;
                assert_eq!(
                    response.vcf.is_some(),
                    placed,
                    "{contig} {build:?} {input}: {response:?}"
                );
                if !placed {
                    let error = response.error.unwrap();
                    assert!(error.contains("not established"), "{input}: {error}");
                }
            }
        }
    }

    /// A deferred Ensembl row naming GRCh37 places a GRCh37 request on a GRCh38
    /// mapper, at its exact version only. The provider's own record of the
    /// transcript is on GRCh38, so only the cdot row can place it.
    #[tokio::test]
    async fn a_deferred_ensembl_row_naming_the_requested_build_is_used() {
        let dir = tempfile::tempdir().unwrap();
        let ensembl = dir.path().join("ensembl.json");
        std::fs::write(
            &ensembl,
            serde_json::json!({ "transcripts": { "ENST00000000001.1": {
                "contig": "chr1", "strand": "+", "exons": [[1, 9, 0, 8]],
                "genome_build": "GRCh37"
            }}})
            .to_string(),
        )
        .unwrap();
        let mut mapper =
            CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), "GRCh38")
                .unwrap();
        mapper.defer_ensembl_primary_merge(ensembl);
        let mut provider = JsonProvider::new();
        provider.add_transcript(Transcript::new(
            "ENST00000000001.1".into(),
            None,
            Strand::Plus,
            Some("ACGTACGA".into()),
            None,
            None,
            vec![Exon::with_genomic(1, 1, 8, 1, 8)],
            Some("chr1".into()),
            Some(1),
            Some(8),
            ReferenceBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        ));
        provider.add_genomic_sequence("NC_000001.10", "ACGTACGA");
        provider.add_genomic_sequence("NC_000001.11", "ACGTACGA");
        let mut state = state(false, false);
        state.cdot = Some(Arc::new(mapper));
        state.reference = Some(Arc::new(provider));
        for (id, placed) in [
            ("ENST00000000001.1", true),
            ("ENST00000000001", true),
            ("ENST00000000001.2", false),
        ] {
            let response = hgvs_to_vcf(
                State(state.clone()),
                Json(HgvsToVcfRequest {
                    hgvs: format!("{id}:n.5_6insT"),
                    build: GenomeBuild::GRCh37,
                }),
            )
            .await
            .unwrap()
            .0;
            assert_eq!(response.vcf.is_some(), placed, "{id}: {response:?}");
        }
    }

    #[tokio::test]
    async fn source_binding_refuses_wrong_build_frame_missing_bases_and_metadata_errors() {
        let baseline = source_axis_state(Strand::Plus, false, true);
        let selected = (*baseline
            .reference
            .as_ref()
            .unwrap()
            .get_transcript("NM_SOURCE.1")
            .unwrap())
        .clone();
        let mut failures = Vec::new();
        for mode in [
            "build",
            "cds",
            "strand",
            "missing",
            "short",
            "lookup-io",
            "utf8",
            "utf8-boundary",
            "non-nucleotide",
            "utf8-outside",
            "non-nucleotide-outside",
        ] {
            let mut source = selected.clone();
            match mode {
                "build" => source.genome_build = ReferenceBuild::GRCh37,
                "cds" => source.cds_start = Some(2),
                "strand" => source.strand = Strand::Minus,
                "missing" => source.sequence = None,
                "short" => source.sequence = Some("G".into()),
                "utf8" => source.sequence = Some("AC\u{e9}ACGA".into()),
                "utf8-boundary" => source.sequence = Some("A\u{e9}AACGA".into()),
                "non-nucleotide" => source.sequence = Some("AC\0AACGA".into()),
                "utf8-outside" => source.sequence = Some("ACGA\u{e9}GA".into()),
                "non-nucleotide-outside" => source.sequence = Some("ACGA\0CGA".into()),
                _ => {}
            }
            let mut provider = JsonProvider::new();
            provider.add_transcript(source.clone());
            provider.add_transcript_on_build("GRCh38", source);
            provider.add_genomic_sequence("NC_000001.11", "ACGTACGA");
            let generic_reads = Arc::new(Mutex::new(Vec::new()));
            let lookup_attempts = Arc::new(std::sync::atomic::AtomicUsize::new(0));
            let mut state = state(false, false);
            state.cdot = baseline.cdot.clone();
            state.reference = Some(Arc::new(SourceBindingProvider {
                inner: provider,
                generic_reads: generic_reads.clone(),
                bare_source: None,
                lookup_error: (mode == "lookup-io").then(|| lookup_attempts.clone()),
            }));
            for axis in ["c", "n"] {
                for (interval, edit) in [
                    ("3_4", "del"),
                    ("3_4", "delGA"),
                    ("3_4", "delAA"),
                    ("3_4", "dup"),
                    ("3_4", "del2"),
                    ("3_4", "delGAinsAA"),
                    ("3_4", "del2insAA"),
                    ("3_4", "GA>AA"),
                    ("3_4", "invGA"),
                    ("3_4", "inv2"),
                    ("4", "A>G"),
                ] {
                    let input = format!("NM_SOURCE.1:{axis}.{interval}{edit}");
                    let response = convert(&state, &input).await;
                    if response.vcf.is_some()
                        || response.error.is_none()
                        || !generic_reads.lock().unwrap().is_empty()
                    {
                        failures.push(format!(
                            "{mode} {input}: {response:?}; generic={:?}",
                            generic_reads.lock().unwrap()
                        ));
                    }
                    assert!(!response
                        .error
                        .as_deref()
                        .unwrap_or_default()
                        .contains("lookup.fa"));
                }
            }
            if mode == "lookup-io" {
                assert!(
                    lookup_attempts.load(std::sync::atomic::Ordering::Relaxed) > 0,
                    "metadata Io control never attempted a lookup"
                );
            }
        }
        assert!(failures.is_empty(), "source binding failures: {failures:?}");
    }

    #[tokio::test]
    async fn modeled_cigar_source_binding_rejects_unvisited_invalid_bytes() {
        let baseline = source_axis_state(Strand::Plus, false, true);
        let selected = (*baseline
            .reference
            .unwrap()
            .get_transcript("NM_SOURCE.1")
            .unwrap())
        .clone();
        let json = serde_json::json!({"transcripts":{"NM_SOURCE.1":{
            "start_codon":0,"stop_codon":8,"genome_builds":{
                "GRCh38":{"contig":"NC_000001.11","strand":"+","exons":[[0,8,1,0,8,"M8"]]}
            }
        }}});
        let mapper = Arc::new(CdotMapper::from_reader(json.to_string().as_bytes()).unwrap());
        let mut failures = Vec::new();
        for (sequence, accepted) in [
            ("ACGAACGA", true),
            ("ACGA\0CGA", false),
            ("ACGA\u{e9}GA", false),
        ] {
            let mut source = selected.clone();
            source.sequence = Some(sequence.into());
            let mut provider = JsonProvider::new();
            provider.add_transcript(source);
            provider.add_genomic_sequence("NC_000001.11", "ACGAACGA");
            let generic_reads = Arc::new(Mutex::new(Vec::new()));
            let mut state = state(false, false);
            state.cdot = Some(mapper.clone());
            state.reference = Some(Arc::new(SourceBindingProvider {
                inner: provider,
                generic_reads: generic_reads.clone(),
                bare_source: None,
                lookup_error: None,
            }));
            for axis in ["c", "n"] {
                for (edit, expected) in [
                    ("del", (2, "CGA", "C")),
                    ("delGA", (2, "CGA", "C")),
                    ("del2", (2, "CGA", "C")),
                    ("delGAinsTT", (3, "GA", "TT")),
                    ("del2insTT", (3, "GA", "TT")),
                    ("GA>TT", (3, "GA", "TT")),
                    ("invGA", (3, "GA", "TC")),
                    ("inv2", (3, "GA", "TC")),
                    ("dupGA", (4, "A", "AGA")),
                    ("dup", (4, "A", "AGA")),
                ] {
                    let input = format!("NM_SOURCE.1:{axis}.3_4{edit}");
                    let response = convert(&state, &input).await;
                    let correct = if accepted {
                        response.error.is_none()
                            && response.vcf.as_ref().is_some_and(|record| {
                                (record.pos, record.ref_allele.as_str(), record.alt.as_str())
                                    == expected
                            })
                    } else {
                        response.vcf.is_none() && response.error.is_some()
                    };
                    if !correct {
                        failures.push(format!("source={sequence:?} {input}: {response:?}"));
                    }
                    assert!(
                        generic_reads.lock().unwrap().is_empty(),
                        "bound source used generic lookup"
                    );
                }
            }
        }
        assert!(
            failures.is_empty(),
            "modeled-CIGAR source failures: {failures:?}"
        );
    }

    #[tokio::test]
    async fn source_binding_rejects_invalid_bytes_before_the_accessed_exon() {
        let baseline = source_axis_state(Strand::Plus, true, true);
        let selected = (*baseline
            .reference
            .as_ref()
            .unwrap()
            .get_transcript("NM_SOURCE.1")
            .unwrap())
        .clone();
        // The second exon maps tx 5..8 to g.9..12; tx 5..6 and g.9..10
        // both contain AC, whose nonpalindromic inversion is GT.
        assert_eq!(selected.sequence.as_deref().unwrap().get(4..6), Some("AC"));
        assert_eq!(
            (
                selected.exons[1].start,
                selected.exons[1].end,
                selected.exons[1].genomic_start,
                selected.exons[1].genomic_end
            ),
            (5, 8, Some(9), Some(12))
        );
        assert_eq!(
            baseline
                .reference
                .as_ref()
                .unwrap()
                .get_genomic_sequence_exact("NC_000001.11", 8, 10)
                .unwrap(),
            "AC"
        );
        let mut failures = Vec::new();
        for (sequence, accepted) in [
            ("ACGTACGA", true),
            ("A\u{e9}TACGA", false),
            ("AC\0TACGA", false),
        ] {
            let mut source = selected.clone();
            source.sequence = Some(sequence.into());
            let mut provider = JsonProvider::new();
            provider.add_transcript(source);
            provider.add_genomic_sequence("NC_000001.11", "ACGTTTTTACGA");
            let generic_reads = Arc::new(Mutex::new(Vec::new()));
            let mut state = state(false, false);
            state.cdot = baseline.cdot.clone();
            state.reference = Some(Arc::new(SourceBindingProvider {
                inner: provider,
                generic_reads: generic_reads.clone(),
                bare_source: None,
                lookup_error: None,
            }));
            for axis in ["c", "n"] {
                for (interval, edit, expected) in [
                    ("6", "del", (9, "AC", "A")),
                    ("6", "delC", (9, "AC", "A")),
                    ("6", "del1", (9, "AC", "A")),
                    ("6", "delCinsG", (10, "C", "G")),
                    ("6", "C>G", (10, "C", "G")),
                    ("5_6", "inv", (9, "AC", "GT")),
                    ("5_6", "invAC", (9, "AC", "GT")),
                    ("5_6", "inv2", (9, "AC", "GT")),
                    ("6", "dupC", (10, "C", "CC")),
                    ("6", "dup", (10, "C", "CC")),
                ] {
                    let input = format!("NM_SOURCE.1:{axis}.{interval}{edit}");
                    let response = convert(&state, &input).await;
                    let correct = if accepted {
                        response.error.is_none()
                            && response.vcf.as_ref().is_some_and(|record| {
                                (record.pos, record.ref_allele.as_str(), record.alt.as_str())
                                    == expected
                            })
                    } else {
                        response.vcf.is_none() && response.error.is_some()
                    };
                    if !correct {
                        failures.push(format!("source={sequence:?} {input}: {response:?}"));
                    }
                    assert!(
                        generic_reads.lock().unwrap().is_empty(),
                        "bound source used generic lookup"
                    );
                }
            }
        }
        assert!(
            failures.is_empty(),
            "unvisited-exon source failures: {failures:?}"
        );
    }

    /// A non-substitution is described on the transcript over its whole
    /// interval, on the transcript's strand, never as a point edit at POS.
    #[tokio::test]
    async fn forward_non_substitutions_do_not_emit_point_transcript_edits() {
        // The fixture transcripts name no protein, so every `p.` is declined
        // with its reason, never written as a bare position (`p.2`).
        const NO_PROTEIN: &str =
            "Protein prediction unavailable: an authoritative protein accession is unavailable";
        let state = state(true, true);
        for (transcript, transcript_edits) in [
            (
                "NM_PLUS.1",
                ["c.-2_-1del", "c.-2_-1delinsT", "c.6del", "c.6_7insAG"],
            ),
            (
                "NM_MINUS.1",
                ["c.*3_*4del", "c.*3_*4delinsA", "c.15del", "c.14_15insCT"],
            ),
        ] {
            for ((pos, reference, alternative, genomic), c) in [
                (1, "ACG", "G", "1_2del"),
                (1, "AC", "T", "1_2delinsT"),
                (7, "CA", "C", "8del"),
                (8, "A", "AAG", "8_9insAG"),
            ]
            .into_iter()
            .zip(transcript_edits)
            {
                let response = vcf_to_hgvs(
                    State(state.clone()),
                    Json(VcfToHgvsRequest {
                        chrom: "chr1".into(),
                        pos,
                        ref_allele: reference.into(),
                        alt: alternative.into(),
                        build: GenomeBuild::GRCh38,
                        transcript: Some(transcript.into()),
                    }),
                )
                .await
                .unwrap()
                .0;
                assert_eq!(
                    response.hgvs_g,
                    Some(format!("NC_000001.11:g.{genomic}")),
                    "{response:?}"
                );
                assert_eq!(
                    (response.hgvs_c.as_deref(), response.hgvs_p.as_deref()),
                    (Some(format!("{transcript}:{c}").as_str()), None),
                    "{response:?}"
                );
                assert_eq!(response.error.as_deref(), Some(NO_PROTEIN), "{response:?}");
            }
        }
        let substitution = vcf_to_hgvs(
            State(state),
            Json(VcfToHgvsRequest {
                chrom: "chr1".into(),
                pos: 8,
                ref_allele: "A".into(),
                alt: "G".into(),
                build: GenomeBuild::GRCh38,
                transcript: Some("NM_PLUS.1".into()),
            }),
        )
        .await
        .unwrap()
        .0;
        assert!(substitution.hgvs_c.is_some(), "{substitution:?}");
        assert!(substitution.hgvs_p.is_none(), "{substitution:?}");
        assert_eq!(
            substitution.error.as_deref(),
            Some(NO_PROTEIN),
            "{substitution:?}"
        );
    }

    mod source_frame_followup {
        use super::*;

        fn check_response(
            failures: &mut Vec<String>,
            context: &str,
            response: HgvsToVcfResponse,
            expected: Option<(u64, &str, &str)>,
        ) {
            let correct = match expected {
                Some(expected) => {
                    response.error.is_none()
                        && response.vcf.as_ref().is_some_and(|record| {
                            record.chrom == "chr1"
                                && record.build == "GRCh38"
                                && (record.pos, record.ref_allele.as_str(), record.alt.as_str())
                                    == expected
                        })
                }
                None => response.vcf.is_none() && response.error.is_some(),
            };
            if !correct {
                failures.push(format!("{context}: expected={expected:?}, {response:?}"));
            }
        }

        async fn check_bound(
            failures: &mut Vec<String>,
            state: &AppState,
            reads: &Mutex<Vec<String>>,
            input: &str,
            expected: Option<(u64, &str, &str)>,
        ) {
            reads.lock().unwrap().clear();
            let response = convert(state, input).await;
            check_response(failures, input, response, expected);
            if !reads.lock().unwrap().is_empty() {
                failures.push(format!(
                    "{input}: generic reads={:?}",
                    reads.lock().unwrap()
                ));
            }
        }

        fn observed_source_state(
            strand: Strand,
            spliced: bool,
            separate_mapper: bool,
            equivalent: bool,
        ) -> (AppState, Arc<Mutex<Vec<String>>>) {
            let mut state = source_axis_state(strand, spliced, separate_mapper);
            let mut selected = (*state
                .reference
                .as_ref()
                .unwrap()
                .get_transcript("NM_SOURCE.1")
                .unwrap())
            .clone();
            let genome = if spliced { "ACGTTTTTACGA" } else { "ACGTACGA" };
            let genomic_orientation = if strand == Strand::Plus {
                genome.to_string()
            } else {
                ferro_hgvs::sequence::reverse_complement(genome)
            };
            if equivalent {
                assert!(!spliced, "equivalent fixture must not include an intron");
                selected.sequence = Some(genomic_orientation.clone());
            }
            let mut default = selected.clone();
            default.sequence = Some(genomic_orientation);
            let mut provider = JsonProvider::new();
            provider.add_transcript(default);
            provider.add_transcript_on_build("GRCh38", selected);
            provider.add_genomic_sequence("NC_000001.11", genome);
            let generic_reads = Arc::new(Mutex::new(Vec::new()));
            state.reference = Some(Arc::new(SourceBindingProvider {
                inner: provider,
                generic_reads: generic_reads.clone(),
                bare_source: None,
                lookup_error: None,
            }));
            (state, generic_reads)
        }

        #[tokio::test]
        async fn counted_exonic_deletion_realigns_from_build_selected_source() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, expected) in [
                    (Strand::Plus, (6, "CG", "C")),
                    (Strand::Minus, (6, "CT", "C")),
                ] {
                    for mode in ["bound", "missing", "short"] {
                        let (state, reads) =
                            suffix_free_deletion_state(strand, mode, separate_mapper);
                        for axis in ["c", "n"] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_GAP.1:{axis}.5del1"),
                                (mode == "bound").then_some(expected),
                            )
                            .await;
                        }
                    }
                }
            }
            assert!(failures.is_empty(), "counted source binding: {failures:#?}");
        }

        #[tokio::test]
        async fn counted_spliced_deletion_validates_and_consumes_source_length() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, expected) in [
                    (Strand::Plus, (1, "ACGTTTTTAC", "A")),
                    (Strand::Minus, (2, "CGTTTTTACG", "C")),
                ] {
                    let (state, reads) =
                        observed_source_state(strand, true, separate_mapper, false);
                    for axis in ["c", "n"] {
                        for (count, accepted) in [(5, true), (9, false)] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_SOURCE.1:{axis}.2_6del{count}"),
                                accepted.then_some(expected),
                            )
                            .await;
                        }
                    }
                }
            }
            assert!(
                failures.is_empty(),
                "source versus target counts: {failures:#?}"
            );
        }

        #[tokio::test]
        async fn bare_transcript_delins_validates_each_source_reference_claim() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, interval, source, target, inserted) in [
                    (Strand::Plus, "3_4", "GA", "GT", "AA"),
                    (Strand::Minus, "5_6", "TC", "AC", "TT"),
                ] {
                    let (state, reads) =
                        observed_source_state(strand, false, separate_mapper, false);
                    for axis in ["c", "n"] {
                        for (edit, accepted) in [
                            (format!("delins{inserted}"), true),
                            (format!("del{source}ins{inserted}"), true),
                            (format!("del{target}ins{inserted}"), false),
                            (format!("del2ins{inserted}"), true),
                            (format!("del3ins{inserted}"), false),
                            (format!("{source}>{inserted}"), true),
                            (format!("{target}>{inserted}"), false),
                        ] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_SOURCE.1:{axis}.{interval}{edit}"),
                                accepted.then_some((3, "GT", "AA")),
                            )
                            .await;
                        }
                    }
                }
            }
            assert!(failures.is_empty(), "delins source claims: {failures:#?}");
        }

        #[tokio::test]
        async fn spliced_delins_consumes_validated_source_claims_before_projection() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, inserted, target, expected) in [
                    (Strand::Plus, "AA", "CGTTTTTAC", (1, "ACGTTTTTAC", "AAA")),
                    (Strand::Minus, "TT", "CGTAAAAAC", (2, "CGTTTTTACG", "CAA")),
                ] {
                    let (state, reads) =
                        observed_source_state(strand, true, separate_mapper, false);
                    for axis in ["c", "n"] {
                        for (edit, accepted) in [
                            (format!("delins{inserted}"), true),
                            (format!("delCGTACins{inserted}"), true),
                            (format!("del{target}ins{inserted}"), false),
                            (format!("del5ins{inserted}"), true),
                            (format!("del9ins{inserted}"), false),
                            (format!("CGTAC>{inserted}"), true),
                            (format!("{target}>{inserted}"), false),
                        ] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_SOURCE.1:{axis}.2_6{edit}"),
                                accepted.then_some(expected),
                            )
                            .await;
                        }
                    }
                }
            }
            assert!(failures.is_empty(), "spliced delins claims: {failures:#?}");
        }

        #[tokio::test]
        async fn bare_transcript_inversion_requires_source_target_equivalence() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, interval, source, target) in [
                    (Strand::Plus, "3_4", "GA", "GT"),
                    (Strand::Minus, "5_6", "TC", "AC"),
                ] {
                    let (state, reads) =
                        observed_source_state(strand, false, separate_mapper, false);
                    for axis in ["c", "n"] {
                        for edit in [
                            "inv".to_string(),
                            format!("inv{source}"),
                            format!("inv{target}"),
                            "inv2".into(),
                            "inv3".into(),
                        ] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_SOURCE.1:{axis}.{interval}{edit}"),
                                None,
                            )
                            .await;
                        }
                    }
                    let (state, reads) =
                        observed_source_state(strand, true, separate_mapper, false);
                    for axis in ["c", "n"] {
                        for edit in ["inv", "invCGTAC", "inv5", "inv9"] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_SOURCE.1:{axis}.2_6{edit}"),
                                None,
                            )
                            .await;
                        }
                    }
                }
            }
            assert!(failures.is_empty(), "uncertified inversions: {failures:#?}");
        }

        #[tokio::test]
        async fn equivalent_inversion_validates_source_sequence_and_length() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, interval, source) in
                    [(Strand::Plus, "3_4", "GT"), (Strand::Minus, "5_6", "AC")]
                {
                    let (state, reads) =
                        observed_source_state(strand, false, separate_mapper, true);
                    for axis in ["c", "n"] {
                        for (edit, accepted) in [
                            ("inv".to_string(), true),
                            (format!("inv{source}"), true),
                            ("inv2".into(), true),
                            ("invAA".into(), false),
                            ("inv3".into(), false),
                        ] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_SOURCE.1:{axis}.{interval}{edit}"),
                                accepted.then_some((3, "GT", "AC")),
                            )
                            .await;
                        }
                    }
                }
            }
            assert!(
                failures.is_empty(),
                "equivalent inversion controls: {failures:#?}"
            );
        }

        #[tokio::test]
        async fn bare_substitution_validates_source_then_materializes_genomic_reference() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, position, source, target, alternative) in [
                    (Strand::Plus, 4, "A", "T", "G"),
                    (Strand::Minus, 5, "T", "A", "C"),
                ] {
                    let (state, reads) =
                        observed_source_state(strand, false, separate_mapper, false);
                    for axis in ["c", "n"] {
                        for (reference, accepted) in [(source, true), (target, false)] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_SOURCE.1:{axis}.{position}{reference}>{alternative}"),
                                accepted.then_some((4, "T", "G")),
                            )
                            .await;
                        }
                        check_bound(
                            &mut failures,
                            &state,
                            &reads,
                            &format!("NM_SOURCE.1:{axis}.{position}>{alternative}"),
                            Some((4, "T", "G")),
                        )
                        .await;
                        // The source edit changes a base, but materializing the
                        // genomic REF makes both oriented alleles T. A same-base
                        // source edit names no change, although materializing
                        // the genomic REF would make the alleles differ.
                        for edit in [
                            format!("{source}>{target}"),
                            format!(">{target}"),
                            format!("{source}>{source}"),
                        ] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_SOURCE.1:{axis}.{position}{edit}"),
                                None,
                            )
                            .await;
                        }
                    }
                }
            }
            assert!(
                failures.is_empty(),
                "substitution reference authority: {failures:#?}"
            );
        }

        #[tokio::test]
        async fn gapped_substitution_and_delins_keep_selected_source_bound() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, source, alternative, expected) in [
                    (Strand::Plus, "G", "T", (7, "G", "T")),
                    (Strand::Minus, "A", "G", (7, "T", "C")),
                ] {
                    let (state, reads) =
                        suffix_free_deletion_state(strand, "bound", separate_mapper);
                    for axis in ["c", "n"] {
                        for edit in [
                            format!("{source}>{alternative}"),
                            format!(">{alternative}"),
                            format!("delins{alternative}"),
                            format!("del{source}ins{alternative}"),
                        ] {
                            check_bound(
                                &mut failures,
                                &state,
                                &reads,
                                &format!("NM_GAP.1:{axis}.5{edit}"),
                                Some(expected),
                            )
                            .await;
                        }
                    }
                }
            }
            assert!(
                failures.is_empty(),
                "gapped source authority: {failures:#?}"
            );
        }

        #[tokio::test]
        async fn source_validated_substitution_declines_a_missing_target() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                let mut state = source_axis_state(Strand::Plus, false, separate_mapper);
                let selected = (*state
                    .reference
                    .as_ref()
                    .unwrap()
                    .get_transcript("NM_SOURCE.1")
                    .unwrap())
                .clone();
                let mut provider = JsonProvider::new();
                provider.add_transcript(selected.clone());
                provider.add_transcript_on_build("GRCh38", selected);
                let reads = Arc::new(Mutex::new(Vec::new()));
                state.reference = Some(Arc::new(SourceBindingProvider {
                    inner: provider,
                    generic_reads: reads.clone(),
                    bare_source: None,
                    lookup_error: None,
                }));
                for axis in ["c", "n"] {
                    // The authored REF matches the source, but the genome base
                    // it says nothing about is unavailable: declined.
                    for alternative in ["G", "T"] {
                        check_bound(
                            &mut failures,
                            &state,
                            &reads,
                            &format!("NM_SOURCE.1:{axis}.4A>{alternative}"),
                            None,
                        )
                        .await;
                    }
                    check_bound(
                        &mut failures,
                        &state,
                        &reads,
                        &format!("NM_SOURCE.1:{axis}.4T>G"),
                        None,
                    )
                    .await;
                    // No authored REF exists for this sibling, so unavailable
                    // exact target data must still refuse rather than invent REF.
                    check_bound(
                        &mut failures,
                        &state,
                        &reads,
                        &format!("NM_SOURCE.1:{axis}.4>G"),
                        None,
                    )
                    .await;
                }
            }
            assert!(
                failures.is_empty(),
                "optional target/source authority: {failures:#?}"
            );
        }

        #[tokio::test]
        async fn explicit_parent_claims_keep_genomic_authority() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (
                    strand,
                    interval,
                    source,
                    target,
                    inserted,
                    point,
                    source_base,
                    target_base,
                    alt,
                ) in [
                    (Strand::Plus, "3_4", "GA", "GT", "AA", 4, "A", "T", "G"),
                    (Strand::Minus, "5_6", "TC", "AC", "TT", 5, "T", "A", "C"),
                ] {
                    let state = source_axis_state(strand, false, separate_mapper);
                    for axis in ["c", "n"] {
                        for (edit, expected) in [
                            (
                                format!("{interval}del{target}ins{inserted}"),
                                Some((3, "GT", "AA")),
                            ),
                            (
                                format!("{interval}{target}>{inserted}"),
                                Some((3, "GT", "AA")),
                            ),
                            (format!("{interval}del{source}ins{inserted}"), None),
                            (format!("{interval}{source}>{inserted}"), None),
                            (format!("{interval}inv{target}"), Some((3, "GT", "AC"))),
                            (format!("{interval}inv{source}"), None),
                            (format!("{point}{target_base}>{alt}"), Some((4, "T", "G"))),
                            (format!("{point}{source_base}>{alt}"), None),
                            (format!("{point}>{alt}"), Some((4, "T", "G"))),
                            (format!("{point}>{target_base}"), None),
                        ] {
                            let input = format!("NC_000001.11(NM_SOURCE.1):{axis}.{edit}");
                            check_response(
                                &mut failures,
                                &input,
                                convert(&state, &input).await,
                                expected,
                            );
                        }
                    }
                    let state = source_axis_state(strand, true, separate_mapper);
                    let expected = if strand == Strand::Plus {
                        (1, "ACGTTTTTAC", "A")
                    } else {
                        (2, "CGTTTTTACG", "C")
                    };
                    for axis in ["c", "n"] {
                        for (count, accepted) in [(9, true), (5, false)] {
                            let input = format!("NC_000001.11(NM_SOURCE.1):{axis}.2_6del{count}");
                            check_response(
                                &mut failures,
                                &input,
                                convert(&state, &input).await,
                                accepted.then_some(expected),
                            );
                        }
                    }
                }
            }
            let state = source_axis_state(Strand::Plus, false, true);
            for (reference, accepted) in [("T", true), ("A", false)] {
                let input = format!("NC_000001.11:g.4{reference}>G");
                check_response(
                    &mut failures,
                    &input,
                    convert(&state, &input).await,
                    accepted.then_some((4, "T", "G")),
                );
            }
            for (edit, expected) in [
                ("4>T", None),
                ("4>G", Some((4, "T", "G"))),
                ("4=", Some((4, "T", "T"))),
                ("4delinsT", Some((4, "T", "T"))),
                ("3_4GT>AA", Some((3, "GT", "AA"))),
                ("4TA>GG", Some((4, "TA", "GG"))),
            ] {
                let input = format!("NC_000001.11:g.{edit}");
                check_response(
                    &mut failures,
                    &input,
                    convert(&state, &input).await,
                    expected,
                );
            }
            assert!(
                failures.is_empty(),
                "explicit/genomic authority: {failures:#?}"
            );
        }

        #[tokio::test]
        async fn custom_versioned_transcript_binding_accepts_c_and_n_deletions() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                let mut state = source_axis_state(Strand::Plus, false, false);
                let mut tx = (*state
                    .reference
                    .as_ref()
                    .unwrap()
                    .get_transcript("NM_SOURCE.1")
                    .unwrap())
                .clone();
                tx.id = "MYTX.1".into();
                tx.sequence = Some("ACGTACGA".into());
                let mut provider = JsonProvider::new();
                provider.add_transcript(tx.clone());
                provider.add_genomic_sequence("NC_000001.11", "ACGTACGA");
                state.cdot = separate_mapper
                    .then(|| Arc::new(CdotMapper::from_transcripts_with_build([&tx], "GRCh38")));
                let reads = Arc::new(Mutex::new(Vec::new()));
                state.reference = Some(Arc::new(SourceBindingProvider {
                    inner: provider,
                    generic_reads: reads.clone(),
                    bare_source: None,
                    lookup_error: None,
                }));
                for axis in ["c", "n"] {
                    for edit in ["3del", "3del1", "3delG"] {
                        check_bound(
                            &mut failures,
                            &state,
                            &reads,
                            &format!("MYTX.1:{axis}.{edit}"),
                            Some((2, "CG", "C")),
                        )
                        .await;
                    }
                }
            }
            assert!(
                failures.is_empty(),
                "custom transcript binding: {failures:#?}"
            );
        }

        #[tokio::test]
        async fn reference_mismatch_diagnostic_never_contains_provider_fields() {
            struct MismatchingProvider;
            impl ReferenceProvider for MismatchingProvider {
                fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
                    Err(FerroError::ReferenceNotFound { id: id.into() })
                }
                fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
                    panic!("exact conversion must not use generic reads")
                }
                fn get_genomic_sequence_exact(
                    &self,
                    _: &str,
                    _: u64,
                    _: u64,
                ) -> Result<String, FerroError> {
                    Err(FerroError::ReferenceMismatch {
                        location: "private reference directory/secret.fa".into(),
                        expected: "private expected payload".into(),
                        found: "private found payload".into(),
                    })
                }
            }
            let mut state = state(false, false);
            state.reference = Some(Arc::new(MismatchingProvider));
            for input in [
                "NC_000001.11:g.8T>G",
                "NC_000001.11:g.8_9delTTinsAA",
                "NC_000001.11:g.8_9invTT",
            ] {
                let response = convert(&state, input).await;
                assert!(response.vcf.is_none(), "{response:?}");
                assert_eq!(
                    response.error.as_deref(),
                    Some("Authored reference bases do not match the selected reference")
                );
            }
        }

        #[tokio::test]
        async fn intronic_claims_characterize_existing_genomic_route() {
            let mut failures = Vec::new();
            for separate_mapper in [false, true] {
                for (strand, base, inserted, position, deletion) in [
                    (Strand::Plus, "T", "G", 5, (4, "TT", "T")),
                    (Strand::Minus, "A", "C", 8, (7, "TT", "T")),
                ] {
                    let state = source_axis_state(strand, true, separate_mapper);
                    for axis in ["c", "n"] {
                        let inversion = if strand == Strand::Plus {
                            (5, "TT", "AA")
                        } else {
                            (7, "TT", "AA")
                        };
                        for (location, edit, expected) in [
                            ("4+1", "del".to_string(), deletion),
                            ("4+1", "del1".into(), deletion),
                            ("4+1", format!("delins{inserted}"), (position, "T", "G")),
                            (
                                "4+1",
                                format!("del{base}ins{inserted}"),
                                (position, "T", "G"),
                            ),
                            ("4+1_4+2", "inv".into(), inversion),
                            ("4+1_4+2", format!("inv{base}{base}"), inversion),
                            ("4+1_4+2", "inv2".into(), inversion),
                        ] {
                            let input = format!("NM_SOURCE.1:{axis}.{location}{edit}");
                            let response = hgvs_to_vcf(
                                State(state.clone()),
                                Json(HgvsToVcfRequest {
                                    hgvs: input.clone(),
                                    build: GenomeBuild::GRCh38,
                                }),
                            )
                            .await
                            .unwrap_or_else(|error| panic!("{input}: {error:?}"))
                            .0;
                            check_response(&mut failures, &input, response, Some(expected));
                        }
                    }
                }
            }
            assert!(
                failures.is_empty(),
                "intronic characterization: {failures:#?}"
            );
        }
    }

    #[tokio::test]
    async fn reverse_versioned_transcript_uses_provider_instead_of_cdot_sibling() {
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.10", GENOME);
        let tx = Transcript::new(
            "NM_PARENT.1".into(),
            None,
            Strand::Plus,
            Some(GENOME.into()),
            Some(1),
            Some(24),
            vec![Exon::with_genomic(1, 1, 24, 1, 24)],
            Some("chr1".into()),
            Some(1),
            Some(24),
            ReferenceBuild::GRCh37,
            ManeStatus::None,
            None,
            None,
        );
        provider.add_transcript(tx.clone());
        let mut sibling = tx.clone();
        sibling.id = "NM_PARENT.2".into();
        sibling.cds_start = Some(4);
        // Projection realignment needs the selected transcript's sequence too.
        provider.add_transcript(sibling.clone());
        // Bare build-aware selection must agree with the mapper, not HashMap order.
        provider.add_transcript_on_build("GRCh37", sibling.clone());
        let bare = ferro_hgvs::parse_hgvs("NC_000001.10(NM_PARENT):c.8G>T").unwrap();
        let selected = provider.get_transcript_for_variant(&bare).unwrap();
        assert_eq!(selected.id, "NM_PARENT.2");
        assert_eq!(selected.genome_build, ReferenceBuild::GRCh37);
        assert_eq!(selected.cds_start, Some(4));
        assert_eq!(selected.sequence.as_deref(), Some(GENOME));
        // Both records embed GENOME without alignment differences. CDS starts
        // at tx 1 for .1 and tx 4 for .2: c.8 maps to g.8 A versus g.11 G.
        assert_eq!(
            provider
                .get_genomic_sequence_exact("NC_000001.10", 7, 8)
                .unwrap(),
            "A"
        );
        assert_eq!(
            provider
                .get_genomic_sequence_exact("NC_000001.10", 10, 11)
                .unwrap(),
            "G"
        );
        let mut state = state(false, false);
        state.reference = Some(Arc::new(provider));
        state.cdot = Some(Arc::new(CdotMapper::from_transcripts_with_build(
            [&sibling],
            "GRCh37",
        )));
        for (id, position, reference, alternative) in [
            ("NM_PARENT.1", 8, "A", "G"),
            ("NM_PARENT.2", 11, "G", "T"),
            ("NM_PARENT", 11, "G", "T"),
        ] {
            let response = hgvs_to_vcf(
                State(state.clone()),
                Json(HgvsToVcfRequest {
                    hgvs: format!("{id}:c.8{reference}>{alternative}"),
                    build: GenomeBuild::GRCh37,
                }),
            )
            .await
            .unwrap()
            .0;
            assert!(response.error.is_none(), "{response:?}");
            let record = response.vcf.unwrap();
            assert_eq!(record.chrom, "chr1");
            assert_eq!(record.build, "GRCh37");
            assert_eq!(
                (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                (position, reference, alternative),
                "{id}"
            );
        }
        for id in ["NM_PARENT.2", "NM_PARENT"] {
            let response = hgvs_to_vcf(
                State(state.clone()),
                Json(HgvsToVcfRequest {
                    hgvs: format!("{id}:c.8A>G"),
                    build: GenomeBuild::GRCh37,
                }),
            )
            .await
            .unwrap()
            .0;
            assert!(response.vcf.is_none(), "{response:?}");
            assert!(response.error.is_some(), "{response:?}");
        }
    }

    #[tokio::test]
    async fn grch37_authored_substitution_does_not_hide_a_hard_exact_read_error() {
        struct BuildDiscriminatingReference(Arc<Mutex<Vec<String>>>);
        impl ReferenceProvider for BuildDiscriminatingReference {
            fn get_transcript(&self, _: &str) -> Result<Arc<Transcript>, FerroError> {
                unreachable!("genomic substitution fixture")
            }
            fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
                panic!("must not use generic sequence fallback")
            }
            fn get_genomic_sequence_exact(
                &self,
                accession: &str,
                start: u64,
                end: u64,
            ) -> Result<String, FerroError> {
                self.0.lock().unwrap().push(accession.into());
                match accession {
                    "NC_000001.10" => Err(FerroError::Io {
                        msg: "broken GRCh37 exact record".into(),
                    }),
                    "NC_000001.11" => Ok("A".repeat((end - start) as usize)),
                    _ => panic!("unexpected exact accession {accession}"),
                }
            }
        }
        let calls = Arc::new(Mutex::new(Vec::new()));
        let mut state = state(false, false);
        state.reference = Some(Arc::new(BuildDiscriminatingReference(calls.clone())));
        let response = hgvs_to_vcf(
            State(state),
            Json(HgvsToVcfRequest {
                hgvs: "NC_000001.10:g.8C>G".into(),
                build: GenomeBuild::GRCh37,
            }),
        )
        .await
        .unwrap()
        .0;
        assert!(response.vcf.is_none(), "{response:?}");
        assert!(response.error.is_some(), "{response:?}");
        assert_eq!(*calls.lock().unwrap(), ["NC_000001.10"]);
    }
}

mod gauntlet_round4 {
    use super::*;

    #[tokio::test]
    async fn chromosome_start_records_keep_their_span_through_the_forward_handler() {
        let state = state(true, false);
        let mut failures = Vec::new();
        for (input, expected, result_sequence) in [
            ("1delA", "1del", &GENOME[1..]),
            ("1_2delAC", "1_2del", &GENOME[2..]),
            ("1_2delinsT", "1_2delinsT", "TGTTGCACTGATCGANCGTACGA"),
        ] {
            let outgoing = convert(&state, &format!("NC_000001.11:g.{input}")).await;
            assert!(outgoing.error.is_none(), "{outgoing:?}");
            let record = outgoing.vcf.unwrap();
            let applied = format!("{}{}", record.alt, &GENOME[record.ref_allele.len()..]);
            assert_eq!(applied, result_sequence);
            let incoming = vcf_to_hgvs(
                State(state.clone()),
                Json(VcfToHgvsRequest {
                    chrom: record.chrom,
                    pos: record.pos,
                    ref_allele: record.ref_allele,
                    alt: record.alt,
                    build: GenomeBuild::GRCh38,
                    transcript: None,
                }),
            )
            .await
            .unwrap()
            .0;
            assert!(incoming.error.is_none(), "{incoming:?}");
            if incoming.hgvs_g != Some(format!("NC_000001.11:g.{expected}")) {
                failures.push(format!("{input}: {incoming:?}"));
            }
        }
        assert!(
            failures.is_empty(),
            "boundary record semantic failures: {failures:?}"
        );
    }

    #[tokio::test]
    async fn forward_versioned_transcripts_never_borrow_a_sibling_build_frame() {
        let json = serde_json::json!({"transcripts": {
            "NM_PARENT.1": {"start_codon":0,"stop_codon":12,"genome_builds": {
                "GRCh38":{"contig":"NC_000001.11","strand":"+","exons":[[0,12,1,0,12,"M12"]]}}},
            "NM_PARENT.2": {"start_codon":3,"stop_codon":12,"genome_builds": {
                "GRCh38":{"contig":"NC_000001.11","strand":"+","exons":[[0,12,1,0,12,"M12"]]},
                "GRCh37":{"contig":"NC_000001.10","strand":"+","exons":[[0,12,1,0,12,"M12"]]}}}
        }});
        for deferred in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let mut mapper = CdotMapper::from_reader(json.to_string().as_bytes()).unwrap();
            if deferred {
                let primary = serde_json::json!({"transcripts": {"NM_PARENT.1":json["transcripts"]["NM_PARENT.1"].clone()}});
                mapper = CdotMapper::from_reader(primary.to_string().as_bytes()).unwrap();
                let path = dir.path().join("secondary.json");
                std::fs::write(&path, json.to_string()).unwrap();
                mapper.defer_secondary_build("GRCh37", path);
            }
            let mut state = state(false, false);
            state.cdot = Some(Arc::new(mapper));
            for (id, build, expected) in [
                (
                    "NM_PARENT.1",
                    GenomeBuild::GRCh38,
                    Some("NM_PARENT.1:c.5A>G"),
                ),
                ("NM_PARENT.1", GenomeBuild::GRCh37, None),
                ("NM_PARENT.99", GenomeBuild::GRCh37, None),
                (
                    "NM_PARENT.2",
                    GenomeBuild::GRCh37,
                    Some("NM_PARENT.2:c.2A>G"),
                ),
                ("NM_PARENT", GenomeBuild::GRCh37, Some("NM_PARENT:c.2A>G")),
            ] {
                let response = vcf_to_hgvs(
                    State(state.clone()),
                    Json(VcfToHgvsRequest {
                        chrom: "chr1".into(),
                        pos: 5,
                        ref_allele: "A".into(),
                        alt: "G".into(),
                        build,
                        transcript: Some(id.into()),
                    }),
                )
                .await
                .unwrap()
                .0;
                assert_eq!(
                    response.hgvs_c.as_deref(),
                    expected,
                    "deferred={deferred}: {response:?}"
                );
                assert!(response.hgvs_p.is_none(), "{response:?}");
                // A found transcript lacks only its protein; a refused one says
                // why there is no `c.`.
                assert!(response.error.is_some(), "{response:?}");
                assert_eq!(
                    response.error.as_deref() == Some(NO_PROTEIN_SEQUENCE),
                    expected.is_some(),
                    "{response:?}"
                );
            }
        }
    }

    #[cfg(unix)]
    async fn secondary_build_executor_handshake(
        lookup: bool,
        timeout: std::time::Duration,
    ) -> (
        ferro_hgvs::service::types::VcfToHgvsResponse,
        Result<bool, String>,
    ) {
        use std::io::Write;
        use std::os::unix::fs::OpenOptionsExt;
        use std::time::{Duration, Instant};
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("secondary.json");
        assert!(std::process::Command::new("mkfifo")
            .arg(&path)
            .status()
            .unwrap()
            .success());
        let json = serde_json::json!({"transcripts":{"NM_BLOCK.1":{
        "start_codon":0,"stop_codon":12,"genome_builds":{
            "GRCh37":{"contig":"NC_000001.10","strand":"+","exons":[[0,12,1,0,12,"M12"]]}
        }}}})
        .to_string();
        let primary = json
            .replace("GRCh37", "GRCh38")
            .replace("NC_000001.10", "NC_000001.11");
        let mut mapper = CdotMapper::from_reader(primary.as_bytes()).unwrap();
        mapper.defer_secondary_build("GRCh37", path.clone());
        let mut state = state(false, false);
        state.cdot = Some(Arc::new(mapper));
        let (writer_ready, ready) = tokio::sync::oneshot::channel();
        let (release, released) = std::sync::mpsc::channel();
        let writer = std::thread::spawn(move || -> Result<bool, String> {
            let started = Instant::now();
            let mut file = loop {
                match std::fs::OpenOptions::new()
                    .write(true)
                    .custom_flags(libc::O_NONBLOCK)
                    .open(&path)
                {
                    Ok(file) => break file,
                    Err(error) if error.raw_os_error() == Some(libc::ENXIO) => {
                        if started.elapsed() >= timeout {
                            return Err("deferred source was not opened before the deadline".into());
                        }
                        std::thread::sleep(Duration::from_millis(2));
                    }
                    Err(error) => return Err(format!("could not open deferred source: {error}")),
                }
            };
            let _ = writer_ready.send(());
            let executor_progressed = released.recv_timeout(timeout).is_ok();
            // Nonblocking writes fail instead of leaving the test thread stuck.
            file.write_all(json.as_bytes())
                .map_err(|error| format!("could not write deferred source: {error}"))?;
            Ok(executor_progressed)
        });
        let request = vcf_to_hgvs(
            State(state),
            Json(VcfToHgvsRequest {
                chrom: "chr1".into(),
                pos: 5,
                ref_allele: "A".into(),
                alt: "G".into(),
                build: GenomeBuild::GRCh37,
                transcript: lookup.then(|| "NM_BLOCK.1".into()),
            }),
        );
        let progress = async {
            if matches!(tokio::time::timeout(timeout, ready).await, Ok(Ok(()))) {
                let _ = release.send(());
            }
        };
        let (response, ()) = tokio::join!(request, progress);
        // Join before inspecting any response assertion, including task errors.
        let writer_result = writer.join().expect("FIFO writer panicked");
        (response.unwrap().0, writer_result)
    }

    #[cfg(unix)]
    fn fifo_probe_runs_in_bounded_child(
        test: &str,
        timeout: std::time::Duration,
        expect_timeout: bool,
    ) -> bool {
        use std::process::{Command, Stdio};
        use std::time::{Duration, Instant};
        const CHILD: &str = "FERRO_SERVICE_FIFO_PROBE_CHILD";
        if std::env::var(CHILD).ok().as_deref() == Some(test) {
            println!("FIFO_CHILD_STARTED:{test}");
            return false;
        }
        let dir = tempfile::tempdir().unwrap();
        let output_path = dir.path().join("child-output.log");
        let output = std::fs::File::create(&output_path).unwrap();
        let mut child = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                &format!("issue_2342_service_hgvs_to_vcf::gauntlet_round4::{test}"),
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(CHILD, test)
            .stdout(Stdio::from(output.try_clone().unwrap()))
            .stderr(Stdio::from(output))
            .spawn()
            .unwrap();
        let started = Instant::now();
        let status = loop {
            match child.try_wait() {
                Ok(Some(status)) => break Some(status),
                Ok(None) if started.elapsed() < timeout => {
                    std::thread::sleep(Duration::from_millis(5));
                }
                result => {
                    // Killing the child also bounds a late reader's uncancellable
                    // blocking open and Tokio's wait for it during runtime teardown.
                    let _ = child.kill();
                    child.wait().expect("FIFO child must be reaped");
                    assert!(result.is_ok(), "could not wait for FIFO child: {result:?}");
                    break None;
                }
            }
        };
        let output = std::fs::read_to_string(output_path).unwrap();
        assert!(
            output.contains(&format!("FIFO_CHILD_STARTED:{test}")),
            "FIFO child did not execute the exact named test: {output}"
        );
        if expect_timeout {
            assert!(
                status.is_none(),
                "the unresponsive child unexpectedly exited: {output}"
            );
        } else {
            assert!(
                status.is_some_and(|status| status.success()),
                "FIFO child failed or exceeded its total deadline: {output}"
            );
            assert!(
                output.contains(&format!("FIFO_CHILD_ASSERTIONS_PASSED:{test}")),
                "FIFO child did not execute the required assertions: {output}"
            );
        }
        true
    }

    #[cfg(unix)]
    #[tokio::test(flavor = "current_thread")]
    async fn cold_secondary_build_loading_does_not_block_the_async_executor() {
        const TEST: &str = "cold_secondary_build_loading_does_not_block_the_async_executor";
        if fifo_probe_runs_in_bounded_child(TEST, std::time::Duration::from_secs(20), false) {
            return;
        }
        let (response, writer) =
            secondary_build_executor_handshake(true, std::time::Duration::from_secs(5)).await;
        assert_eq!(
            response.hgvs_c.as_deref(),
            Some("NM_BLOCK.1:c.5A>G"),
            "{response:?}"
        );
        assert!(
            writer.expect("deferred-source writer failed"),
            "the executor could not run while the secondary source was loading"
        );
        println!("FIFO_CHILD_ASSERTIONS_PASSED:{TEST}");
    }

    #[cfg(unix)]
    #[tokio::test(flavor = "current_thread")]
    async fn skipped_secondary_build_lookup_joins_the_writer_at_its_deadline() {
        const TEST: &str = "skipped_secondary_build_lookup_joins_the_writer_at_its_deadline";
        if fifo_probe_runs_in_bounded_child(TEST, std::time::Duration::from_secs(20), false) {
            return;
        }
        let (response, writer) =
            secondary_build_executor_handshake(false, std::time::Duration::from_millis(250)).await;
        assert!(response.error.is_none(), "{response:?}");
        assert!(response.hgvs_c.is_none(), "{response:?}");
        assert_eq!(
            writer.unwrap_err(),
            "deferred source was not opened before the deadline"
        );
        println!("FIFO_CHILD_ASSERTIONS_PASSED:{TEST}");
    }

    #[cfg(unix)]
    #[tokio::test(flavor = "current_thread")]
    async fn fifo_child_deadline_reaps_an_unresponsive_probe() {
        const TEST: &str = "fifo_child_deadline_reaps_an_unresponsive_probe";
        if fifo_probe_runs_in_bounded_child(TEST, std::time::Duration::from_secs(2), true) {
            return;
        }
        // Model an uncancellable FIFO open or blocking-pool runtime teardown.
        loop {
            std::thread::park();
        }
    }
}

#[tokio::test]
async fn projection_ignores_primary_build_alias_sequence() {
    for alias in [Some(GENOME), Some("ACGTATGCACTGATCGANCGTACG"), None] {
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.10", GENOME);
        if let Some(alias) = alias {
            provider.add_genomic_sequence("chr1", alias);
        }
        let mut transcripts = Vec::new();
        for (id, strand) in [("NM_PLUS.1", Strand::Plus), ("NM_MINUS.1", Strand::Minus)] {
            let sequence = if strand == Strand::Plus {
                GENOME.to_string()
            } else {
                ferro_hgvs::sequence::reverse_complement(GENOME)
            };
            let tx = Transcript::new(
                id.into(),
                None,
                strand,
                Some(sequence),
                Some(1),
                Some(24),
                vec![Exon::with_genomic(1, 1, 24, 1, 24)],
                Some("chr1".into()),
                Some(1),
                Some(24),
                ReferenceBuild::GRCh37,
                ManeStatus::None,
                None,
                None,
            );
            provider.add_transcript(tx.clone());
            transcripts.push(tx);
        }
        let mut state = state(false, false);
        state.cdot = Some(Arc::new(CdotMapper::from_transcripts_with_build(
            transcripts.iter(),
            "GRCh37",
        )));
        state.reference = Some(Arc::new(provider));
        for separate_mapper in [true, false] {
            if !separate_mapper {
                state.cdot = None;
            }
            for (input, expected) in [
                ("NM_PLUS.1:c.8A>G", (8, "A", "G")),
                ("NM_PLUS.1:n.8_9insAG", (8, "A", "AAG")),
                ("NM_MINUS.1:c.17T>C", (8, "A", "G")),
                ("NM_MINUS.1:n.16_17insCT", (8, "A", "AAG")),
            ] {
                let response = hgvs_to_vcf(
                    State(state.clone()),
                    Json(HgvsToVcfRequest {
                        hgvs: input.into(),
                        build: GenomeBuild::GRCh37,
                    }),
                )
                .await
                .unwrap()
                .0;
                assert!(
                    response.error.is_none(),
                    "alias={alias:?} {input}: {response:?}"
                );
                let record = response.vcf.unwrap();
                assert_eq!(
                    (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                    expected,
                    "alias={alias:?} mapper={separate_mapper} {input}"
                );
            }
        }
    }
}

#[tokio::test]
async fn projection_preserves_real_alignment_corrections_using_only_exact_genomic_reads() {
    use ferro_hgvs::data::cdot::CdotTranscript;
    use ferro_hgvs::FerroError;
    use std::sync::Mutex;

    struct ExactOnly {
        inner: JsonProvider,
        reads: Arc<Mutex<Vec<(u64, u64)>>>,
    }
    impl ReferenceProvider for ExactOnly {
        // The fixture records carry their own (deposited) sequences.
        fn has_deposited_transcript_sequence(&self, id: &str) -> bool {
            self.inner.has_deposited_transcript_sequence(id)
        }
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            self.inner.get_transcript(id)
        }
        fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
            assert_eq!(
                id, "NM_GAP.1",
                "generic genomic read escaped exact projection"
            );
            self.inner.get_sequence(id, start, end)
        }
        fn get_genomic_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
            panic!("permissive genomic read")
        }
        fn get_sequence_length(&self, _: &str) -> Result<u64, FerroError> {
            panic!("permissive length read")
        }
        fn get_genomic_sequence_exact(
            &self,
            id: &str,
            start: u64,
            end: u64,
        ) -> Result<String, FerroError> {
            assert_eq!(id, "NC_000001.11");
            self.reads.lock().unwrap().push((start, end));
            self.inner.get_genomic_sequence_exact(id, start, end)
        }
        // Deliberately leave has_genomic_data at its legacy false default.
    }
    for (strand, genome, expected, coding) in [
        (Strand::Plus, "CAATGCGCTAA", (6, "CG", "C"), true),
        (Strand::Minus, "ATGCGCTAACTT", (6, "CT", "C"), true),
        (Strand::Plus, "CAATGCGCTAA", (6, "CG", "C"), false),
        (Strand::Minus, "ATGCGCTAACTT", (6, "CT", "C"), false),
    ] {
        let tx_sequence = "ATGCGCTAACT";
        let sequence = if strand == Strand::Plus {
            tx_sequence.to_string()
        } else {
            ferro_hgvs::sequence::reverse_complement(tx_sequence)
        };
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.11", genome);
        provider.add_genomic_sequence("chr1", "T".repeat(genome.len()));
        provider.add_transcript(Transcript::new(
            "NM_GAP.1".into(),
            None,
            strand,
            Some(sequence),
            coding.then_some(1),
            coding.then_some(11),
            vec![Exon::with_genomic(1, 1, 11, 1, genome.len() as u64)],
            Some("chr1".into()),
            Some(1),
            Some(genome.len() as u64),
            ReferenceBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        ));
        let mut mapper =
            CdotMapper::from_transcripts_with_build(std::iter::empty::<&Transcript>(), "GRCh38");
        mapper.add_transcript(
            "NM_GAP.1".into(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: None,
                contig: "chr1".into(),
                strand,
                exons: vec![[1, genome.len() as u64 + 1, 0, 11]],
                cds_start: coding.then_some(0),
                cds_end: coding.then_some(11),
                gene_id: None,
                protein: None,
                exon_cigars: vec![],
            },
        );
        let reads = Arc::new(Mutex::new(Vec::new()));
        let mut state = state(false, false);
        state.cdot = Some(Arc::new(mapper));
        state.reference = Some(Arc::new(ExactOnly {
            inner: provider,
            reads: reads.clone(),
        }));
        let axes = if coding { &["c", "n"][..] } else { &["n"][..] };
        for axis in axes {
            let input = format!("NM_GAP.1:{axis}.5del");
            let response = convert(&state, &input).await;
            assert!(response.error.is_none(), "{input} {strand:?}: {response:?}");
            let record = response.vcf.unwrap();
            assert_eq!(
                (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                expected,
                "{input} {strand:?}"
            );
        }
        assert!(
            reads
                .lock()
                .unwrap()
                .iter()
                .filter(|&&(s, e)| s == 0 && e == genome.len() as u64)
                .count()
                == axes.len() * 2,
            "both endpoints must realign from exact bases"
        );
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ProjectionReadMode {
    Good,
    Io,
    Short,
    Missing,
    Absent,
}

fn realignment_failure_state(
    genomic: ProjectionReadMode,
    transcript: ProjectionReadMode,
) -> AppState {
    realignment_failure_state_with_reads(genomic, transcript).0
}

fn realignment_failure_state_with_reads(
    genomic: ProjectionReadMode,
    transcript: ProjectionReadMode,
) -> (AppState, Arc<std::sync::atomic::AtomicUsize>) {
    use ferro_hgvs::FerroError;
    struct Provider {
        inner: JsonProvider,
        genomic: ProjectionReadMode,
        transcript: ProjectionReadMode,
        generic_reads: Arc<std::sync::atomic::AtomicUsize>,
    }
    fn read(
        mode: ProjectionReadMode,
        full_exon: bool,
        result: Result<String, FerroError>,
    ) -> Result<String, FerroError> {
        if mode == ProjectionReadMode::Absent || (full_exon && mode == ProjectionReadMode::Missing)
        {
            return Err(FerroError::GenomicReferenceNotAvailable {
                contig: "private/reference.fa".into(),
                start: 0,
                end: 11,
            });
        }
        if full_exon {
            match mode {
                ProjectionReadMode::Io => {
                    return Err(FerroError::Io {
                        msg: "private/reference.fa: read failed".into(),
                    })
                }
                ProjectionReadMode::Short => return Ok("CAATGCGCTA".into()),
                _ => {}
            }
        }
        result
    }
    impl ReferenceProvider for Provider {
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            self.inner.get_transcript(id)
        }
        fn has_deposited_transcript_sequence(&self, id: &str) -> bool {
            self.inner.has_deposited_transcript_sequence(id)
        }
        fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
            assert_eq!(id, "NM_READFAIL.1");
            self.generic_reads
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            read(
                self.transcript,
                (start, end) == (0, 11),
                self.inner.get_sequence(id, start, end),
            )
            .map_err(|error| match error {
                FerroError::GenomicReferenceNotAvailable { .. } => {
                    FerroError::ReferenceNotFound { id: id.into() }
                }
                other => other,
            })
        }
        fn get_genomic_sequence_exact(
            &self,
            id: &str,
            start: u64,
            end: u64,
        ) -> Result<String, FerroError> {
            assert_eq!(id, "NC_000001.11");
            read(
                self.genomic,
                (start, end) == (0, 11),
                self.inner.get_genomic_sequence_exact(id, start, end),
            )
        }
    }
    let tx = Transcript::new(
        "NM_READFAIL.1".into(),
        None,
        Strand::Plus,
        Some("ATGCGCTAACT".into()),
        Some(1),
        Some(11),
        vec![Exon::with_genomic(1, 1, 11, 1, 11)],
        Some("chr1".into()),
        Some(1),
        Some(11),
        ReferenceBuild::GRCh38,
        ManeStatus::None,
        None,
        None,
    );
    let mut provider = JsonProvider::new();
    provider.add_transcript(tx.clone());
    if genomic != ProjectionReadMode::Absent {
        provider.add_genomic_sequence("NC_000001.11", "CAATGCGCTAA");
    }
    let mut state = state(false, false);
    state.cdot = Some(Arc::new(CdotMapper::from_transcripts_with_build(
        [&tx],
        "GRCh38",
    )));
    let generic_reads = Arc::new(std::sync::atomic::AtomicUsize::new(0));
    state.reference = Some(Arc::new(Provider {
        inner: provider,
        genomic,
        transcript,
        generic_reads: generic_reads.clone(),
    }));
    (state, generic_reads)
}

#[tokio::test]
async fn attempted_projection_reads_cannot_fall_back_to_successful_wrong_coordinates() {
    use ProjectionReadMode::{Good, Io, Missing, Short};
    // All modes retain working short allele/anchor reads. Missing therefore
    // means unavailable exon data in an existing record, not an absent record.
    let mut failures = Vec::new();
    for genomic in [Good, Io, Short, Missing] {
        for transcript in [Good, Io, Short, Missing] {
            let (state, generic_reads) = realignment_failure_state_with_reads(genomic, transcript);
            for (edit, expected) in [("5del", (6, "CG", "C")), ("5G>T", (7, "G", "T"))] {
                for axis in ["c", "n"] {
                    generic_reads.store(0, std::sync::atomic::Ordering::Relaxed);
                    let input = format!("NM_READFAIL.1:{axis}.{edit}");
                    let response = convert(&state, &input).await;
                    let reads = generic_reads.load(std::sync::atomic::Ordering::Relaxed);
                    // Both edit families now use the selected embedded source;
                    // the generic callback's injected failure is not consulted.
                    assert_eq!(reads, 0, "{input}: generic source lookup escaped binding");
                    if genomic == Good {
                        assert!(response.error.is_none(), "{input}: {response:?}");
                        let record = response.vcf.unwrap();
                        assert_eq!(record.chrom, "chr1");
                        assert_eq!(record.build, "GRCh38");
                        assert_eq!(
                            (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                            expected,
                            "{input}"
                        );
                    } else {
                        if response.vcf.is_some() || response.error.as_deref() != Some("Reference sequence or transcript unavailable for HGVS to VCF conversion") {
                            failures.push(format!("genomic={genomic:?} transcript={transcript:?} {input}: {response:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "unsafe projection fallbacks: {failures:#?}"
    );
}

#[tokio::test]
async fn absent_genomic_record_declines_transcript_validated_and_fetch_dependent_edits() {
    use ProjectionReadMode::{Absent, Good};
    // The selected record embeds its sequence, so the authored REF is checked
    // in the transcript frame whichever generic read mode applies. That says
    // nothing about the genome base, which can differ, so the VCF REF must be
    // read and an absent genomic record declines.
    for transcript in [Good, Absent] {
        let state = realignment_failure_state(Absent, transcript);
        for axis in ["c", "n"] {
            for edit in ["5G>T", "5del"] {
                let input = format!("NM_READFAIL.1:{axis}.{edit}");
                let response = convert(&state, &input).await;
                assert!(response.vcf.is_none(), "{input}: {response:?}");
                assert_eq!(
                    response.error.as_deref(),
                    Some("Reference sequence or transcript unavailable for HGVS to VCF conversion"),
                    "{input}"
                );
            }
        }
    }
}

#[tokio::test]
async fn default_refusing_exact_provider_preserves_only_no_fetch_substitutions() {
    use ferro_hgvs::FerroError;
    struct LegacyProvider;
    impl ReferenceProvider for LegacyProvider {
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            Err(FerroError::ReferenceNotFound { id: id.into() })
        }
        fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
            assert_eq!(id, "NM_READFAIL.1");
            Ok("ATGCGCTAACT"[start as usize..end as usize].into())
        }
        fn get_genomic_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
            panic!("unsupported exact access must not fall back to legacy genomic reads")
        }
        // The default exact method refuses: this does not imply physical absence.
    }
    let mut state = realignment_failure_state(ProjectionReadMode::Good, ProjectionReadMode::Good);
    state.reference = Some(Arc::new(LegacyProvider));
    for axis in ["c", "n"] {
        let input = format!("NM_READFAIL.1:{axis}.5G>T");
        let response = convert(&state, &input).await;
        assert!(response.error.is_none(), "{response:?}");
        assert_eq!(response.input, input);
        let record = response.vcf.unwrap();
        assert_eq!(record.chrom, "chr1");
        assert_eq!(record.build, "GRCh38");
        assert_eq!(
            (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
            (5, "G", "T")
        );
        let response = convert(&state, &format!("NM_READFAIL.1:{axis}.5del")).await;
        assert!(response.vcf.is_none(), "{response:?}");
        assert_eq!(
            response.error.as_deref(),
            Some("Reference sequence or transcript unavailable for HGVS to VCF conversion")
        );
    }
    for transcript in [ProjectionReadMode::Io, ProjectionReadMode::Short] {
        let (state, reads) =
            realignment_failure_state_with_reads(ProjectionReadMode::Absent, transcript);
        for axis in ["c", "n"] {
            reads.store(0, std::sync::atomic::Ordering::Relaxed);
            let response = convert(&state, &format!("NM_READFAIL.1:{axis}.5G>T")).await;
            // The selected record embeds usable ATGCGCTAACT, so the unused
            // generic callback is never read. The REF it validates is in the
            // transcript frame, so an unavailable target declines.
            assert_eq!(reads.load(std::sync::atomic::Ordering::Relaxed), 0);
            assert!(response.vcf.is_none(), "{response:?}");
            assert_eq!(
                response.error.as_deref(),
                Some("Reference sequence or transcript unavailable for HGVS to VCF conversion")
            );
        }
    }
}

#[tokio::test]
async fn typed_assembly_parents_resolve_to_the_exact_build_specific_record() {
    for separate_mapper in [true, false] {
        let mut state = state(true, true);
        if !separate_mapper {
            state.cdot = None;
        }
        for assembly in ["GRCh38", "hg38"] {
            for chromosome in ["chr1", "1"] {
                for (edit, expected) in [
                    ("c.6A>G", (8, "A", "G")),
                    ("n.8A>G", (8, "A", "G")),
                    ("c.6_7insAG", (8, "A", "AAG")),
                    ("n.8_9insAG", (8, "A", "AAG")),
                ] {
                    let input = format!("{assembly}({chromosome})(NM_PLUS.1):{edit}");
                    assert_record(&state, &input, expected).await;
                }
            }
        }
        for (assembly, chromosome) in [
            ("GRCh37", "chr1"),
            ("hg19", "1"),
            ("GRCh38", "chr2"),
            ("hg38", "2"),
        ] {
            for edit in ["c.6A>G", "n.8A>G", "c.6_7insAG", "n.8_9insAG"] {
                let input = format!("{assembly}({chromosome})(NM_PLUS.1):{edit}");
                let response = convert(&state, &input).await;
                assert!(response.vcf.is_none(), "{input}: {response:?}");
                assert_eq!(response.error.as_deref(), Some("Genomic parent does not match the transcript placement on the requested genome build"));
            }
        }
    }
}

#[tokio::test]
async fn typed_grch37_parents_do_not_read_primary_build_alias_bases() {
    for separate_mapper in [true, false] {
        let mut state = state_on_build(true, true, ReferenceBuild::GRCh37);
        let mut provider = JsonProvider::new();
        provider.add_transcript(
            (*state
                .reference
                .as_ref()
                .unwrap()
                .get_transcript("NM_PLUS.1")
                .unwrap())
            .clone(),
        );
        provider.add_genomic_sequence("NC_000001.10", GENOME);
        provider.add_genomic_sequence("NC_000001.11", "C".repeat(GENOME.len()));
        provider.add_genomic_sequence("chr1", "T".repeat(GENOME.len()));
        state.reference = Some(Arc::new(provider));
        if !separate_mapper {
            state.cdot = None;
        }
        for assembly in ["GRCh37", "hg19"] {
            for chromosome in ["chr1", "1"] {
                for (edit, expected) in [
                    ("c.6A>G", (8, "A", "G")),
                    ("n.8A>G", (8, "A", "G")),
                    ("c.6_7insAG", (8, "A", "AAG")),
                    ("n.8_9insAG", (8, "A", "AAG")),
                ] {
                    let input = format!("{assembly}({chromosome})(NM_PLUS.1):{edit}");
                    let response = hgvs_to_vcf(
                        State(state.clone()),
                        Json(HgvsToVcfRequest {
                            hgvs: input.clone(),
                            build: GenomeBuild::GRCh37,
                        }),
                    )
                    .await
                    .unwrap()
                    .0;
                    assert!(response.error.is_none(), "{input}: {response:?}");
                    let record = response.vcf.unwrap();
                    assert_eq!(record.chrom, "chr1");
                    assert_eq!(record.build, "GRCh37");
                    assert_eq!(
                        (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                        expected,
                        "{input}"
                    );
                }
            }
        }
    }
}

#[tokio::test]
async fn typed_parent_aliases_select_build_before_provider_only_lookup() {
    use ferro_hgvs::reference::MultiFastaProvider;

    let sequence = "ACGTACGTACGT";
    let grch38 = format!("{}{}", "T".repeat(20), sequence);
    let dir = crate::issue_2342_exact_genomic_reference::indexed_reference(&[
        ("NM_PARENT.1", sequence),
        ("NC_000001.10", sequence),
        ("NC_000001.11", &grch38),
    ]);
    let cdot = serde_json::json!({"transcripts": {"NM_PARENT.1": {
        "gene_name": "TEST", "start_codon": 0, "stop_codon": 12,
        "genome_builds": {
            "GRCh37": {"contig": "NC_000001.10", "strand": "+",
                "exons": [[0, 12, 1, 0, 12, "M12"]]},
            "GRCh38": {"contig": "NC_000001.11", "strand": "+",
                "exons": [[20, 32, 1, 0, 12, "M12"]]}
        }
    }}});
    let cdot_path = dir.path().join("cdot.json");
    std::fs::write(&cdot_path, cdot.to_string()).unwrap();
    let mapper = Arc::new(CdotMapper::from_reader(cdot.to_string().as_bytes()).unwrap());
    let mut providers: Vec<(&str, Arc<dyn ReferenceProvider + Send + Sync>)> = vec![(
        "multi-fasta",
        Arc::new(MultiFastaProvider::with_cdot(dir.path().join("genome.fa"), &cdot_path).unwrap()),
    )];
    for default_build in [ReferenceBuild::GRCh37, ReferenceBuild::GRCh38] {
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.10", sequence);
        provider.add_genomic_sequence("NC_000001.11", &grch38);
        for (build, name, start) in [
            (ReferenceBuild::GRCh37, "GRCh37", 1),
            (ReferenceBuild::GRCh38, "GRCh38", 21),
        ] {
            let tx = Transcript::new(
                "NM_PARENT.1".into(),
                None,
                Strand::Plus,
                Some(sequence.into()),
                Some(1),
                Some(12),
                vec![Exon::with_genomic(1, 1, 12, start, start + 11)],
                Some("chr1".into()),
                Some(start),
                Some(start + 11),
                build,
                ManeStatus::None,
                None,
                None,
            );
            provider.add_transcript_on_build(name, tx.clone());
            if build == default_build {
                provider.add_transcript(tx);
            }
        }
        providers.push((
            if default_build == ReferenceBuild::GRCh37 {
                "json-default37"
            } else {
                "json-default38"
            },
            Arc::new(provider),
        ));
    }
    let mut failures = Vec::new();
    let mut accepted = 0;
    let mut refused = 0;
    for (provider_name, provider) in providers {
        for separate_mapper in [true, false] {
            let mut state = state(false, false);
            state.reference = Some(provider.clone());
            state.cdot = separate_mapper.then(|| mapper.clone());
            for (build, canonical, alias, nc, wrong_build, pos) in [
                (
                    GenomeBuild::GRCh37,
                    "GRCh37",
                    "hg19",
                    "NC_000001.10",
                    "hg38",
                    5,
                ),
                (
                    GenomeBuild::GRCh38,
                    "GRCh38",
                    "hg38",
                    "NC_000001.11",
                    "hg19",
                    25,
                ),
            ] {
                for parent in [
                    String::new(),
                    nc.to_string(),
                    format!("{canonical}(chr1)"),
                    format!("{canonical}(1)"),
                    format!("{alias}(chr1)"),
                    format!("{alias}(1)"),
                    format!("{wrong_build}(chr1)"),
                    format!("{alias}(chr2)"),
                ] {
                    let should_refuse = parent == format!("{wrong_build}(chr1)")
                        || parent == format!("{alias}(chr2)");
                    for (edit, alt) in [
                        ("c.5A>G", "G"),
                        ("n.5A>G", "G"),
                        ("c.5_6insT", "AT"),
                        ("n.5_6insT", "AT"),
                    ] {
                        let input = if parent.is_empty() {
                            format!("NM_PARENT.1:{edit}")
                        } else {
                            format!("{parent}(NM_PARENT.1):{edit}")
                        };
                        let response = hgvs_to_vcf(
                            State(state.clone()),
                            Json(HgvsToVcfRequest {
                                hgvs: input.clone(),
                                build,
                            }),
                        )
                        .await
                        .unwrap()
                        .0;
                        let matches = if should_refuse {
                            refused += 1;
                            response.vcf.is_none() && response.error.is_some()
                        } else {
                            accepted += 1;
                            response.input == input
                                && response.error.is_none()
                                && response.vcf.as_ref().is_some_and(|record| {
                                    (
                                        record.chrom.as_str(),
                                        record.build.as_str(),
                                        record.pos,
                                        record.ref_allele.as_str(),
                                        record.alt.as_str(),
                                    ) == (
                                        if separate_mapper || provider_name == "multi-fasta" {
                                            nc
                                        } else {
                                            "chr1"
                                        },
                                        build.as_str(),
                                        pos,
                                        "A",
                                        alt,
                                    )
                                })
                        };
                        if !matches {
                            failures.push(format!("{provider_name} mapper={separate_mapper} {build:?} {input}: {response:?}"));
                        }
                    }
                }
            }
        }
    }
    println!(
        "DUAL_BUILD_PARENT_MATRIX accepted={accepted} refused={refused} failures={}",
        failures.len()
    );
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[tokio::test]
async fn nonzero_origin_two_exon_records_cover_introns_junctions_and_utrs() {
    let genome = format!("{}ACGTTGCACTGATCGANCGTACGATGCCATAG", "C".repeat(100));
    let plus_sequence = format!("{}{}", &genome[100..112], &genome[120..132]);
    let mut provider = JsonProvider::new();
    provider.add_genomic_sequence("NC_000001.11", &genome);
    let mut transcripts = Vec::new();
    for (id, strand) in [("NM_PLUS.1", Strand::Plus), ("NM_MINUS.1", Strand::Minus)] {
        let (sequence, exons) = if strand == Strand::Plus {
            (
                plus_sequence.clone(),
                vec![
                    Exon::with_genomic(1, 1, 12, 101, 112),
                    Exon::with_genomic(2, 13, 24, 121, 132),
                ],
            )
        } else {
            (
                ferro_hgvs::sequence::reverse_complement(&plus_sequence),
                vec![
                    Exon::with_genomic(1, 1, 12, 121, 132),
                    Exon::with_genomic(2, 13, 24, 101, 112),
                ],
            )
        };
        let tx = Transcript::new(
            id.into(),
            None,
            strand,
            Some(sequence),
            Some(3),
            Some(20),
            exons,
            Some("chr1".into()),
            Some(101),
            Some(132),
            ReferenceBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        );
        provider.add_transcript(tx.clone());
        transcripts.push(tx);
    }
    let mut state = state(false, false);
    state.reference = Some(Arc::new(provider));
    state.cdot = Some(Arc::new(CdotMapper::from_transcripts_with_build(
        transcripts.iter(),
        "GRCh38",
    )));
    // Endpoints follow fixture geometry, not the projector: plus tx 1..12
    // maps to g.101..112, minus tx 1..12 to g.132..121; CDS is tx 3..20.
    for separate_mapper in [true, false] {
        if !separate_mapper {
            state.cdot = None;
        }
        for (input, pos, inserted) in [
            ("NM_PLUS.1:n.8_9insAG", 108, "AG"),
            ("NM_PLUS.1:c.6_7insAG", 108, "AG"),
            ("NM_MINUS.1:n.8_9insAG", 124, "CT"),
            ("NM_MINUS.1:c.6_7insAG", 124, "CT"),
        ] {
            let response = convert(&state, input).await;
            assert!(response.error.is_none(), "{input}: {response:?}");
            let record = response.vcf.unwrap();
            let anchor = &genome[pos - 1..pos];
            assert_eq!(
                (record.pos, record.ref_allele.as_str(), record.alt),
                (pos as u64, anchor, format!("{anchor}{inserted}"))
            );
        }
        for axis in ["n.12_13", "c.10_11"] {
            for tx in ["NM_PLUS.1", "NM_MINUS.1"] {
                let input = format!("{tx}:{axis}insAG");
                let response = convert(&state, &input).await;
                println!("JUNCTION_CONTROL {input}: {response:?}");
                assert!(
                    response.vcf.is_none() && response.error.is_some(),
                    "{input}: {response:?}"
                );
            }
        }
        for (input, start, end) in [
            ("NM_PLUS.1:n.8del", 108, 108),
            ("NM_MINUS.1:n.8del", 125, 125),
            ("NM_PLUS.1:c.6del", 108, 108),
            ("NM_MINUS.1:c.6del", 125, 125),
            ("NM_PLUS.1:n.12+2del", 114, 114),
            ("NM_PLUS.1:n.13-2del", 119, 119),
            ("NM_MINUS.1:n.12+2del", 119, 119),
            ("NM_MINUS.1:n.13-2del", 114, 114),
            ("NM_PLUS.1:c.10+2del", 114, 114),
            ("NM_PLUS.1:c.11-2del", 119, 119),
            ("NM_MINUS.1:c.10+2del", 119, 119),
            ("NM_MINUS.1:c.11-2del", 114, 114),
            ("NM_PLUS.1:n.10_14del", 110, 122),
            ("NM_MINUS.1:n.10_14del", 111, 123),
            ("NM_PLUS.1:c.8_12del", 110, 122),
            ("NM_MINUS.1:c.8_12del", 111, 123),
            ("NM_PLUS.1:c.-1del", 102, 102),
            ("NM_MINUS.1:c.-1del", 131, 131),
            ("NM_PLUS.1:c.*1del", 129, 129),
            ("NM_MINUS.1:c.*1del", 104, 104),
        ] {
            let response = convert(&state, input).await;
            assert!(response.error.is_none(), "{input}: {response:?}");
            assert_eq!(response.input, input);
            let record = response.vcf.unwrap();
            assert_eq!(record.chrom, "chr1");
            assert_eq!(record.build, "GRCh38");
            assert_eq!(
                (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                (
                    start as u64 - 1,
                    &genome[start - 2..end],
                    &genome[start - 2..start - 1]
                ),
                "{input} mapper={separate_mapper}"
            );
        }
    }
}

#[tokio::test]
async fn legitimate_ng_and_lrg_parents_keep_their_own_coordinate_frames() {
    use ferro_hgvs::reference::GenomicPlacement;
    let nc = ferro_hgvs::parse_hgvs("NC_000001.11:g.1A>G")
        .unwrap()
        .accession()
        .unwrap()
        .clone();
    for separate_mapper in [true, false] {
        let mut state = state(true, true);
        let mut provider = JsonProvider::new();
        provider.add_transcript(
            (*state
                .reference
                .as_ref()
                .unwrap()
                .get_transcript("NM_PLUS.1")
                .unwrap())
            .clone(),
        );
        provider.add_genomic_sequence("NC_000001.11", GENOME);
        for parent in ["NG_900001.1", "LRG_9001"] {
            // Parent base 11 is NC base 1. This catches a guard that accepts
            // NG/LRG names but forgets the re-anchoring of mapped coordinates.
            provider.add_genomic_sequence(parent, format!("{}{}", "T".repeat(10), GENOME));
            provider.add_genomic_placement(
                parent,
                GenomicPlacement {
                    nc: nc.clone(),
                    parent_start: 11,
                    nc_start: 1,
                    nc_end: 24,
                    strand: Strand::Plus,
                    gaps: vec![],
                },
            );
        }
        provider.add_genomic_sequence("NG_900002.1", "C".repeat(24));
        provider.add_genomic_placement(
            "NG_900002.1",
            GenomicPlacement {
                nc: ferro_hgvs::parse_hgvs("NC_000002.12:g.1A>G")
                    .unwrap()
                    .accession()
                    .unwrap()
                    .clone(),
                parent_start: 1,
                nc_start: 1,
                nc_end: 24,
                strand: Strand::Plus,
                gaps: vec![],
            },
        );
        state.reference = Some(Arc::new(provider));
        if !separate_mapper {
            state.cdot = None;
        }
        for parent in ["NG_900001.1", "LRG_9001"] {
            for edit in ["c.6_7insAG", "n.8_9insAG"] {
                let input = format!("{parent}(NM_PLUS.1):{edit}");
                let response = convert(&state, &input).await;
                assert!(response.error.is_none(), "{input}: {response:?}");
                let record = response.vcf.unwrap();
                assert_eq!(record.chrom, parent);
                assert_eq!(record.build, "GRCh38");
                assert_eq!(
                    (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                    (18, "A", "AAG")
                );
            }
            for axis in ["c.6", "n.8"] {
                for (edit, expected) in [("del", (17, "CA", "C")), ("dup", (18, "A", "AA"))] {
                    for payload in ["", "A"] {
                        let input = format!("{parent}(NM_PLUS.1):{axis}{edit}{payload}");
                        let response = convert(&state, &input).await;
                        assert!(response.error.is_none(), "{input}: {response:?}");
                        let record = response.vcf.unwrap();
                        assert_eq!(record.chrom, parent);
                        assert_eq!(
                            (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
                            expected
                        );
                    }
                    let input = format!("{parent}(NM_PLUS.1):{axis}{edit}T");
                    let response = convert(&state, &input).await;
                    assert!(
                        response.vcf.is_none() && response.error.is_some(),
                        "{input}: {response:?}"
                    );
                }
            }
        }
        let mismatch = convert(&state, "NG_900002.1(NM_PLUS.1):c.6_7insAG").await;
        assert!(mismatch.vcf.is_none(), "{mismatch:?}");
        assert_eq!(mismatch.error.as_deref(), Some("Genomic parent does not match the transcript placement on the requested genome build"));
    }
}

#[tokio::test]
async fn explicit_parent_must_match_the_build_specific_placement() {
    for separate_mapper in [true, false] {
        let mut state = state(true, true);
        let mut provider = JsonProvider::new();
        provider.add_transcript(
            (*state
                .reference
                .as_ref()
                .unwrap()
                .get_transcript("NM_PLUS.1")
                .unwrap())
            .clone(),
        );
        for (id, seq) in [
            ("chr1", GENOME.to_string()),
            ("NC_000001.11", GENOME.to_string()),
            ("NC_000002.12", "C".repeat(24)),
            ("NC_000001.10", "C".repeat(24)),
        ] {
            provider.add_genomic_sequence(id, seq);
        }
        state.reference = Some(Arc::new(provider));
        if !separate_mapper {
            state.cdot = None;
        }
        for parent in ["NC_000002.12", "NC_000001.10", "NG_900001.1", "LRG_9001"] {
            for edit in ["c.6_7insAG", "n.8_9insAG"] {
                let input = format!("{parent}(NM_PLUS.1):{edit}");
                let response = convert(&state, &input).await;
                assert!(response.vcf.is_none(), "{input}: {response:?}");
                let expected_error = if parent.starts_with("NC_") {
                    "Genomic parent does not match the transcript placement on the requested genome build"
                } else {
                    "Genomic parent placement unavailable for the requested genome build"
                };
                assert_eq!(response.error.as_deref(), Some(expected_error), "{input}");
            }
        }
        assert_record(
            &state,
            "NC_000001.11(NM_PLUS.1):c.6_7insAG",
            (8, "A", "AAG"),
        )
        .await;
    }
}

#[tokio::test]
async fn substitution_on_each_axis_and_strand() {
    axes(["8A>G", "6A>G", "8A>G", "15T>C", "17T>C"], (8, "A", "G")).await;
}

#[tokio::test]
async fn deletion_with_authored_sequence_on_each_axis_and_strand() {
    axes(
        [
            "7_9delCAC",
            "5_7delCAC",
            "7_9delCAC",
            "14_16delGTG",
            "16_18delGTG",
        ],
        (6, "GCAC", "G"),
    )
    .await;
}

#[tokio::test]
async fn deletion_without_sequence_on_each_axis_and_strand() {
    axes(
        ["7_9del", "5_7del", "7_9del", "14_16del", "16_18del"],
        (6, "GCAC", "G"),
    )
    .await;
}

#[tokio::test]
async fn insertion_on_each_axis_and_strand() {
    axes(
        [
            "8_9insAG",
            "6_7insAG",
            "8_9insAG",
            "14_15insCT",
            "16_17insCT",
        ],
        (8, "A", "AAG"),
    )
    .await;
}

#[tokio::test]
async fn multibase_delins_on_each_axis_and_strand() {
    axes(
        [
            "7_9delinsAG",
            "5_7delinsAG",
            "7_9delinsAG",
            "14_16delinsCT",
            "16_18delinsCT",
        ],
        (6, "GCAC", "GAG"),
    )
    .await;
}

#[tokio::test]
async fn duplication_on_each_axis_and_strand() {
    axes(
        ["7_9dup", "5_7dup", "7_9dup", "14_16dup", "16_18dup"],
        (9, "C", "CCAC"),
    )
    .await;
}

#[tokio::test]
async fn inversion_on_each_axis_and_strand() {
    axes(
        ["7_9inv", "5_7inv", "7_9inv", "14_16inv", "16_18inv"],
        (7, "CAC", "GTG"),
    )
    .await;
}

#[tokio::test]
async fn identity_on_each_axis_and_strand() {
    axes(["8=", "6=", "8=", "15=", "17="], (8, "A", "A")).await;
}

#[tokio::test]
async fn real_n_bases_are_not_placeholders() {
    let state = state(true, true);
    assert_record(&state, "NC_000001.11:g.17>T", (17, "N", "T")).await;
    assert_record(&state, "NC_000001.11:g.18del", (17, "NC", "N")).await;
}

#[tokio::test]
async fn chromosome_start_uses_the_following_base_not_a_fake_anchor() {
    let state = state(true, false);
    assert_record(&state, "NC_000001.11:g.1delA", (1, "AC", "C")).await;
    assert_record(&state, "NC_000001.11:g.1_2insT", (1, "A", "AT")).await;
}

#[tokio::test]
async fn missing_reference_declines_only_records_that_need_it() {
    for mut state in [state(false, true), state(false, false)] {
        // Exercise both an unconfigured provider and a provider with no genomic data.
        for configured in [true, false] {
            if !configured {
                state.reference = None;
            }
            for hgvs in [
                "NC_000001.11:g.8>G",
                "NC_000001.11:g.7_9delCAC",
                "NC_000001.11:g.7_9del",
                "NC_000001.11:g.8_9insAG",
                "NC_000001.11:g.7_9delinsAG",
                "NC_000001.11:g.7_9dup",
            ] {
                let response = convert(&state, hgvs).await;
                assert!(response.vcf.is_none(), "{hgvs}: {response:?}");
                assert_eq!(
                    response.error.as_deref(),
                    Some("Reference sequence or transcript unavailable for HGVS to VCF conversion"),
                    "{hgvs}"
                );
            }
            assert_record(&state, "NC_000001.11:g.8A>G", (8, "A", "G")).await;
        }
    }
}

#[tokio::test]
async fn request_collection_continues_after_parse_mapping_and_reference_errors() {
    let state = state(true, true);
    let malformed = hgvs_to_vcf(
        State(state.clone()),
        Json(HgvsToVcfRequest {
            hgvs: "NC_000001.11:g.bad".to_string(),
            build: GenomeBuild::GRCh38,
        }),
    )
    .await
    .expect_err("malformed notation is an HTTP validation error");
    assert_eq!(malformed.0, axum::http::StatusCode::BAD_REQUEST);
    for hgvs in [
        "NM_ABSENT.1:c.5del",
        "NM_ABSENT.1:n.5del",
        "NM_PLUS.2:c.6A>G",
        "NC_000002.12:g.8_9insA",
    ] {
        let response = convert(&state, hgvs).await;
        assert!(response.vcf.is_none(), "{hgvs}: {response:?}");
        assert!(response.error.is_some(), "{hgvs}: {response:?}");
        assert_record(&state, "NC_000001.11:g.8_9insAG", (8, "A", "AAG")).await;
    }
}

#[tokio::test]
async fn reference_transcript_works_without_a_separate_cdot_mapper() {
    let mut state = state(true, true);
    state.cdot = None;
    for hgvs in [
        "NM_PLUS.1:c.6_7insAG",
        "NM_PLUS.1:n.8_9insAG",
        "NM_MINUS.1:c.14_15insCT",
        "NM_MINUS.1:n.16_17insCT",
    ] {
        assert_record(&state, hgvs, (8, "A", "AAG")).await;
    }
}

#[tokio::test]
async fn provider_only_transcript_is_not_relabelled_as_another_build() {
    let mut state = state(true, true);
    state.cdot = None;
    let response = hgvs_to_vcf(
        State(state),
        Json(HgvsToVcfRequest {
            hgvs: "NM_PLUS.1:c.6_7insAG".to_string(),
            build: GenomeBuild::GRCh37,
        }),
    )
    .await
    .unwrap()
    .0;
    assert!(response.vcf.is_none(), "{response:?}");
    assert_eq!(
        response.error.as_deref(),
        Some("Transcript mapping is not available for the requested genome build")
    );
}

#[tokio::test]
async fn cdot_only_keeps_authored_substitutions_but_refuses_indels() {
    let mut state = state(false, true);
    state.reference = None;
    for hgvs in [
        "NM_PLUS.1:c.6A>G",
        "NM_PLUS.1:n.8A>G",
        "NM_MINUS.1:c.15T>C",
        "NM_MINUS.1:n.17T>C",
    ] {
        assert_record(&state, hgvs, (8, "A", "G")).await;
    }
    for hgvs in [
        "NM_PLUS.1:c.6_7insAG",
        "NM_PLUS.1:n.8_9insAG",
        "NM_MINUS.1:c.14_15insCT",
        "NM_MINUS.1:n.16_17insCT",
    ] {
        let response = convert(&state, hgvs).await;
        assert!(response.vcf.is_none(), "{hgvs}: {response:?}");
        assert_eq!(
            response.error.as_deref(),
            Some("Reference sequence or transcript unavailable for HGVS to VCF conversion"),
            "{hgvs}"
        );
    }
    assert_record(&state, "NC_000001.11:g.17N>T", (17, "N", "T")).await;
}

#[tokio::test]
async fn unsupported_edits_remain_per_record_refusals() {
    let state = state(true, true);
    for hgvs in ["NC_000001.11:g.8A[2]", "NC_000001.11:g.[8A>G;10T>C]"] {
        let response = convert(&state, hgvs).await;
        assert!(response.vcf.is_none(), "{response:?}");
        assert!(response.error.is_some(), "{response:?}");
        assert_record(&state, "NC_000001.11:g.8A>G", (8, "A", "G")).await;
    }
}

#[tokio::test]
async fn authored_substitution_keeps_the_existing_service_contig_label() {
    let mut state = state(false, false);
    state.reference = None;
    let response = convert(&state, "NW_009646201.1:g.8A>G").await;
    assert!(response.error.is_none(), "{response:?}");
    let record = response.vcf.unwrap();
    assert_eq!(record.chrom, "NW_009646201.1");
    assert_eq!(
        (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
        (8, "A", "G")
    );
}

#[tokio::test]
async fn grch37_retains_existing_response_fields() {
    let state = state_on_build(true, true, ReferenceBuild::GRCh37);
    for hgvs in ["NC_000001.10:g.8_9insAG", "NM_MINUS.1:c.14_15insCT"] {
        let response = hgvs_to_vcf(
            State(state.clone()),
            Json(HgvsToVcfRequest {
                hgvs: hgvs.to_string(),
                build: GenomeBuild::GRCh37,
            }),
        )
        .await
        .unwrap()
        .0;
        assert!(response.error.is_none(), "{response:?}");
        let mut json = serde_json::to_value(response).unwrap();
        assert!(json
            .as_object_mut()
            .unwrap()
            .remove("processing_time_ms")
            .unwrap()
            .is_u64());
        assert_eq!(
            json,
            serde_json::json!({
                "input": hgvs,
                "vcf": {"chrom": "chr1", "pos": 8, "ref": "A", "alt": "AAG", "build": "GRCh37"}
            })
        );
    }
}

#[tokio::test]
async fn genomic_reference_lookup_preserves_the_requested_assembly() {
    let mut provider = JsonProvider::new();
    provider.add_genomic_sequence("chr1", GENOME);
    provider.add_genomic_sequence("NC_000001.11", GENOME);
    provider.add_genomic_sequence("NC_000001.10", "C".repeat(GENOME.len()));
    let mut state = state(false, false);
    state.reference = Some(Arc::new(provider));
    let response = hgvs_to_vcf(
        State(state),
        Json(HgvsToVcfRequest {
            hgvs: "NC_000001.10:g.8_9insAG".to_string(),
            build: GenomeBuild::GRCh37,
        }),
    )
    .await
    .unwrap()
    .0;
    assert!(response.error.is_none(), "{response:?}");
    let record = response.vcf.unwrap();
    assert_eq!(
        (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
        (8, "C", "CAG")
    );
}

#[tokio::test]
async fn production_multi_fasta_keeps_both_reference_assemblies() {
    let grch37 = "C".repeat(GENOME.len());
    let dir = crate::issue_2342_exact_genomic_reference::indexed_reference(&[
        ("chr1", GENOME),
        ("NC_000001.11", GENOME),
        ("NC_000001.10", &grch37),
    ]);
    let mut state = state(false, false);
    state.reference = Some(Arc::new(
        ferro_hgvs::reference::MultiFastaProvider::from_directory(dir.path()).unwrap(),
    ));
    for (hgvs, build, expected) in [
        (
            "NC_000001.10:g.8_9insAG",
            GenomeBuild::GRCh37,
            (8, "C", "CAG"),
        ),
        (
            "NC_000001.11:g.8_9insAG",
            GenomeBuild::GRCh38,
            (8, "A", "AAG"),
        ),
    ] {
        let response = hgvs_to_vcf(
            State(state.clone()),
            Json(HgvsToVcfRequest {
                hgvs: hgvs.to_string(),
                build,
            }),
        )
        .await
        .unwrap()
        .0;
        assert!(response.error.is_none(), "{response:?}");
        let record = response.vcf.unwrap();
        assert_eq!(
            (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
            expected
        );
    }
}

#[tokio::test]
async fn production_multi_fasta_missing_exact_assembly_is_a_record_error() {
    let dir = crate::issue_2342_exact_genomic_reference::indexed_reference(&[
        ("chr1", GENOME),
        ("NC_000001.11", GENOME),
    ]);
    let mut state = state(false, false);
    state.reference = Some(Arc::new(
        ferro_hgvs::reference::MultiFastaProvider::from_directory(dir.path()).unwrap(),
    ));
    let response = hgvs_to_vcf(
        State(state.clone()),
        Json(HgvsToVcfRequest {
            hgvs: "NC_000001.10:g.8_9insAG".to_string(),
            build: GenomeBuild::GRCh37,
        }),
    )
    .await
    .unwrap()
    .0;
    assert!(response.vcf.is_none(), "{response:?}");
    assert_eq!(
        response.error.as_deref(),
        Some("Reference sequence or transcript unavailable for HGVS to VCF conversion")
    );
    assert_record(&state, "NC_000001.11:g.8_9insAG", (8, "A", "AAG")).await;
    let authored = hgvs_to_vcf(
        State(state),
        Json(HgvsToVcfRequest {
            hgvs: "NC_000001.10:g.8C>G".to_string(),
            build: GenomeBuild::GRCh37,
        }),
    )
    .await
    .unwrap()
    .0;
    assert!(authored.error.is_none(), "{authored:?}");
    let record = authored.vcf.unwrap();
    assert_eq!(
        (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
        (8, "C", "G")
    );
}

#[tokio::test]
async fn length_dependent_projection_does_not_use_permissive_genomic_lengths() {
    use ferro_hgvs::FerroError;
    use std::sync::atomic::{AtomicUsize, Ordering};

    struct PermissiveLengths {
        inner: Arc<dyn ReferenceProvider + Send + Sync>,
        reads: Arc<AtomicUsize>,
    }
    impl ReferenceProvider for PermissiveLengths {
        // The fixture records carry their own (deposited) sequences.
        fn has_deposited_transcript_sequence(&self, id: &str) -> bool {
            self.inner.has_deposited_transcript_sequence(id)
        }
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            self.inner.get_transcript(id)
        }
        fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
            self.inner.get_sequence(id, start, end)
        }
        // Exact reads are exact; only the length lookup is permissive. The
        // control's VCF REF is read from the genome.
        fn get_genomic_sequence_exact(
            &self,
            id: &str,
            start: u64,
            end: u64,
        ) -> Result<String, FerroError> {
            self.inner.get_genomic_sequence_exact(id, start, end)
        }
        fn get_sequence_length(&self, _: &str) -> Result<u64, FerroError> {
            self.reads.fetch_add(1, Ordering::SeqCst);
            // A permissive alias/sibling length is not the requested record's length.
            Ok(128)
        }
    }
    let mut state = state(true, true);
    let reads = Arc::new(AtomicUsize::new(0));
    state.reference = Some(Arc::new(PermissiveLengths {
        inner: state.reference.take().unwrap(),
        reads: reads.clone(),
    }));
    // The `del` inputs carry no authored base, so they reach the length policy.
    // Without it they are refused later, with a different error.
    const DECLINED: &str = "HGVS description cannot be converted to a single VCF record with the available reference data";
    for (input, error) in [
        ("NM_PLUS.1:c.qterA>G", DECLINED),
        ("NM_PLUS.1:c.pterA>G", DECLINED),
        ("NC_000001.11(NM_PLUS.1):c.qterdel", DECLINED),
        ("NC_000001.11(NM_PLUS.1):c.pterdel", DECLINED),
        (
            "NM_PLUS.1:c.*7A>G",
            "HGVS coordinates cannot be represented as a VCF record",
        ),
    ] {
        let response = convert(&state, input).await;
        assert!(response.vcf.is_none(), "{response:?}");
        assert_eq!(response.error.as_deref(), Some(error), "{input}");
    }
    assert_eq!(reads.load(Ordering::SeqCst), 0);
    assert_record(&state, "NM_PLUS.1:c.6A>G", (8, "A", "G")).await;
    assert_eq!(reads.load(Ordering::SeqCst), 0);
}

#[tokio::test]
async fn short_exact_reads_are_errors_without_generic_fallback() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    struct ShortProvider(Arc<AtomicUsize>);
    impl ReferenceProvider for ShortProvider {
        fn get_transcript(&self, _: &str) -> Result<Arc<Transcript>, ferro_hgvs::FerroError> {
            panic!("no transcript lookup for g. conversion")
        }
        fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, ferro_hgvs::FerroError> {
            panic!("no generic fallback after an exact read")
        }
        fn get_genomic_sequence_exact(
            &self,
            accession: &str,
            _: u64,
            _: u64,
        ) -> Result<String, ferro_hgvs::FerroError> {
            assert_eq!(accession, "NC_000001.11");
            self.0.fetch_add(1, Ordering::Relaxed);
            Ok(String::new())
        }
    }
    let reads = Arc::new(AtomicUsize::new(0));
    let mut state = state(false, false);
    state.reference = Some(Arc::new(ShortProvider(reads.clone())));
    let response = convert(&state, "NC_000001.11:g.8_9insAG").await;
    assert!(response.vcf.is_none(), "{response:?}");
    assert_eq!(response.error.as_deref(), Some("HGVS description cannot be converted to a single VCF record with the available reference data"));
    assert_eq!(reads.load(Ordering::Relaxed), 1);
}

#[tokio::test]
async fn provider_errors_do_not_expose_server_paths() {
    struct FailingProvider;
    impl ReferenceProvider for FailingProvider {
        fn get_transcript(&self, _: &str) -> Result<Arc<Transcript>, ferro_hgvs::FerroError> {
            Err(ferro_hgvs::FerroError::Io {
                msg: "private reference directory/secret.fa".to_string(),
            })
        }
        fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, ferro_hgvs::FerroError> {
            panic!("exact conversion must not use generic reads")
        }
        fn get_genomic_sequence_exact(
            &self,
            _: &str,
            _: u64,
            _: u64,
        ) -> Result<String, ferro_hgvs::FerroError> {
            Err(ferro_hgvs::FerroError::Io {
                msg: "private reference directory/secret.fa".to_string(),
            })
        }
    }
    let mut state = state(false, false);
    state.reference = Some(Arc::new(FailingProvider));
    for hgvs in ["NC_000001.11:g.8_9insAG", "NM_PLUS.1:c.6A>G"] {
        let response = convert(&state, hgvs).await;
        assert!(response.vcf.is_none());
        let error = response.error.expect("clear diagnostic");
        assert!(!error.contains("secret.fa"), "{error}");
        assert!(!error.contains("private reference directory"), "{error}");
    }
}

#[tokio::test]
async fn typed_genomic_accessions_read_exact_keys_and_keep_authored_labels() {
    for (build, assembly, alias, nc) in [
        (GenomeBuild::GRCh37, "GRCh37", "hg19", "NC_000001.10"),
        (GenomeBuild::GRCh38, "GRCh38", "hg38", "NC_000001.11"),
    ] {
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence(nc, GENOME);
        provider.add_genomic_sequence("chr1", "C".repeat(GENOME.len()));
        let mut state = state(false, false);
        state.reference = Some(Arc::new(provider));
        for name in [assembly, alias] {
            let authored = format!("{name}(chr1)");
            let response = hgvs_to_vcf(
                State(state.clone()),
                Json(HgvsToVcfRequest {
                    hgvs: format!("{authored}:g.8_9insAG"),
                    build,
                }),
            )
            .await
            .unwrap()
            .0;
            assert!(response.error.is_none(), "{response:?}");
            let record = response.vcf.unwrap();
            assert_eq!(
                (
                    record.chrom.as_str(),
                    record.pos,
                    record.ref_allele.as_str(),
                    record.alt.as_str()
                ),
                (authored.as_str(), 8, "A", "AAG")
            );
        }
    }
}

#[tokio::test]
async fn transcript_response_keeps_selected_nc_contig() {
    let mut provider = JsonProvider::new();
    provider.add_genomic_sequence("NC_000001.11", GENOME);
    let mut tx = (*state(true, true)
        .reference
        .unwrap()
        .get_transcript("NM_PLUS.1")
        .unwrap())
    .clone();
    tx.chromosome = Some("NC_000001.11".into());
    provider.add_transcript(tx.clone());
    let mut state = state(false, false);
    state.reference = Some(Arc::new(provider));
    for separate_mapper in [true, false] {
        state.cdot = separate_mapper
            .then(|| Arc::new(CdotMapper::from_transcripts_with_build([&tx], "GRCh38")));
        for input in ["NM_PLUS.1:c.6_7insAG", "NM_PLUS.1:n.8_9insAG"] {
            let response = convert(&state, input).await;
            assert!(response.error.is_none(), "{response:?}");
            let record = response.vcf.unwrap();
            assert_eq!(
                (
                    record.chrom.as_str(),
                    record.pos,
                    record.ref_allele.as_str(),
                    record.alt.as_str()
                ),
                ("NC_000001.11", 8, "A", "AAG")
            );
        }
    }
}

#[tokio::test]
async fn authored_deletion_and_duplication_payloads_survive_service_parsing() {
    let state = state(true, false);
    for input in ["NC_000001.11:g.25delA", "NC_000001.11:g.24_25delAA"] {
        let response = convert(&state, input).await;
        assert!(
            response.vcf.is_none() && response.error.is_some(),
            "{response:?}"
        );
    }
    let input = "NC_000001.11:g.24delT";
    for parsed in [
        ferro_hgvs::hgvs::parser::parse_hgvs_lenient(input),
        ferro_hgvs::hgvs::parser::parse_hgvs_silent(input),
    ] {
        assert_eq!(parsed.unwrap().result.to_string(), "NC_000001.11:g.24del");
    }
    assert!(ferro_hgvs::hgvs::parser::parse_hgvs_with_config(
        input,
        ferro_hgvs::error_handling::ErrorConfig::strict()
    )
    .is_err());
    for mismatched in [
        input,
        "NC_000001.11:g.24dupT",
        "NC_000001.11:g.7_8delCT",
        "NC_000001.11:g.7_8dupCT",
    ] {
        let response = convert(&state, mismatched).await;
        assert!(response.vcf.is_none(), "{mismatched}: {response:?}");
        assert!(response.error.is_some(), "{mismatched}: {response:?}");
    }
    for matching in ["NC_000001.11:g.24del", "NC_000001.11:g.24delA"] {
        assert_record(&state, matching, (23, "GA", "G")).await;
    }
    for matching in ["NC_000001.11:g.24dup", "NC_000001.11:g.24dupA"] {
        assert_record(&state, matching, (24, "A", "AA")).await;
    }
}

#[tokio::test]
async fn projected_deletion_and_duplication_payloads_match_both_strands() {
    let mut failures = Vec::new();
    for separate_mapper in [true, false] {
        let mut state = state(true, true);
        if !separate_mapper {
            state.cdot = None;
        }
        for (axis, interval, matching, mismatched) in [
            ("NM_PLUS.1:c.", "5_6", "CA", "CT"),
            ("NM_PLUS.1:n.", "7_8", "CA", "CT"),
            ("NM_MINUS.1:c.", "15_16", "TG", "AG"),
            ("NM_MINUS.1:n.", "17_18", "TG", "AG"),
        ] {
            for (edit, expected) in [("del", (6, "GCA", "G")), ("dup", (8, "A", "ACA"))] {
                let input = format!("{axis}{interval}{edit}{mismatched}");
                let response = convert(&state, &input).await;
                if response.vcf.is_some() || response.error.is_none() {
                    failures.push(format!(
                        "separate_mapper={separate_mapper} {input}: {response:?}"
                    ));
                }
                for payload in [matching, ""] {
                    assert_record(
                        &state,
                        &format!("{axis}{interval}{edit}{payload}"),
                        expected,
                    )
                    .await;
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "projected payload failures: {failures:?}"
    );
}

#[tokio::test]
async fn service_bounds_allele_span_before_reference_reads() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    struct CountingReference(Arc<AtomicUsize>);
    impl ReferenceProvider for CountingReference {
        fn get_transcript(&self, _: &str) -> Result<Arc<Transcript>, ferro_hgvs::FerroError> {
            unreachable!("genomic fixture")
        }
        fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, ferro_hgvs::FerroError> {
            unreachable!("no generic reads")
        }
        fn get_genomic_sequence_exact(
            &self,
            _: &str,
            start: u64,
            end: u64,
        ) -> Result<String, ferro_hgvs::FerroError> {
            self.0.fetch_add(1, Ordering::SeqCst);
            Ok("A".repeat((end - start) as usize))
        }
    }
    let reads = Arc::new(AtomicUsize::new(0));
    let mut state = state(false, false);
    state.reference = Some(Arc::new(CountingReference(reads.clone())));
    for edit in [
        "2_1000002del",
        "2_1000002dup",
        "2_1000002inv",
        "2_1000002delinsT",
    ] {
        let response = convert(&state, &format!("NC_000001.11:g.{edit}")).await;
        assert!(
            response.vcf.is_none() && response.error.is_some(),
            "{response:?}"
        );
        assert_eq!(reads.load(Ordering::SeqCst), 0, "{edit}");
    }
}

async fn assert_inverse_roundtrip(
    state: &AppState,
    input: &str,
    build: GenomeBuild,
    nc: &str,
    emitted: &str,
) {
    let outgoing = hgvs_to_vcf(
        State(state.clone()),
        Json(HgvsToVcfRequest {
            hgvs: input.into(),
            build,
        }),
    )
    .await
    .unwrap()
    .0;
    assert!(outgoing.error.is_none(), "{input}: {outgoing:?}");
    let record = outgoing.vcf.unwrap();
    // The forward handler accepts several names for one contig, so the round
    // trip alone does not show which one was emitted.
    assert_eq!(record.chrom, emitted, "{input}");
    let incoming = vcf_to_hgvs(
        State(state.clone()),
        Json(VcfToHgvsRequest {
            chrom: record.chrom,
            pos: record.pos,
            ref_allele: record.ref_allele,
            alt: record.alt,
            build,
            transcript: None,
        }),
    )
    .await
    .unwrap()
    .0;
    assert!(incoming.error.is_none(), "{input}: {incoming:?}");
    assert_eq!(
        incoming.hgvs_g.as_deref(),
        Some(format!("{nc}:g.8_9insAG").as_str())
    );
}

#[tokio::test]
async fn emitted_nc_and_typed_labels_roundtrip_through_both_handlers() {
    for (build, reference_build, nc, assembly, alias) in [
        (
            GenomeBuild::GRCh37,
            ReferenceBuild::GRCh37,
            "NC_000001.10",
            "GRCh37",
            "hg19",
        ),
        (
            GenomeBuild::GRCh38,
            ReferenceBuild::GRCh38,
            "NC_000001.11",
            "GRCh38",
            "hg38",
        ),
    ] {
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.10", GENOME);
        provider.add_genomic_sequence("NC_000001.11", GENOME);
        let mut tx = (*state_on_build(true, true, reference_build)
            .reference
            .unwrap()
            .get_transcript("NM_PLUS.1")
            .unwrap())
        .clone();
        tx.chromosome = Some(nc.into());
        provider.add_transcript(tx.clone());
        let mut state = state(false, false);
        state.reference = Some(Arc::new(provider));
        state.cdot = Some(Arc::new(CdotMapper::from_transcripts_with_build(
            [&tx],
            build.as_str(),
        )));
        let typed = format!("{assembly}(chr1)");
        let aliased = format!("{alias}(1)");
        for (input, emitted) in [
            ("NM_PLUS.1:c.6_7insAG".to_string(), nc),
            ("NM_PLUS.1:n.8_9insAG".to_string(), nc),
            (format!("{typed}:g.8_9insAG"), typed.as_str()),
            (format!("{aliased}:g.8_9insAG"), aliased.as_str()),
        ] {
            assert_inverse_roundtrip(&state, &input, build, nc, emitted).await;
        }
    }
}

#[tokio::test]
async fn typed_genomic_mismatched_builds_and_unknown_aliases_decline_with_both_records_present() {
    let mut provider = JsonProvider::new();
    provider.add_genomic_sequence("NC_000001.10", GENOME);
    provider.add_genomic_sequence("NC_000001.11", GENOME);
    let mut state = state(false, false);
    state.reference = Some(Arc::new(provider));
    for (assembly, build) in [
        ("GRCh37", GenomeBuild::GRCh38),
        ("hg19", GenomeBuild::GRCh38),
        ("GRCh38", GenomeBuild::GRCh37),
        ("hg38", GenomeBuild::GRCh37),
    ] {
        let response = hgvs_to_vcf(
            State(state.clone()),
            Json(HgvsToVcfRequest {
                hgvs: format!("{assembly}(chr1):g.8_9insAG"),
                build,
            }),
        )
        .await
        .unwrap()
        .0;
        assert!(response.vcf.is_none(), "{response:?}");
        assert_eq!(
            response.error.as_deref(),
            Some("Genomic accession does not match the requested genome build")
        );
    }
    for chromosome in ["chrchr1", "chrchrX", "unrecognized1"] {
        let response = convert(&state, &format!("GRCh38({chromosome}):g.8_9insAG")).await;
        assert!(
            response.vcf.is_none() && response.error.is_some(),
            "{response:?}"
        );
    }
    for (chrom, build) in [
        ("NC_000001.10", GenomeBuild::GRCh38),
        ("NC_000001.11", GenomeBuild::GRCh37),
        ("GRCh37(chr1)", GenomeBuild::GRCh38),
        ("hg19(chr1)", GenomeBuild::GRCh38),
        ("GRCh38(chr1)", GenomeBuild::GRCh37),
        ("hg38(chr1)", GenomeBuild::GRCh37),
        ("NC_999999.1", GenomeBuild::GRCh38),
        ("chrchr1", GenomeBuild::GRCh38),
    ] {
        let response = vcf_to_hgvs(
            State(state.clone()),
            Json(VcfToHgvsRequest {
                chrom: chrom.into(),
                pos: 8,
                ref_allele: "A".into(),
                alt: "AAG".into(),
                build,
                transcript: None,
            }),
        )
        .await
        .unwrap()
        .0;
        assert!(response.hgvs_g.is_none(), "{response:?}");
        assert_eq!(response.error, Some(format!("Unknown chromosome: {chrom}")));
    }
}

#[tokio::test]
async fn projection_read_limit_precedes_provider_allocations() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    struct CountingProvider {
        inner: JsonProvider,
        reads: Arc<AtomicUsize>,
    }
    impl ReferenceProvider for CountingProvider {
        // The fixture records carry their own (deposited) sequences.
        fn has_deposited_transcript_sequence(&self, id: &str) -> bool {
            self.inner.has_deposited_transcript_sequence(id)
        }
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, ferro_hgvs::FerroError> {
            self.inner.get_transcript(id)
        }
        fn get_sequence(
            &self,
            _: &str,
            start: u64,
            end: u64,
        ) -> Result<String, ferro_hgvs::FerroError> {
            let length = end.checked_sub(start).expect("ordered provider interval");
            assert!(
                length <= 16,
                "oversized request reached the allocating backend"
            );
            self.reads.fetch_add(1, Ordering::SeqCst);
            Ok("A".repeat(length as usize))
        }
        fn get_genomic_sequence_exact(
            &self,
            id: &str,
            start: u64,
            end: u64,
        ) -> Result<String, ferro_hgvs::FerroError> {
            assert_eq!(id, "NC_000001.11");
            self.get_sequence(id, start, end)
        }
    }
    for length in [16, 1_000_001] {
        let tx = Transcript::new(
            "NM_LARGE.1".into(),
            None,
            Strand::Plus,
            Some("A".repeat(length as usize)),
            Some(1),
            Some(length),
            vec![Exon::with_genomic(1, 1, length, 1, length)],
            Some("chr1".into()),
            Some(1),
            Some(length),
            ReferenceBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        );
        let mut provider = JsonProvider::new();
        provider.add_transcript(tx.clone());
        let reads = Arc::new(AtomicUsize::new(0));
        let mut state = state(false, false);
        state.cdot = Some(Arc::new(CdotMapper::from_transcripts_with_build(
            [&tx],
            "GRCh38",
        )));
        state.reference = Some(Arc::new(CountingProvider {
            inner: provider,
            reads: reads.clone(),
        }));
        for input in ["NM_LARGE.1:c.5A>G", "NM_LARGE.1:n.5A>G"] {
            reads.store(0, Ordering::SeqCst);
            let response = convert(&state, input).await;
            if length == 16 {
                assert!(response.error.is_none(), "{response:?}");
                let record = response.vcf.expect(input);
                assert_eq!(
                    (
                        record.chrom.as_str(),
                        record.pos,
                        record.ref_allele.as_str(),
                        record.alt.as_str(),
                        record.build.as_str(),
                    ),
                    ("chr1", 5, "A", "G", "GRCh38"),
                    "{input}"
                );
                assert!(reads.load(Ordering::SeqCst) > 0);
            } else {
                assert!(response.vcf.is_none(), "{response:?}");
                assert_eq!(
                    response.error.as_deref(),
                    Some("HGVS description cannot be converted to a single VCF record with the available reference data"),
                    "{input}"
                );
                assert_eq!(reads.load(Ordering::SeqCst), 0);
            }
        }
    }
}

#[tokio::test]
async fn provider_only_ng_lrg_lookup_uses_request_build_and_retains_parent_frame() {
    use ferro_hgvs::reference::GenomicPlacement;
    /// After 10 `T`, one copy of `GENOME` and 6 more `T`.
    const PARENT_START_38: u64 = 10 + GENOME.len() as u64 + 6 + 1;
    let mut failures = Vec::new();
    for default_build in [ReferenceBuild::GRCh37, ReferenceBuild::GRCh38] {
        for known_build in [true, false] {
            let mut provider = JsonProvider::new();
            provider.add_genomic_sequence("NC_000001.10", GENOME);
            provider.add_genomic_sequence("NC_000001.11", format!("{}{}", "T".repeat(20), GENOME));
            for parent in ["NG_900001.1", "LRG_9001"] {
                // The two builds place the parent at different offsets, so a
                // record read from the other build's placement shows.
                provider.add_genomic_sequence(
                    parent,
                    format!("{}{GENOME}{}{GENOME}", "T".repeat(10), "T".repeat(6)),
                );
            }
            for (rb, build, nc, start) in [
                (ReferenceBuild::GRCh37, "GRCh37", "NC_000001.10", 1),
                (ReferenceBuild::GRCh38, "GRCh38", "NC_000001.11", 21),
            ] {
                let tx = Transcript::new(
                    "NM_PARENT.1".into(),
                    None,
                    Strand::Plus,
                    Some(GENOME.into()),
                    Some(1),
                    Some(24),
                    vec![Exon::with_genomic(1, 1, 24, start, start + 23)],
                    Some("chr1".into()),
                    Some(start),
                    Some(start + 23),
                    if known_build {
                        rb
                    } else {
                        ReferenceBuild::Unknown
                    },
                    ManeStatus::None,
                    None,
                    None,
                );
                provider.add_transcript_on_build(build, tx.clone());
                if rb == default_build {
                    provider.add_transcript(tx);
                }
                for parent in ["NG_900001.1", "LRG_9001"] {
                    provider.add_genomic_placement(
                        parent,
                        GenomicPlacement {
                            nc: ferro_hgvs::parse_hgvs(&format!("{nc}:g.1A>G"))
                                .unwrap()
                                .accession()
                                .unwrap()
                                .clone(),
                            parent_start: if rb == ReferenceBuild::GRCh37 {
                                11
                            } else {
                                PARENT_START_38
                            },
                            nc_start: start,
                            nc_end: start + 23,
                            strand: Strand::Plus,
                            gaps: vec![],
                        },
                    );
                }
            }
            provider.add_genomic_placement(
                "NG_900002.1",
                GenomicPlacement {
                    nc: ferro_hgvs::parse_hgvs("NC_000002.12:g.1A>G")
                        .unwrap()
                        .accession()
                        .unwrap()
                        .clone(),
                    parent_start: 1,
                    nc_start: 1,
                    nc_end: 24,
                    strand: Strand::Plus,
                    gaps: vec![],
                },
            );
            let mut state = state(false, false);
            state.reference = Some(Arc::new(provider));
            for (build, pos) in [
                (GenomeBuild::GRCh37, 18),
                (GenomeBuild::GRCh38, PARENT_START_38 + 7),
            ] {
                for parent in ["NG_900001.1", "LRG_9001"] {
                    for edit in ["c.8_9insAG", "n.8_9insAG"] {
                        let input = format!("{parent}(NM_PARENT.1):{edit}");
                        let response = hgvs_to_vcf(
                            State(state.clone()),
                            Json(HgvsToVcfRequest {
                                hgvs: input.clone(),
                                build,
                            }),
                        )
                        .await
                        .unwrap()
                        .0;
                        // On a chromosome name, a record that names no build is
                        // refused rather than read on the requested one.
                        let good = if !known_build {
                            response.vcf.is_none()
                                && response
                                    .error
                                    .as_deref()
                                    .is_some_and(|e| e.contains("not established"))
                        } else {
                            response.error.is_none()
                                && response.vcf.as_ref().is_some_and(|r| {
                                    (
                                        r.chrom.as_str(),
                                        r.build.as_str(),
                                        r.pos,
                                        r.ref_allele.as_str(),
                                        r.alt.as_str(),
                                    ) == (parent, build.as_str(), pos, "A", "AAG")
                                })
                        };
                        if !good {
                            failures.push(format!("default={default_build:?} known={known_build} {build:?} {input}: {response:?}"));
                        }
                    }
                }
                let response = hgvs_to_vcf(
                    State(state.clone()),
                    Json(HgvsToVcfRequest {
                        hgvs: "NG_900002.1(NM_PARENT.1):c.8_9insAG".into(),
                        build,
                    }),
                )
                .await
                .unwrap()
                .0;
                assert!(
                    response.vcf.is_none() && response.error.is_some(),
                    "{response:?}"
                );
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[tokio::test]
async fn forward_handler_preserves_legitimate_sex_and_mitochondrial_aliases() {
    let state = state(false, false);
    for (build, assembly, x, y) in [
        (GenomeBuild::GRCh37, "GRCh37", "NC_000023.10", "NC_000024.9"),
        (
            GenomeBuild::GRCh38,
            "GRCh38",
            "NC_000023.11",
            "NC_000024.10",
        ),
    ] {
        for (alias, nc) in [
            ("M", "NC_012920.1"),
            ("12920", "NC_012920.1"),
            ("chr12920", "NC_012920.1"),
            ("chrMT", "NC_012920.1"),
            ("MT", "NC_012920.1"),
            ("chrM", "NC_012920.1"),
            ("23", x),
            ("chr23", x),
            ("X", x),
            ("chrX", x),
            ("24", y),
            ("chr24", y),
            ("Y", y),
            ("chrY", y),
        ] {
            for chrom in [alias.to_string(), format!("{assembly}({alias})")] {
                let response = vcf_to_hgvs(
                    State(state.clone()),
                    Json(VcfToHgvsRequest {
                        chrom: chrom.clone(),
                        pos: 8,
                        ref_allele: "A".into(),
                        alt: "G".into(),
                        build,
                        transcript: None,
                    }),
                )
                .await
                .unwrap()
                .0;
                assert!(response.error.is_none(), "{chrom} {build:?}: {response:?}");
                assert_eq!(response.hgvs_g, Some(format!("{nc}:g.8A>G")));
            }
        }
    }
}

#[tokio::test]
async fn provider_only_lookup_preserves_variant_aware_override_dispatch() {
    struct VariantOnly(JsonProvider);
    impl ReferenceProvider for VariantOnly {
        fn has_deposited_transcript_sequence(&self, id: &str) -> bool {
            self.0.has_deposited_transcript_sequence(id)
        }
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, ferro_hgvs::FerroError> {
            Err(ferro_hgvs::FerroError::ReferenceNotFound { id: id.into() })
        }
        fn get_transcript_for_variant(
            &self,
            variant: &ferro_hgvs::HgvsVariant,
        ) -> Result<Arc<Transcript>, ferro_hgvs::FerroError> {
            let accession = variant.accession().unwrap();
            assert_eq!(
                accession
                    .genomic_context
                    .as_deref()
                    .unwrap()
                    .assembly
                    .as_deref(),
                Some("GRCh38")
            );
            self.0.get_transcript(&accession.transcript_accession())
        }
        fn get_sequence(
            &self,
            id: &str,
            start: u64,
            end: u64,
        ) -> Result<String, ferro_hgvs::FerroError> {
            self.0.get_sequence(id, start, end)
        }
        fn get_genomic_sequence_exact(
            &self,
            id: &str,
            start: u64,
            end: u64,
        ) -> Result<String, ferro_hgvs::FerroError> {
            self.0.get_genomic_sequence_exact(id, start, end)
        }
    }
    let mut provider = JsonProvider::new();
    let tx = (*state(true, true)
        .reference
        .unwrap()
        .get_transcript("NM_PLUS.1")
        .unwrap())
    .clone();
    provider.add_transcript(tx);
    provider.add_genomic_sequence("NC_000001.11", GENOME);
    let mut state = state(false, false);
    state.reference = Some(Arc::new(VariantOnly(provider)));
    for input in ["NM_PLUS.1:c.6_7insAG", "GRCh38(chr1)(NM_PLUS.1):n.8_9insAG"] {
        assert_record(&state, input, (8, "A", "AAG")).await;
    }
}

/// A transcript REF is checked only against a deposited transcript sequence.
/// Bases rebuilt from the genome through cdot would always match a REF copied
/// from the genome, so they cannot vouch for the transcript claim.
#[tokio::test]
async fn authored_transcript_references_need_a_deposited_sequence() {
    use ferro_hgvs::reference::MultiFastaProvider;

    let genome = "ACGTACGTACGT";
    // Deposited, and differing from the genome at c.1 (C, not A).
    let deposited = "CCGTACGTACGT";
    let dir = crate::issue_2342_exact_genomic_reference::indexed_reference(&[
        ("NM_DEP.1", deposited),
        ("NC_000001.11", genome),
    ]);
    let row = serde_json::json!({
        "gene_name": "TEST", "start_codon": 0, "stop_codon": 12,
        "genome_builds": {"GRCh38": {"contig": "NC_000001.11", "strand": "+",
            "exons": [[0, 12, 1, 0, 12, "M12"]]}}
    });
    let cdot = serde_json::json!({"transcripts": {"NM_DEP.1": row, "NM_SYNTH.1": row}});
    let cdot_path = dir.path().join("cdot.json");
    std::fs::write(&cdot_path, cdot.to_string()).unwrap();
    let mut state = state(false, false);
    state.reference = Some(Arc::new(
        MultiFastaProvider::with_cdot(dir.path().join("genome.fa"), &cdot_path).unwrap(),
    ));
    state.cdot = Some(Arc::new(
        CdotMapper::from_reader(cdot.to_string().as_bytes()).unwrap(),
    ));

    // Rebuilt from the genome: declined, whether or not the REF matches it.
    for hgvs in [
        "NM_SYNTH.1:c.1A>T",
        "NM_SYNTH.1:n.1A>T",
        "NM_SYNTH.1:c.1C>T",
        "NM_SYNTH.1:c.1_2delAC",
    ] {
        let response = convert(&state, hgvs).await;
        assert!(response.vcf.is_none(), "{hgvs}: {response:?}");
        assert_eq!(
            response.error.as_deref(),
            Some(
                "Authored transcript reference bases cannot be checked: the reference has no \
                 deposited sequence for this transcript version"
            ),
            "{hgvs}"
        );
    }
    // No authored REF: still converted from the rebuilt transcript.
    let response = convert(&state, "NM_SYNTH.1:c.1_2insT").await;
    assert!(response.error.is_none(), "{response:?}");

    // Deposited: the transcript REF is checked against its own bases, and the
    // VCF REF is the genome's.
    let response = convert(&state, "NM_DEP.1:c.1C>T").await;
    assert!(response.error.is_none(), "{response:?}");
    let record = response.vcf.unwrap();
    assert_eq!(
        (record.pos, record.ref_allele.as_str(), record.alt.as_str()),
        (1, "A", "T")
    );
    let response = convert(&state, "NM_DEP.1:c.1A>T").await;
    assert!(response.vcf.is_none(), "{response:?}");
    assert_eq!(
        response.error.as_deref(),
        Some("Authored reference bases do not match the selected reference")
    );
}

/// A REF checked against a deposited transcript says nothing about the genome
/// base, so a validated substitution needs the genomic record.
#[tokio::test]
async fn a_validated_transcript_substitution_needs_the_genomic_reference() {
    let without_genome = state(false, true);
    for hgvs in ["NM_PLUS.1:c.6A>G", "NM_PLUS.1:n.8A>G", "NM_MINUS.1:c.15T>C"] {
        let response = convert(&without_genome, hgvs).await;
        assert!(response.vcf.is_none(), "{hgvs}: {response:?}");
        assert_eq!(
            response.error.as_deref(),
            Some("Reference sequence or transcript unavailable for HGVS to VCF conversion"),
            "{hgvs}"
        );
    }
    // With the genome present the same requests convert.
    assert_record(&state(true, true), "NM_PLUS.1:c.6A>G", (8, "A", "G")).await;
}

/// The chromosome-start deletion reads REF as reference bases, so a REF that
/// is not literal is refused before its padding is matched.
#[tokio::test]
async fn chromosome_start_deletion_requires_a_literal_reference() {
    let state = state(true, false);
    for (reference, expected) in [("*G", None), ("CG", Some("NC_000001.11:g.1del"))] {
        let response = vcf_to_hgvs(
            State(state.clone()),
            Json(VcfToHgvsRequest {
                chrom: "NC_000001.11".into(),
                pos: 1,
                ref_allele: reference.into(),
                alt: "G".into(),
                build: GenomeBuild::GRCh38,
                transcript: None,
            }),
        )
        .await
        .unwrap()
        .0;
        assert_eq!(
            response.hgvs_g.as_deref(),
            expected,
            "{reference}: {response:?}"
        );
        if expected.is_none() {
            assert_eq!(
                response.error.as_deref(),
                Some("REF must contain only literal nucleotide bases (A, C, G, T, N)")
            );
        }
    }
}

/// VCF alleles are on the genomic plus strand; a minus-strand transcript's
/// `c.` substitution names their complements.
#[tokio::test]
async fn transcript_substitution_alleles_follow_the_transcript_strand() {
    let state = state(true, true);
    for (transcript, expected) in [
        ("NM_PLUS.1", "NM_PLUS.1:c.6A>G"),
        ("NM_MINUS.1", "NM_MINUS.1:c.15T>C"),
    ] {
        let response = vcf_to_hgvs(
            State(state.clone()),
            Json(VcfToHgvsRequest {
                chrom: "NC_000001.11".into(),
                pos: 8,
                ref_allele: "A".into(),
                alt: "G".into(),
                build: GenomeBuild::GRCh38,
                transcript: Some(transcript.into()),
            }),
        )
        .await
        .unwrap()
        .0;
        assert_eq!(response.hgvs_g.as_deref(), Some("NC_000001.11:g.8A>G"));
        assert_eq!(
            response.hgvs_c.as_deref(),
            Some(expected),
            "{transcript}: {response:?}"
        );
        // The emitted description converts back to the same record.
        assert_record(&state, expected, (8, "A", "G")).await;
    }
}

/// `NC_012920.1` is the mitochondrial contig on both builds. A transcript found
/// on the requested build is projected on that build, not on the one a shared
/// accession is read as by default.
#[tokio::test]
async fn a_mitochondrial_transcript_is_projected_on_the_requested_build() {
    for (reference_build, build) in [
        (ReferenceBuild::GRCh37, GenomeBuild::GRCh37),
        (ReferenceBuild::GRCh38, GenomeBuild::GRCh38),
    ] {
        for with_cdot in [true, false] {
            for contig in ["chrM", "NC_012920.1"] {
                let mut tx = (*state_on_build(true, true, reference_build)
                    .reference
                    .unwrap()
                    .get_transcript("NM_PLUS.1")
                    .unwrap())
                .clone();
                tx.chromosome = Some(contig.into());
                let mut provider = JsonProvider::new();
                provider.add_genomic_sequence("NC_012920.1", GENOME);
                provider.add_transcript(tx.clone());
                let mut state = state(false, false);
                state.reference = Some(Arc::new(provider));
                state.cdot = with_cdot.then(|| {
                    Arc::new(CdotMapper::from_transcripts_with_build(
                        [&tx],
                        build.as_str(),
                    ))
                });
                for input in ["NM_PLUS.1:c.6_7insAG", "NC_012920.1(NM_PLUS.1):c.6_7insAG"] {
                    let response = hgvs_to_vcf(
                        State(state.clone()),
                        Json(HgvsToVcfRequest {
                            hgvs: input.into(),
                            build,
                        }),
                    )
                    .await
                    .unwrap()
                    .0;
                    let record = response
                        .vcf
                        .as_ref()
                        .unwrap_or_else(|| panic!("{build:?} {contig} {input}: {response:?}"));
                    assert_eq!(
                        (
                            record.chrom.as_str(),
                            record.build.as_str(),
                            record.pos,
                            record.ref_allele.as_str(),
                            record.alt.as_str(),
                        ),
                        (contig, build.as_str(), 8, "A", "AAG"),
                        "{build:?} {contig} {input}"
                    );
                }
            }
        }
    }
}

/// A provider record that names no build is placed by an exact accession of the
/// requested build, but not by a chromosome name. The same `chr1` record was
/// placed at the same position on both builds.
#[tokio::test]
async fn a_provider_record_of_unknown_build_is_not_placed_by_a_chromosome_name() {
    for (contig, record_build, build, expected) in [
        (
            "chr1",
            ReferenceBuild::Unknown,
            GenomeBuild::GRCh37,
            Err("not established"),
        ),
        (
            "chr1",
            ReferenceBuild::Unknown,
            GenomeBuild::GRCh38,
            Err("not established"),
        ),
        ("chr1", ReferenceBuild::GRCh37, GenomeBuild::GRCh37, Ok(())),
        ("chr1", ReferenceBuild::GRCh38, GenomeBuild::GRCh38, Ok(())),
        (
            "NC_000001.10",
            ReferenceBuild::Unknown,
            GenomeBuild::GRCh37,
            Ok(()),
        ),
        (
            "NC_000001.11",
            ReferenceBuild::Unknown,
            GenomeBuild::GRCh38,
            Ok(()),
        ),
        (
            "NC_000001.11",
            ReferenceBuild::Unknown,
            GenomeBuild::GRCh37,
            Err("genome build"),
        ),
    ] {
        let case = format!("{contig} {record_build:?} on {build:?}");
        let mut tx = (*state_on_build(true, true, ReferenceBuild::GRCh38)
            .reference
            .unwrap()
            .get_transcript("NM_PLUS.1")
            .unwrap())
        .clone();
        tx.chromosome = Some(contig.into());
        tx.genome_build = record_build;
        let mut provider = JsonProvider::new();
        provider.add_genomic_sequence("NC_000001.10", GENOME);
        provider.add_genomic_sequence("NC_000001.11", GENOME);
        provider.add_transcript(tx);
        let mut state = state(false, false);
        state.reference = Some(Arc::new(provider));
        let response = hgvs_to_vcf(
            State(state),
            Json(HgvsToVcfRequest {
                hgvs: "NM_PLUS.1:c.6_7insAG".into(),
                build,
            }),
        )
        .await
        .unwrap()
        .0;
        match expected {
            Ok(()) => {
                let record = response
                    .vcf
                    .as_ref()
                    .unwrap_or_else(|| panic!("{case}: {response:?}"));
                assert_eq!(
                    (record.chrom.as_str(), record.build.as_str(), record.pos),
                    (contig, build.as_str(), 8),
                    "{case}"
                );
            }
            Err(message) => {
                assert!(response.vcf.is_none(), "{case}: {response:?}");
                assert!(
                    response
                        .error
                        .as_deref()
                        .is_some_and(|e| e.contains(message)),
                    "{case}: {response:?}"
                );
            }
        }
    }
}

/// The same rule for a FASTA provider, which labels a transcript with the build
/// it was asked for whether or not the cdot row named one.
#[tokio::test]
async fn a_fasta_provider_does_not_vouch_for_a_build_its_cdot_row_did_not_name() {
    use ferro_hgvs::reference::multi_fasta::MultiFastaProvider;
    let genome = GENOME.replace('N', "A");
    for (contig, named, placed) in [
        ("chr1", false, false),
        ("chr1", true, true),
        ("NC_000001.11", false, true),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("genome.fna");
        let (mut records, mut index) = (String::new(), String::new());
        for id in ["NC_000001.11", "NM_FLAT.1"] {
            records.push_str(&format!(">{id}\n"));
            let (length, offset) = (genome.len(), records.len());
            index.push_str(&format!(
                "{id}\t{length}\t{offset}\t{length}\t{}\n",
                length + 1
            ));
            records.push_str(&format!("{genome}\n"));
        }
        std::fs::write(&fasta, records).unwrap();
        std::fs::write(dir.path().join("genome.fna.fai"), index).unwrap();
        let mut row = serde_json::json!({
            "contig": contig, "strand": "+", "exons": [[1, 25, 0, 24]],
            "cds_start": 2, "cds_end": 23,
        });
        if named {
            row["genome_build"] = "GRCh38".into();
        }
        let cdot = dir.path().join("cdot.json");
        std::fs::write(
            &cdot,
            serde_json::json!({"transcripts": {"NM_FLAT.1": row}}).to_string(),
        )
        .unwrap();
        let mut state = state(false, false);
        state.reference = Some(Arc::new(
            MultiFastaProvider::with_cdot(&fasta, &cdot).unwrap(),
        ));
        let response = convert(&state, "NM_FLAT.1:c.6_7insAG").await;
        assert_eq!(
            response.vcf.is_some(),
            placed,
            "{contig} named={named}: {response:?}"
        );
        if !placed {
            assert!(
                response
                    .error
                    .as_deref()
                    .is_some_and(|e| e.contains("not established")),
                "{response:?}"
            );
        }
    }
}
