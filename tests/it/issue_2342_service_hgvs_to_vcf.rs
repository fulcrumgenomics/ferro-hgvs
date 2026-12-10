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
use ferro_hgvs::service::handlers::vcf_convert::hgvs_to_vcf;
use ferro_hgvs::service::server::{AppState, HealthCache};
use ferro_hgvs::service::tools::ToolManager;
use ferro_hgvs::service::types::{GenomeBuild, HgvsToVcfRequest, HgvsToVcfResponse};
use std::sync::Arc;

const GENOME: &str = "ACGTTGCACTGATCGANCGTACGA";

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
    use ferro_hgvs::FerroError;
    struct Provider {
        inner: JsonProvider,
        genomic: ProjectionReadMode,
        transcript: ProjectionReadMode,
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
        fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
            assert_eq!(id, "NM_READFAIL.1");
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
    state.reference = Some(Arc::new(Provider {
        inner: provider,
        genomic,
        transcript,
    }));
    state
}

#[tokio::test]
async fn attempted_projection_reads_cannot_fall_back_to_successful_wrong_coordinates() {
    use ProjectionReadMode::{Good, Io, Missing, Short};
    // All modes retain working short allele/anchor reads. Missing therefore
    // means unavailable exon data in an existing record, not an absent record.
    let mut failures = Vec::new();
    for genomic in [Good, Io, Short, Missing] {
        for transcript in [Good, Io, Short, Missing] {
            let state = realignment_failure_state(genomic, transcript);
            for (edit, expected) in [("5del", (6, "CG", "C")), ("5G>T", (7, "G", "T"))] {
                for axis in ["c", "n"] {
                    let input = format!("NM_READFAIL.1:{axis}.{edit}");
                    let response = convert(&state, &input).await;
                    if genomic == Good && transcript == Good {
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
async fn absent_optional_record_keeps_authored_substitutions_but_not_fetch_dependent_edits() {
    use ProjectionReadMode::{Absent, Good};
    for transcript in [Good, Absent] {
        let state = realignment_failure_state(Absent, transcript);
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
        let state = realignment_failure_state(ProjectionReadMode::Absent, transcript);
        for axis in ["c", "n"] {
            let response = convert(&state, &format!("NM_READFAIL.1:{axis}.5G>T")).await;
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
                                    ) == ("chr1", build.as_str(), pos, "A", alt)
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
async fn chromosome_start_uses_library_refusal_not_a_fake_anchor() {
    let state = state(true, false);
    let response = convert(&state, "NC_000001.11:g.1delA").await;
    assert!(response.vcf.is_none(), "{response:?}");
    assert_eq!(response.error.as_deref(), Some("HGVS coordinates cannot be represented as a VCF record (including a missing preceding anchor at chromosome start)"));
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
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            self.inner.get_transcript(id)
        }
        fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
            self.inner.get_sequence(id, start, end)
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
    let mut accepted = Vec::new();
    for input in [
        "NM_PLUS.1:c.qterA>G",
        "NM_PLUS.1:c.pterA>G",
        "NM_PLUS.1:c.*7A>G",
    ] {
        let response = convert(&state, input).await;
        if response.vcf.is_some() || response.error.is_none() {
            accepted.push(input);
        }
    }
    assert!(accepted.is_empty(), "length-derived records: {accepted:?}");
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
