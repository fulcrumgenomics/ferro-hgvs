//! `/api/v1/vcf-to-hgvs` describes a record with the library's g. edit
//! builder and `VcfToHgvsConverter` (#2303).
//!
//! The expected values are derived by hand from the fixtures below. The g.
//! descriptions are also compared with `vcf_to_genomic_hgvs` for the same
//! record.
//!
//! The transcripts are built in code. `NM_PLUS.1` is on the plus strand with
//! exons g.1000-1009 and g.1020-1029 and its CDS starting at transcript base 3,
//! so c.1 is g.1002, g.1009 is c.8 and the last CDS base, c.15, is g.1026.
//! `NM_MINUS.1` covers the same genomic span on the minus strand, so
//! transcript base 1 is g.1029 and c.1 is g.1027.

#![cfg(feature = "dev")]

use axum::{extract::State, response::Json};
use ferro_hgvs::data::cdot::{CdotMapper, CdotTranscript, CigarOp};
use ferro_hgvs::reference::transcript::GenomeBuild as LibGenomeBuild;
use ferro_hgvs::reference::Strand;
use ferro_hgvs::service::config::ServiceConfig;
use ferro_hgvs::service::handlers::vcf_convert::{hgvs_to_vcf, vcf_to_hgvs};
use ferro_hgvs::service::server::{AppState, HealthCache};
use ferro_hgvs::service::tools::ToolManager;
use ferro_hgvs::service::types::{
    GenomeBuild, HgvsToVcfRequest, VcfToHgvsRequest, VcfToHgvsResponse,
};
use ferro_hgvs::vcf::{vcf_to_genomic_hgvs, VcfRecord};
use std::sync::Arc;

const PLUS: &str = "NM_PLUS.1";
const MINUS: &str = "NM_MINUS.1";

/// The plus-strand exon table of `NM_PLUS.1`.
const PLUS_EXONS: [[u64; 4]; 2] = [[1000, 1010, 0, 10], [1020, 1030, 10, 20]];

fn cdot_transcript(strand: Strand, exons: Vec<[u64; 4]>) -> CdotTranscript {
    CdotTranscript {
        cds_start_incomplete: false,
        gene_name: Some("TESTGENE".to_string()),
        contig: "NC_000007.14".to_string(),
        strand,
        exons,
        cds_start: Some(2),
        cds_end: Some(17),
        gene_id: None,
        protein: Some("NP_TEST.1".to_string()),
        exon_cigars: Vec::new(),
    }
}

fn state() -> AppState {
    let mut cdot = CdotMapper::from_transcripts_with_build(std::iter::empty(), "GRCh38");
    let plus = || cdot_transcript(Strand::Plus, PLUS_EXONS.to_vec());
    cdot.add_transcript(PLUS.to_string(), plus());
    cdot.add_transcript(
        MINUS.to_string(),
        cdot_transcript(
            Strand::Minus,
            vec![[1020, 1030, 0, 10], [1000, 1010, 10, 20]],
        ),
    );
    // The same layout under identifiers that are not RefSeq transcript
    // accessions, or that a client may send without their version.
    for id in ["ENST00000367770.5", "U43746.1", "CUSTOM_TX"] {
        cdot.add_transcript(id.to_string(), plus());
    }
    // No CDS: described on n.
    cdot.add_transcript(
        "CUSTOM_NC".to_string(),
        CdotTranscript {
            cds_start: None,
            cds_end: None,
            protein: None,
            ..plus()
        },
    );
    // An incomplete CDS start (#972): also described on n.
    cdot.add_transcript(
        "NM_PARTIAL.1".to_string(),
        CdotTranscript {
            cds_start_incomplete: true,
            ..plus()
        },
    );
    // No exon alignment at all.
    cdot.add_transcript(
        "NM_EMPTY.1".to_string(),
        CdotTranscript {
            exons: Vec::new(),
            ..plus()
        },
    );
    // Exon 1 aligns with a 2-base genome-only gap: g.1005-1006 have no
    // transcript base, so the exon is 12 genome bases for 10 transcript bases.
    // Exon 2 is ungapped.
    cdot.add_transcript(
        "NM_GAP.1".to_string(),
        CdotTranscript {
            exons: vec![[1000, 1012, 0, 10], [1020, 1030, 10, 20]],
            exon_cigars: vec![
                Some(vec![
                    CigarOp::Match(5),
                    CigarOp::Deletion(2),
                    CigarOp::Match(5),
                ]),
                None,
            ],
            ..plus()
        },
    );
    AppState {
        tool_manager: Arc::new(ToolManager::empty()),
        config: Arc::new(ServiceConfig::default()),
        cdot: Some(Arc::new(cdot)),
        reference: None,
        liftover: None,
        health_cache: HealthCache::default(),
    }
}

/// The response for a record on `chrom` under `build`.
async fn convert_on(
    chrom: &str,
    build: GenomeBuild,
    pos: u64,
    reference: &str,
    alt: &str,
    transcript: Option<&str>,
) -> VcfToHgvsResponse {
    convert_with_state(state(), chrom, build, pos, reference, alt, transcript).await
}

async fn convert_with_state(
    state: AppState,
    chrom: &str,
    build: GenomeBuild,
    pos: u64,
    reference: &str,
    alt: &str,
    transcript: Option<&str>,
) -> VcfToHgvsResponse {
    let request = VcfToHgvsRequest {
        chrom: chrom.to_string(),
        pos,
        ref_allele: reference.to_string(),
        alt: alt.to_string(),
        build,
        transcript: transcript.map(str::to_string),
    };
    match vcf_to_hgvs(State(state), Json(request)).await {
        Ok(Json(response)) => response,
        Err((status, _)) => panic!("{chrom}:{pos} {reference}>{alt}: HTTP {status}"),
    }
}

#[tokio::test]
async fn service_contig_aliases_retain_intronic_genomic_context() {
    for (accession, aliases) in [
        ("NC_000023.11", ["23", "chrX", "NC_000023.11"]),
        ("NC_000024.10", ["24", "chrY", "NC_000024.10"]),
        ("NC_012920.1", ["M", "chrMT", "NC_012920.1"]),
    ] {
        for contig in aliases {
            let mut state = state();
            let mut mapper = CdotMapper::from_transcripts_with_build(std::iter::empty(), "GRCh38");
            let mut tx = cdot_transcript(Strand::Plus, PLUS_EXONS.to_vec());
            tx.contig = contig.to_string();
            mapper.add_transcript(PLUS.to_string(), tx);
            state.cdot = Some(Arc::new(mapper));
            for chrom in aliases.into_iter().take(2) {
                let response = convert_with_state(
                    state.clone(),
                    chrom,
                    GenomeBuild::GRCh38,
                    1012,
                    "A",
                    "G",
                    Some(PLUS),
                )
                .await;
                assert_eq!(
                    response.hgvs_c,
                    Some(format!("{accession}({PLUS}):c.8+3A>G")),
                    "{chrom} / {contig}"
                );
                assert_eq!(response.vcf.chrom, chrom);
                assert_no_protein_without_reference(&response);
            }
        }
    }
}

/// A zero-padded chromosome name the service accepts (`chr07`) gives the same
/// intronic c. as `chr7`, with the genomic reference kept.
#[tokio::test]
async fn zero_padded_chromosome_keeps_intronic_genomic_context() {
    let expected = Some(format!("NC_000007.14({PLUS}):c.8+3A>G"));
    for chrom in ["chr7", "chr07"] {
        let response = convert_on(chrom, GenomeBuild::GRCh38, 1012, "A", "G", Some(PLUS)).await;
        assert_eq!(
            response.hgvs_g.as_deref(),
            Some("NC_000007.14:g.1012A>G"),
            "{chrom}"
        );
        assert_eq!(response.hgvs_c, expected, "{chrom}");
        assert_eq!(response.vcf.chrom, chrom);
    }
}

/// A cdot CDS start that overflows when shifted to 1-based (a 0-based
/// `u64::MAX`) is refused in `error` with the g. kept, not a panic. (An exon
/// transcript start of `u64::MAX` cannot match its genomic span, so the gap
/// guard refuses it first; `flat_coordinates` covers it directly.)
#[tokio::test]
async fn overflowing_cdot_coordinates_are_refused_in_error() {
    let plus = || cdot_transcript(Strand::Plus, PLUS_EXONS.to_vec());
    for (id, tx) in [(
        "NM_OVERFLOW_CDS.1",
        CdotTranscript {
            cds_start: Some(u64::MAX),
            ..plus()
        },
    )] {
        let mut state = state();
        let mut mapper = CdotMapper::from_transcripts_with_build(std::iter::empty(), "GRCh38");
        mapper.add_transcript(id.to_string(), tx);
        state.cdot = Some(Arc::new(mapper));
        let response =
            convert_with_state(state, "chr7", GenomeBuild::GRCh38, 1003, "A", "G", Some(id)).await;
        assert_eq!(
            response.hgvs_g.as_deref(),
            Some("NC_000007.14:g.1003A>G"),
            "{id}"
        );
        assert_eq!((response.hgvs_c, response.hgvs_p), (None, None), "{id}");
        let error = response
            .error
            .expect("an overflow must be refused in error");
        assert!(
            error.contains(id) && error.contains("coordinates"),
            "{id}: {error}"
        );
    }
}

#[tokio::test]
async fn cdot_chromosome_alias_requires_the_requested_build() {
    for primary in ["GRCh37", "GRCh38"] {
        let mut state = state();
        let mut mapper = CdotMapper::from_transcripts_with_build(std::iter::empty(), primary);
        let mut tx = cdot_transcript(Strand::Plus, PLUS_EXONS.to_vec());
        tx.contig = "chr7".to_string();
        mapper.add_transcript(PLUS.to_string(), tx);
        state.cdot = Some(Arc::new(mapper));
        for build in [GenomeBuild::GRCh37, GenomeBuild::GRCh38] {
            let response =
                convert_with_state(state.clone(), "chr7", build, 1003, "A", "G", Some(PLUS)).await;
            if build.as_str() == primary {
                assert_eq!(response.hgvs_c.as_deref(), Some("NM_PLUS.1:c.2A>G"));
                assert_no_protein_without_reference(&response);
            } else {
                assert_eq!(
                    (response.hgvs_c, response.hgvs_p),
                    (None, None),
                    "{primary} alignment / {build} request"
                );
                let error = response
                    .error
                    .expect("a build mismatch must explain the refusal");
                assert!(
                    error.contains(build.as_str()) && error.contains(PLUS),
                    "{error}"
                );
                let accession = match build {
                    GenomeBuild::GRCh37 => "NC_000007.13",
                    GenomeBuild::GRCh38 => "NC_000007.14",
                };
                assert_eq!(
                    response.hgvs_g,
                    Some(format!("{accession}:g.1003A>G")),
                    "{primary} alignment / {build} request"
                );
            }
        }
    }
}

/// Flat cdot rows (no `genome_builds`) are read through the JSON loader, whose
/// default build is a guess, not evidence. A row that names its build with
/// `genome_build` is placed on that build; a row that does not keeps an
/// unestablished build, so only an exact versioned contig accession can place
/// it, and a chromosome alias on such a row is refused with g. retained. The
/// same holds after the mapper round-trips through both cache formats.
#[tokio::test]
async fn flat_cdot_rows_need_an_established_build() {
    let flat = |contig: &str, build: Option<&str>| {
        let mut row = serde_json::json!({
            "contig": contig,
            "strand": "+",
            "exons": PLUS_EXONS,
            "cds_start": 2,
            "cds_end": 17,
            "protein": "NP_TEST.1",
        });
        if let Some(build) = build {
            row["genome_build"] = serde_json::json!(build);
        }
        row
    };
    let json = serde_json::json!({"transcripts": {
        "NM_FLAT_ALIAS.1": flat("chr7", None),
        "NM_FLAT_NC37.1": flat("NC_000007.13", None),
        "NM_FLAT_NC38.1": flat("NC_000007.14", None),
        "NM_LABELED37.1": flat("chr7", Some("GRCh37")),
        "NM_LABELED38.1": flat("chr7", Some("GRCh38")),
        // `hg19` is read as GRCh37.
        "NM_LABELED_HG19.1": flat("chr7", Some("hg19")),
    }})
    .to_string();
    // The reason a request on the other build (or, for the alias row, on
    // either build) is refused.
    const NOT_ESTABLISHED: &str = "is not established";
    const OTHER_CONTIG: &str = "is on NC_000007.1";
    const NO_ALIGNMENT: &str = "has no alignment on";
    // (transcript, builds it maps on, refusal reason elsewhere)
    let cases: [(&str, &[GenomeBuild], &str); 6] = [
        ("NM_FLAT_ALIAS.1", &[], NOT_ESTABLISHED),
        ("NM_FLAT_NC37.1", &[GenomeBuild::GRCh37], OTHER_CONTIG),
        ("NM_FLAT_NC38.1", &[GenomeBuild::GRCh38], OTHER_CONTIG),
        ("NM_LABELED37.1", &[GenomeBuild::GRCh37], NO_ALIGNMENT),
        ("NM_LABELED38.1", &[GenomeBuild::GRCh38], NO_ALIGNMENT),
        ("NM_LABELED_HG19.1", &[GenomeBuild::GRCh37], NO_ALIGNMENT),
    ];

    let dir = tempfile::tempdir().unwrap();
    let mut mappers = Vec::new();
    for default_build in ["GRCh37", "GRCh38"] {
        let loaded = CdotMapper::from_reader_with_build(json.as_bytes(), default_build).unwrap();
        let rkyv = dir.path().join(format!("{default_build}.rkyv"));
        loaded.to_rkyv_file(&rkyv).unwrap();
        let bincode = dir.path().join(format!("{default_build}.bin"));
        loaded.to_bincode_file(&bincode).unwrap();
        mappers.push((format!("{default_build} json"), loaded));
        mappers.push((
            format!("{default_build} rkyv"),
            CdotMapper::from_rkyv_file(&rkyv).unwrap(),
        ));
        mappers.push((
            format!("{default_build} bincode"),
            CdotMapper::from_bincode_file(&bincode).unwrap(),
        ));
    }
    mappers.push((
        "from_reader".to_string(),
        CdotMapper::from_reader(json.as_bytes()).unwrap(),
    ));

    let mut failures = Vec::new();
    for (label, mapper) in mappers {
        let mut state = state();
        state.cdot = Some(Arc::new(mapper));
        for (transcript, maps_on, reason) in cases {
            for build in [GenomeBuild::GRCh37, GenomeBuild::GRCh38] {
                let response = convert_with_state(
                    state.clone(),
                    "chr7",
                    build,
                    1003,
                    "A",
                    "G",
                    Some(transcript),
                )
                .await;
                let context = format!("{label}: {transcript} on {build:?}");
                let genomic = match build {
                    GenomeBuild::GRCh37 => "NC_000007.13:g.1003A>G",
                    GenomeBuild::GRCh38 => "NC_000007.14:g.1003A>G",
                };
                if response.hgvs_g.as_deref() != Some(genomic) {
                    failures.push(format!(
                        "{context}: expected g. {genomic}, got {:?}",
                        response.hgvs_g
                    ));
                }
                if maps_on.contains(&build) {
                    let expected = format!("{transcript}:c.2A>G");
                    // These fixtures have no sequence provider, so a mapped
                    // record has c. and no p.
                    if response.hgvs_c.as_deref() != Some(expected.as_str())
                        || response.hgvs_p.is_some()
                        || response.error.as_deref()
                            != Some("Protein prediction unavailable: reference provider is not configured")
                    {
                        failures.push(format!(
                            "{context}: expected {expected} and no p., got {:?} / {:?} / {:?}",
                            response.hgvs_c, response.hgvs_p, response.error
                        ));
                    }
                } else if response.hgvs_c.is_some()
                    || response.hgvs_p.is_some()
                    || !response
                        .error
                        .as_deref()
                        .is_some_and(|error| error.contains(transcript) && error.contains(reason))
                {
                    failures.push(format!(
                        "{context}: expected a refusal naming the transcript and {reason:?}, \
                         got {:?} / {:?} / {:?}",
                        response.hgvs_c, response.hgvs_p, response.error
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[tokio::test]
async fn alternate_build_uses_its_own_alignment_and_exact_version() {
    let json = serde_json::json!({"transcripts": {
        "NM_PLUS.1": {"start_codon": 2, "stop_codon": 17, "genome_builds": {
            "GRCh38": {"contig": "chr7", "strand": "+", "exons": [[1999, 2009, 1, 1, 10, "M10"], [2019, 2029, 2, 11, 20, "M10"]]},
            "GRCh37": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 1, 1, 10, "M10"], [1019, 1029, 2, 11, 20, "M10"]]}
        }},
        "NM_ALT.2": {"start_codon": 2, "stop_codon": 17, "genome_builds": {
            "GRCh37": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 1, 1, 10, "M10"], [1019, 1029, 2, 11, 20, "M10"]]}
        }},
        "NM_ALT.1": {"start_codon": 2, "stop_codon": 17, "genome_builds": {
            "GRCh38": {"contig": "chr7", "strand": "+", "exons": [[1999, 2009, 1, 1, 10, "M10"], [2019, 2029, 2, 11, 20, "M10"]]}
        }}
    }});
    let mut state = state();
    state.cdot = Some(Arc::new(
        CdotMapper::from_reader(json.to_string().as_bytes()).unwrap(),
    ));
    for id in [PLUS, "NM_ALT.2", "NM_ALT"] {
        let response = convert_with_state(
            state.clone(),
            "chr7",
            GenomeBuild::GRCh37,
            1003,
            "A",
            "G",
            Some(id),
        )
        .await;
        assert_eq!(
            response.hgvs_c,
            Some(format!("{id}:c.2A>G")),
            "{id}: {:?}",
            response.error
        );
        assert_no_protein_without_reference(&response);
    }
    let response = convert_with_state(
        state,
        "chr7",
        GenomeBuild::GRCh37,
        1003,
        "A",
        "G",
        Some("NM_ALT.1"),
    )
    .await;
    assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.13:g.1003A>G"));
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    assert!(response
        .error
        .expect("version mismatch")
        .contains("another version"));
}

/// Eager alternate-build fallback and deferred exact lookup may return
/// different records; coordinates must come from the named one.
#[tokio::test]
async fn versioned_request_consumes_deferred_exact_alignment() {
    let eager = serde_json::json!({"transcripts": {
        "NM_SELECT.2": {"start_codon": 0, "stop_codon": 10, "protein": "NP_EAGER.2", "genome_builds": {
            "GRCh37": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 1, 1, 10, "M10"]]}
        }}
    }});
    let exact = serde_json::json!({"transcripts": {
        "NM_SELECT.1": {"start_codon": 3, "stop_codon": 10, "protein": "NP_EXACT.1", "genome_builds": {
            "GRCh37": {"contig": "chr7", "strand": "+", "exons": [[998, 1008, 1, 1, 10, "M10"]]}
        }},
        "NM_DEFERRED.1": {"start_codon": 3, "stop_codon": 10, "protein": "NP_EXACT.1", "genome_builds": {
            "GRCh37": {"contig": "chr7", "strand": "+", "exons": [[998, 1008, 1, 1, 10, "M10"]]}
        }}
    }});
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("deferred.json");
    std::fs::write(&path, exact.to_string()).unwrap();
    let mut mapper = CdotMapper::from_reader(eager.to_string().as_bytes()).unwrap();
    mapper.defer_secondary_build("GRCh37", path);
    let mut state = state();
    state.cdot = Some(Arc::new(mapper));
    for (id, coding) in [
        ("NM_SELECT.1", "NM_SELECT.1:c.2A>G"),
        ("NM_SELECT.2", "NM_SELECT.2:c.4A>G"),
        ("NM_SELECT", "NM_SELECT:c.4A>G"),
        ("NM_DEFERRED.1", "NM_DEFERRED.1:c.2A>G"),
    ] {
        let response = convert_with_state(
            state.clone(),
            "chr7",
            GenomeBuild::GRCh37,
            1003,
            "A",
            "G",
            Some(id),
        )
        .await;
        assert_eq!(response.hgvs_c.as_deref(), Some(coding), "{id}");
        assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.13:g.1003A>G"));
        assert_no_protein_without_reference(&response);
    }
    let response = convert_with_state(
        state,
        "chr7",
        GenomeBuild::GRCh37,
        1003,
        "A",
        "G",
        Some("NM_SELECT.3"),
    )
    .await;
    assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.13:g.1003A>G"));
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    assert!(response
        .error
        .expect("missing version")
        .contains("another version"));
}

fn assert_no_protein_without_reference(response: &VcfToHgvsResponse) {
    assert!(response.hgvs_p.is_none());
    assert_eq!(
        response.error.as_deref(),
        Some("Protein prediction unavailable: reference provider is not configured")
    );
}

/// The response for a GRCh38 chr7 record.
async fn convert(
    pos: u64,
    reference: &str,
    alt: &str,
    transcript: Option<&str>,
) -> VcfToHgvsResponse {
    convert_on("chr7", GenomeBuild::GRCh38, pos, reference, alt, transcript).await
}

/// What `vcf_to_genomic_hgvs` gives the same GRCh38 chr7 record.
fn library_g(pos: u64, reference: &str, alt: &str) -> String {
    let record = VcfRecord::new(
        "chr7".to_string(),
        pos,
        reference.to_string(),
        vec![alt.to_string()],
    )
    .with_genome_build(LibGenomeBuild::GRCh38);
    vcf_to_genomic_hgvs(&record, 0)
        .expect("the library describes the record")
        .to_string()
}

/// POS, REF, ALT, then the expected g. and c.; these fixtures have no sequence provider.
type Row = (u64, &'static str, &'static str, &'static str, &'static str);

/// The g. and c. of each record on `NM_PLUS.1`. The rows are the issue's
/// table moved onto the fixture: multi-base REF, an anchor trimmed from
/// either end, mixed case, `REF == ALT`, an insertion and a deletion.
#[tokio::test]
async fn genomic_coding_and_protein_descriptions() {
    let cases: [Row; 9] = [
        // A multi-base delins names its whole span.
        (1003, "ATG", "CCA", "g.1003_1005delinsCCA", "c.2_4delinsCCA"),
        // A shared prefix is trimmed; the deletion is the two bases after it.
        (1003, "ATGC", "AT", "g.1005_1006del", "c.4_5del"),
        // Shared prefix and suffix: one substituted base.
        (1003, "ATG", "ACG", "g.1004T>C", "c.3T>C"),
        // Mixed case is folded, and the deletion is the base after the anchor.
        (1003, "aT", "A", "g.1004del", "c.3del"),
        // A case-only difference is no change, so there is no p. position.
        (1003, "a", "A", "g.1003A=", "c.2A="),
        // Lower-case bases are emitted upper case.
        (1003, "a", "g", "g.1003A>G", "c.2A>G"),
        // `REF == ALT` is an identity, not an empty result, and has no p.
        (1003, "A", "A", "g.1003A=", "c.2A="),
        // An anchored insertion names both flanking bases on c. too.
        (1003, "G", "GA", "g.1003_1004insA", "c.2_3insA"),
        // An anchored deletion is named at the deleted base, not the anchor.
        (1003, "AG", "A", "g.1004del", "c.3del"),
    ];
    for (pos, reference, alt, g, c) in cases {
        let response = convert(pos, reference, alt, Some(PLUS)).await;
        let label = format!("{pos} {reference}>{alt}");
        assert_eq!(
            response.hgvs_g.as_deref(),
            Some(format!("NC_000007.14:{g}").as_str()),
            "{label}"
        );
        assert_eq!(
            response.hgvs_g.as_deref(),
            Some(library_g(pos, reference, alt).as_str()),
            "{label}: the g. must be the library's"
        );
        assert_eq!(
            response.hgvs_c.as_deref(),
            Some(format!("{PLUS}:{c}").as_str()),
            "{label}"
        );
        assert_no_protein_without_reference(&response);
        // The request is echoed unchanged.
        assert_eq!(
            (response.vcf.ref_allele.as_str(), response.vcf.alt.as_str()),
            (reference, alt)
        );
    }
}

/// Without a transcript only the g. is produced, and it is the same g.
#[tokio::test]
async fn genomic_description_without_a_transcript() {
    let response = convert(1003, "ATGC", "AT", None).await;
    assert_eq!(
        response.hgvs_g.as_deref(),
        Some("NC_000007.14:g.1005_1006del")
    );
    assert_eq!(
        (response.hgvs_c, response.hgvs_p, response.error),
        (None, None, None)
    );
}

/// A reserved or symbolic ALT is not a sequence: it is refused in `error`
/// instead of being formatted into `A>*` or `delins<DEL>`.
#[tokio::test]
async fn reserved_alts_are_refused_in_error() {
    for alt in ["*", "<DEL>"] {
        let response = convert(1003, "A", alt, Some(PLUS)).await;
        assert_eq!(
            (
                response.hgvs_g.as_deref(),
                response.hgvs_c.as_deref(),
                response.hgvs_p.as_deref()
            ),
            (None, None, None),
            "A>{alt}"
        );
        let error = response.error.expect("a refusal must say why");
        assert!(
            error.contains(alt),
            "A>{alt}: the error must name the ALT: {error}"
        );
    }
}

/// The endpoint takes one ALT. A comma-separated list is not a sequence and
/// is refused with no description.
#[tokio::test]
async fn multiple_alts_in_one_request_are_refused() {
    let response = convert(1003, "A", "A,G", Some(PLUS)).await;
    assert_eq!(
        (response.hgvs_g, response.hgvs_c, response.hgvs_p),
        (None, None, None)
    );
    let error = response.error.expect("a refusal must say why");
    assert!(error.contains("A,G"), "{error}");
}

/// On a minus-strand transcript the c. bases are reverse-complemented and an
/// interval runs 5' to 3' along the transcript. The g. stays on the plus
/// strand. Without sequence data neither strand has a protein prediction.
#[tokio::test]
async fn minus_strand_transcript_is_described_on_its_own_strand() {
    let cases: [(u64, &str, &str, &str, &str); 4] = [
        (1026, "A", "G", "g.1026A>G", "c.2T>C"),
        (1025, "TA", "T", "g.1026del", "c.2del"),
        (1025, "T", "TGA", "g.1025_1026insGA", "c.2_3insTC"),
        // g.1025 is c.3 and g.1023 is c.5: the first changed base on the
        // transcript is c.3, in codon 1. A genomic-order start would be codon 2.
        (1022, "AGTC", "A", "g.1023_1025del", "c.3_5del"),
    ];
    for (pos, reference, alt, g, c) in cases {
        let response = convert(pos, reference, alt, Some(MINUS)).await;
        let label = format!("{pos} {reference}>{alt}");
        assert_eq!(
            response.hgvs_g.as_deref(),
            Some(format!("NC_000007.14:{g}").as_str()),
            "{label}"
        );
        assert_eq!(
            response.hgvs_c.as_deref(),
            Some(format!("{MINUS}:{c}").as_str()),
            "{label}"
        );
        assert_no_protein_without_reference(&response);
    }
}

/// Deleting c.4 after the anchor c.3 retains c. even without a protein prediction.
#[tokio::test]
async fn changed_base_retains_c_without_sequence() {
    let response = convert(1004, "TG", "T", Some(PLUS)).await;
    assert_eq!(response.hgvs_c.as_deref(), Some("NM_PLUS.1:c.4del"));
    assert_no_protein_without_reference(&response);
}

/// UTR records retain c. and explain the missing sequence-dependent prediction.
#[tokio::test]
async fn utr_records_get_no_protein_position() {
    let cases = [
        (1001, "A", "G", "c.-1A>G"),
        (1028, "A", "G", "c.*2A>G"),
        (1000, "AGC", "A", "c.-1_1del"),
    ];
    for (pos, reference, alt, c) in cases {
        let response = convert(pos, reference, alt, Some(PLUS)).await;
        let label = format!("{pos} {reference}>{alt}");
        assert_eq!(
            response.hgvs_c.as_deref(),
            Some(format!("{PLUS}:{c}").as_str()),
            "{label}"
        );
        assert_no_protein_without_reference(&response);
    }
}

/// Intronic output retains the converter's genomic context while naming
/// the transcript exactly as requested by the client (#2302, #2303).
#[tokio::test]
async fn intronic_record_gets_an_offset_position() {
    let response = convert(1012, "A", "G", Some(PLUS)).await;
    assert_eq!(
        response.hgvs_c.as_deref(),
        Some("NC_000007.14(NM_PLUS.1):c.8+3A>G")
    );
    assert_no_protein_without_reference(&response);
}

#[tokio::test]
async fn intronic_noncoding_description_retains_genomic_context_in_error() {
    let response = convert(1012, "A", "G", Some("NM_PARTIAL.1")).await;
    assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.14:g.1012A>G"));
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    assert_eq!(
        response.error.as_deref(),
        Some("Transcript NM_PARTIAL.1 has no complete CDS, so there is no c. description; on n. the variant is NC_000007.14(NM_PARTIAL.1):n.10+3A>G")
    );
}

/// The c. reference is the transcript identifier the client sent, as the g.
/// reference is the service's own accession: no version is added or dropped,
/// no `_` is inserted and no gene selector is added (#2303).
#[tokio::test]
async fn coding_reference_is_the_requested_transcript_id() {
    // Unversioned: cdot resolves it to its .5 record.
    for id in ["ENST00000367770", "U43746.1", "CUSTOM_TX", PLUS] {
        let response = convert(1003, "A", "G", Some(id)).await;
        assert_eq!(
            response.hgvs_c.as_deref(),
            Some(format!("{id}:c.2A>G").as_str()),
            "{id}"
        );
        assert_no_protein_without_reference(&response);
    }
}

/// A transcript described on n. gets no c. or p.; the error says why and
/// names the n. description under the requested identifier.
#[tokio::test]
async fn transcripts_described_on_n_report_it_in_error() {
    for id in ["CUSTOM_NC", "NM_PARTIAL.1"] {
        let response = convert(1003, "A", "G", Some(id)).await;
        assert_eq!((response.hgvs_c, response.hgvs_p), (None, None), "{id}");
        assert_eq!(
            response.hgvs_g.as_deref(),
            Some("NC_000007.14:g.1003A>G"),
            "{id}"
        );
        let error = response
            .error
            .expect("the error carries the n. description");
        assert!(
            error.contains("no complete CDS") && error.ends_with(&format!(" {id}:n.4A>G")),
            "{id}: {error}"
        );
    }
}

/// A record outside the transcript keeps its g.; the error names the
/// transcript.
#[tokio::test]
async fn record_outside_the_transcript_is_refused_in_error() {
    let response = convert(500, "A", "G", Some(PLUS)).await;
    assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.14:g.500A>G"));
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    let error = response.error.expect("a refusal must say why");
    assert!(error.contains(PLUS) && error.contains("g.500"), "{error}");
}

/// A transcript with no exon alignment cannot be mapped. The error says so,
/// and does not call the transcript non-coding.
#[tokio::test]
async fn transcript_without_exons_is_refused_in_error() {
    let response = convert(1003, "A", "G", Some("NM_EMPTY.1")).await;
    assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.14:g.1003A>G"));
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    let error = response.error.expect("a refusal must say why");
    assert!(
        error.contains("NM_EMPTY.1") && error.contains("no exon alignment"),
        "{error}"
    );
    assert!(!error.contains("CDS") && !error.contains("n."), "{error}");
}

/// A record on another contig, or on the same chromosome in another build,
/// is not described on the transcript.
#[tokio::test]
async fn record_on_another_contig_is_refused_in_error() {
    for (chrom, build, accession) in [
        ("chr1", GenomeBuild::GRCh38, "NC_000001.11"),
        ("chr7", GenomeBuild::GRCh37, "NC_000007.13"),
    ] {
        let response = convert_on(chrom, build, 1003, "A", "G", Some(PLUS)).await;
        assert_eq!(
            response.hgvs_g,
            Some(format!("{accession}:g.1003A>G")),
            "{chrom} {build}"
        );
        assert_eq!(
            (response.hgvs_c, response.hgvs_p),
            (None, None),
            "{chrom} {build}"
        );
        let error = response.error.expect("a refusal must say why");
        assert!(error.contains(PLUS), "{chrom} {build}: {error}");
        if build == GenomeBuild::GRCh38 {
            assert!(
                error.contains("NC_000007.14") && error.contains(accession),
                "{chrom} {build}: {error}"
            );
        } else {
            assert!(error.contains("no alignment on GRCh37"), "{error}");
        }
    }
}

/// A versioned request is described only on that version. cdot holds
/// `NM_PLUS.1`, so `NM_PLUS.2` is refused rather than numbered on .1's CDS
/// (#714). An unversioned request takes the version cdot holds.
#[tokio::test]
async fn a_requested_version_is_not_substituted() {
    let response = convert(1003, "A", "G", Some("NM_PLUS.2")).await;
    assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.14:g.1003A>G"));
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    let error = response.error.expect("a refusal must say why");
    assert!(error.contains("NM_PLUS.2"), "{error}");

    let response = convert(1003, "A", "G", Some("NM_PLUS")).await;
    assert_eq!(response.hgvs_c.as_deref(), Some("NM_PLUS:c.2A>G"));
    assert_no_protein_without_reference(&response);
}

/// A CIGAR gap is refused even when the exon's genomic and transcript spans
/// are equal, so the span comparison alone cannot detect it: `4M1D2M1I3M`
/// consumes 10 genome and 10 transcript bases. Both an exonic record between
/// the two gaps and an intronic record next to the exon keep their exact g.
/// and get no c. or p.
#[tokio::test]
async fn equal_span_cigar_gaps_are_refused() {
    let mut state = state();
    let mut mapper = CdotMapper::from_transcripts_with_build(std::iter::empty(), "GRCh38");
    mapper.add_transcript(
        "NM_EQUAL_SPAN.1".to_string(),
        CdotTranscript {
            exon_cigars: vec![
                Some(vec![
                    CigarOp::Match(4),
                    CigarOp::Deletion(1),
                    CigarOp::Match(2),
                    CigarOp::Insertion(1),
                    CigarOp::Match(3),
                ]),
                None,
            ],
            ..cdot_transcript(Strand::Plus, PLUS_EXONS.to_vec())
        },
    );
    state.cdot = Some(Arc::new(mapper));
    for pos in [1005, 1013] {
        let response = convert_with_state(
            state.clone(),
            "chr7",
            GenomeBuild::GRCh38,
            pos,
            "A",
            "G",
            Some("NM_EQUAL_SPAN.1"),
        )
        .await;
        assert_eq!(
            response.hgvs_g,
            Some(format!("NC_000007.14:g.{pos}A>G")),
            "g.{pos}"
        );
        assert_eq!((response.hgvs_c, response.hgvs_p), (None, None), "g.{pos}");
        let error = response.error.expect("a gap refusal must say why");
        assert!(
            error.contains("NM_EQUAL_SPAN.1") && error.contains("gap"),
            "g.{pos}: {error}"
        );
    }
}

/// Intronic anchors cannot be trusted when an exon alignment has a gap.
/// Exercise both transcript orientations, both ends of the intron, and both
/// CIGAR-bearing and span-only gap records.
#[tokio::test]
async fn intronic_records_on_gapped_alignments_are_refused() {
    for strand in [Strand::Plus, Strand::Minus] {
        for coding in [true, false] {
            for (exons, cigars) in [
                (
                    vec![[1000, 1012, 0, 10], [1020, 1030, 10, 20]],
                    vec![Some(vec![CigarOp::Match(10), CigarOp::Deletion(2)]), None],
                ),
                (
                    vec![[1000, 1010, 0, 10], [1020, 1032, 10, 20]],
                    vec![None, Some(vec![CigarOp::Deletion(2), CigarOp::Match(10)])],
                ),
                (vec![[1000, 1012, 0, 10], [1020, 1030, 10, 20]], Vec::new()),
            ] {
                let mut state = state();
                let mut mapper =
                    CdotMapper::from_transcripts_with_build(std::iter::empty(), "GRCh38");
                let mut exons = exons;
                let mut cigars = cigars;
                if strand == Strand::Minus {
                    exons.reverse();
                    for (i, exon) in exons.iter_mut().enumerate() {
                        exon[2] = i as u64 * 10;
                        exon[3] = (i as u64 + 1) * 10;
                    }
                    cigars.reverse();
                }
                mapper.add_transcript(
                    "NM_ANCHOR.1".to_string(),
                    CdotTranscript {
                        exon_cigars: cigars,
                        cds_start: coding.then_some(2),
                        cds_end: coding.then_some(17),
                        ..cdot_transcript(strand, exons)
                    },
                );
                state.cdot = Some(Arc::new(mapper));
                for (pos, reference, alt) in [(1013, "A", "G"), (1018, "A", "G"), (1013, "A", "AT")]
                {
                    let response = convert_with_state(
                        state.clone(),
                        "chr7",
                        GenomeBuild::GRCh38,
                        pos,
                        reference,
                        alt,
                        Some("NM_ANCHOR.1"),
                    )
                    .await;
                    let g = if alt == "AT" {
                        "NC_000007.14:g.1013_1014insT".to_string()
                    } else {
                        format!("NC_000007.14:g.{pos}A>G")
                    };
                    assert_eq!(response.hgvs_g, Some(g), "{strand:?} g.{pos}");
                    assert_eq!(
                        (response.hgvs_c, response.hgvs_p),
                        (None, None),
                        "{strand:?} g.{pos}"
                    );
                    let error = response
                        .error
                        .expect("unsafe intronic anchors must be refused");
                    assert!(
                        error.contains("gap") && error.contains("NM_ANCHOR.1"),
                        "{error}"
                    );
                }
            }
        }
    }
}

/// A custom identifier that cannot form a compound reference must not lose
/// the genomic context required for its intronic bases. LRG is self-contained.
#[tokio::test]
async fn intronic_custom_ids_require_a_representable_genomic_reference() {
    for (id, coding) in [("CUSTOM_TX", true), ("CUSTOM_NC", false), ("LRG_1t1", true)] {
        let mut state = state();
        let mapper = Arc::make_mut(state.cdot.as_mut().unwrap());
        let mut tx = cdot_transcript(Strand::Plus, PLUS_EXONS.to_vec());
        if !coding {
            tx.cds_start = None;
            tx.cds_end = None;
        }
        mapper.add_transcript(id.to_string(), tx);
        let response =
            convert_with_state(state, "chr7", GenomeBuild::GRCh38, 1012, "A", "G", Some(id)).await;
        assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.14:g.1012A>G"));
        if id.starts_with("LRG_") {
            assert_eq!(response.hgvs_c.as_deref(), Some("LRG_1t1:c.8+3A>G"));
            assert_no_protein_without_reference(&response);
        } else {
            assert_eq!((response.hgvs_c, response.hgvs_p), (None, None), "{id}");
            let error = response
                .error
                .expect("missing genomic context must be explained");
            assert!(
                error.contains(id) && error.contains("genomic reference"),
                "{error}"
            );
            assert!(
                !error.contains(":n."),
                "must not emit a bare intronic n.: {error}"
            );
        }
    }
}

/// Preserve representable exact keys; the converter must refuse padded versions
/// that its typed accession would rename (#2341), rather than mislabel a reference.
#[tokio::test]
async fn transcript_version_spelling_is_preserved_or_explicitly_refused() {
    for (id, coding, padded) in [
        ("NM_PLUS.1", true, false),
        ("NM_NC.1", false, false),
        ("NM_PLUS.01", true, true),
        ("NM_NC.01", false, true),
    ] {
        let mut state = state();
        let mapper = Arc::make_mut(state.cdot.as_mut().unwrap());
        let mut tx = cdot_transcript(Strand::Plus, PLUS_EXONS.to_vec());
        if !coding {
            tx.cds_start = None;
            tx.cds_end = None;
        }
        mapper.add_transcript(id.to_string(), tx);
        for (pos, suffix) in [(1003, "2A>G"), (1012, "8+3A>G")] {
            let response = convert_with_state(
                state.clone(),
                "chr7",
                GenomeBuild::GRCh38,
                pos,
                "A",
                "G",
                Some(id),
            )
            .await;
            assert_eq!(response.hgvs_g, Some(format!("NC_000007.14:g.{pos}A>G")));
            if padded {
                assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
                let error = response
                    .error
                    .expect("unsafe spelling must explain its refusal");
                assert!(error.contains(id), "{error}");
                assert!(
                    error.contains("cannot be written as an HGVS reference sequence"),
                    "{error}"
                );
                assert!(error.contains("it reads back as"), "{error}");
                continue;
            }
            let reference = if pos == 1012 {
                format!("NC_000007.14({id})")
            } else {
                id.to_string()
            };
            if coding {
                assert_eq!(response.hgvs_c, Some(format!("{reference}:c.{suffix}")));
                assert_no_protein_without_reference(&response);
            } else {
                assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
                let suffix = if pos == 1012 { "10+3A>G" } else { "4A>G" };
                assert!(response
                    .error
                    .unwrap()
                    .ends_with(&format!(" {reference}:n.{suffix}")));
            }
        }
    }
}

/// `VcfToHgvsConverter` maps by exon offset and does not apply a CIGAR, so a
/// record on an exon whose alignment has a gap is refused rather than given
/// shifted positions. A record on an ungapped exon of the same transcript is
/// still described.
#[tokio::test]
async fn record_on_a_gapped_exon_is_refused_in_error() {
    // Before the gap, inside it, and after it.
    for pos in [1003, 1005, 1008] {
        let response = convert(pos, "A", "G", Some("NM_GAP.1")).await;
        assert_eq!(response.hgvs_g, Some(format!("NC_000007.14:g.{pos}A>G")));
        assert_eq!((response.hgvs_c, response.hgvs_p), (None, None), "g.{pos}");
        let error = response.error.expect("a refusal must say why");
        assert!(
            error.contains("NM_GAP.1") && error.contains("gap"),
            "g.{pos}: {error}"
        );
    }
    // Exon 2: transcript base 16, so c.14 in codon 5.
    let response = convert(1025, "A", "G", Some("NM_GAP.1")).await;
    assert_eq!(response.hgvs_c.as_deref(), Some("NM_GAP.1:c.14A>G"));
    assert_no_protein_without_reference(&response);
}

/// A version-bearing identifier with a suffix is opaque to version fallback:
/// cdot strips at the first dot, so `.1_PAR_Y` would otherwise take
/// `.2_PAR_Y`'s coordinates under the requested name.
#[tokio::test]
async fn suffixed_versioned_identifiers_need_an_exact_alignment() {
    let mut cdot = CdotMapper::from_transcripts_with_build(std::iter::empty(), "GRCh38");
    cdot.add_transcript(
        "ENST00000000001.2_PAR_Y".to_string(),
        cdot_transcript(Strand::Plus, PLUS_EXONS.to_vec()),
    );
    let mut state = state();
    state.cdot = Some(Arc::new(cdot));
    let exact = convert_with_state(
        state.clone(),
        "chr7",
        GenomeBuild::GRCh38,
        1003,
        "A",
        "G",
        Some("ENST00000000001.2_PAR_Y"),
    )
    .await;
    assert_eq!(
        exact.hgvs_c.as_deref(),
        Some("ENST00000000001.2_PAR_Y:c.2A>G")
    );
    let other = convert_with_state(
        state,
        "chr7",
        GenomeBuild::GRCh38,
        1003,
        "A",
        "G",
        Some("ENST00000000001.1_PAR_Y"),
    )
    .await;
    assert_eq!(other.hgvs_g.as_deref(), Some("NC_000007.14:g.1003A>G"));
    assert_eq!((other.hgvs_c, other.hgvs_p), (None, None));
    let error = other.error.expect("a refusal");
    assert!(
        error.contains("ENST00000000001.1_PAR_Y") && error.contains("another version"),
        "{error}"
    );
}

/// A deferred Ensembl row that names GRCh37 maps a GRCh37 record, whichever
/// build the RefSeq data was loaded as.
#[tokio::test]
async fn deferred_ensembl_rows_naming_grch37_map_grch37_records() {
    let dir = tempfile::tempdir().unwrap();
    let ensembl = dir.path().join("ensembl.json");
    std::fs::write(
        &ensembl,
        serde_json::json!({"transcripts": {"ENST00000000037.1": {
            "contig": "chr7", "strand": "+", "exons": PLUS_EXONS,
            "cds_start": 2, "cds_end": 17, "protein": "ENSP00000000037.1",
            "genome_build": "GRCh37",
        }}})
        .to_string(),
    )
    .unwrap();
    for primary in ["GRCh37", "GRCh38"] {
        let mut cdot =
            CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), primary)
                .unwrap();
        cdot.defer_ensembl_primary_merge(ensembl.clone());
        let mut state = state();
        state.cdot = Some(Arc::new(cdot));
        let response = convert_with_state(
            state,
            "chr7",
            GenomeBuild::GRCh37,
            1003,
            "A",
            "G",
            Some("ENST00000000037.1"),
        )
        .await;
        assert_eq!(
            (
                response.hgvs_c.as_deref(),
                response.hgvs_p.as_deref(),
                response.error.as_deref()
            ),
            // No sequence provider: c. without p.
            (
                Some("ENST00000000037.1:c.2A>G"),
                None,
                Some("Protein prediction unavailable: reference provider is not configured")
            ),
            "{primary} RefSeq data"
        );
    }
}

/// An insertion whose two flanks map to transcript positions that are not
/// adjacent names no single insertion site, even when each flank is exonic.
#[tokio::test]
async fn insertions_need_adjacent_transcript_flanks() {
    let mut cdot = CdotMapper::from_transcripts_with_build(std::iter::empty(), "GRCh38");
    // Exon 1 is g.1000-1009 (transcript bases 1-10) and exon 2 g.1010-1019
    // (transcript bases 13-22): the exons abut on the genome, but transcript
    // bases 11-12 have no genome base.
    cdot.add_transcript(
        "NM_SPLIT.1".to_string(),
        CdotTranscript {
            exons: vec![[1000, 1010, 0, 10], [1010, 1020, 12, 22]],
            cds_start: Some(0),
            cds_end: Some(21),
            ..cdot_transcript(Strand::Plus, Vec::new())
        },
    );
    let mut state = state();
    state.cdot = Some(Arc::new(cdot));
    let split = convert_with_state(
        state.clone(),
        "chr7",
        GenomeBuild::GRCh38,
        1009,
        "A",
        "AT",
        Some("NM_SPLIT.1"),
    )
    .await;
    assert_eq!(
        split.hgvs_g.as_deref(),
        Some("NC_000007.14:g.1009_1010insT")
    );
    assert_eq!((split.hgvs_c, split.hgvs_p), (None, None));
    let error = split.error.expect("a refusal");
    assert!(
        error.contains("NM_SPLIT.1") && error.contains("adjacent"),
        "{error}"
    );
    // The same insertion inside one exon is described.
    let inside = convert_with_state(
        state,
        "chr7",
        GenomeBuild::GRCh38,
        1004,
        "A",
        "AT",
        Some("NM_SPLIT.1"),
    )
    .await;
    assert_eq!(inside.hgvs_c.as_deref(), Some("NM_SPLIT.1:c.5_6insT"));
    assert_eq!(
        inside.error.as_deref(),
        Some("Protein prediction unavailable: reference provider is not configured")
    );
}

/// A flat row naming GRCh37 is not a GRCh38 alignment, so a GRCh38 mapper's
/// reverse conversion does not use its coordinates for a GRCh38 record. (Its
/// own build's reverse conversion is #2342's build-aware path.)
#[tokio::test]
async fn hgvs_to_vcf_does_not_read_a_row_naming_another_build() {
    let json = serde_json::json!({"transcripts": {"NM_LABELED37.1": {
        "contig": "chr7", "strand": "+", "exons": PLUS_EXONS,
        "cds_start": 2, "cds_end": 17, "protein": "NP_TEST.1",
        "genome_build": "GRCh37",
    }}})
    .to_string();
    let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
    let mut state = state();
    state.cdot = Some(Arc::new(cdot));
    for hgvs in ["NM_LABELED37.1:c.2A>G", "NM_LABELED37.1:n.4A>G"] {
        let request = HgvsToVcfRequest {
            hgvs: hgvs.to_string(),
            build: GenomeBuild::GRCh38,
        };
        let Ok(Json(response)) = hgvs_to_vcf(State(state.clone()), Json(request)).await else {
            panic!("{hgvs}: HTTP error");
        };
        assert!(response.vcf.is_none(), "{hgvs}: {:?}", response.vcf);
        // The reverse conversion reports a missing transcript without
        // echoing provider detail (#2342).
        assert_eq!(
            response.error.as_deref(),
            Some("Reference sequence or transcript unavailable for HGVS to VCF conversion"),
            "{hgvs}"
        );
    }
}

/// An identity or deletion whose genome bases map across transcript bases
/// with no genome base claims more transcript bases than the record has.
#[tokio::test]
async fn edits_naming_record_bases_need_as_many_transcript_bases() {
    let mut cdot = CdotMapper::from_transcripts_with_build(std::iter::empty(), "GRCh38");
    // Exon 1 is g.1000-1009 (transcript bases 1-10) and exon 2 g.1010-1019
    // (transcript bases 13-22): transcript bases 11-12 have no genome base.
    cdot.add_transcript(
        "NM_SPLIT.1".to_string(),
        CdotTranscript {
            exons: vec![[1000, 1010, 0, 10], [1010, 1020, 12, 22]],
            cds_start: Some(0),
            cds_end: Some(21),
            ..cdot_transcript(Strand::Plus, Vec::new())
        },
    );
    let mut state = state();
    state.cdot = Some(Arc::new(cdot));
    for (pos, reference, alt, genomic) in [
        (1009, "AC", "AC", "NC_000007.14:g.1009_1010AC="),
        (1008, "AAC", "A", "NC_000007.14:g.1009_1010del"),
    ] {
        let response = convert_with_state(
            state.clone(),
            "chr7",
            GenomeBuild::GRCh38,
            pos,
            reference,
            alt,
            Some("NM_SPLIT.1"),
        )
        .await;
        assert_eq!(response.hgvs_g.as_deref(), Some(genomic), "{response:?}");
        assert_eq!(
            (response.hgvs_c, response.hgvs_p),
            (None, None),
            "{genomic}"
        );
        let error = response.error.expect("a refusal");
        assert!(
            error.contains("NM_SPLIT.1") && error.contains("with no genome base"),
            "{error}"
        );
    }
    // The same edits inside one exon are described.
    for (pos, reference, alt, coding) in [
        (1004, "AC", "AC", "NM_SPLIT.1:c.5_6AC="),
        (1003, "AAC", "A", "NM_SPLIT.1:c.5_6del"),
    ] {
        let response = convert_with_state(
            state.clone(),
            "chr7",
            GenomeBuild::GRCh38,
            pos,
            reference,
            alt,
            Some("NM_SPLIT.1"),
        )
        .await;
        assert_eq!(response.hgvs_c.as_deref(), Some(coding), "{response:?}");
    }
}

/// An edit whose genome bases span an ordinary intron names only the exonic
/// bases on the transcript: the intron is not a gap in the alignment, so the
/// interval is described.
#[tokio::test]
async fn edits_across_an_ordinary_intron_are_described() {
    let deleted = format!("A{}", "C".repeat(12));
    let spanning = "C".repeat(12);
    for (pos, reference, alt, coding) in [
        (1008, deleted.as_str(), "A", "NM_PLUS.1:c.8_9del"),
        (
            1009,
            spanning.as_str(),
            spanning.as_str(),
            "NM_PLUS.1:c.8_9=",
        ),
    ] {
        let response =
            convert_on("chr7", GenomeBuild::GRCh38, pos, reference, alt, Some(PLUS)).await;
        assert_eq!(response.hgvs_c.as_deref(), Some(coding), "{response:?}");
        assert_no_protein_without_reference(&response);
    }
}
