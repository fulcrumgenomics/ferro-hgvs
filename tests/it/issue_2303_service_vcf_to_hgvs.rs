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
use ferro_hgvs::service::handlers::vcf_convert::vcf_to_hgvs;
use ferro_hgvs::service::server::{AppState, HealthCache};
use ferro_hgvs::service::tools::ToolManager;
use ferro_hgvs::service::types::{GenomeBuild, VcfToHgvsRequest, VcfToHgvsResponse};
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
                assert_eq!((response.hgvs_p, response.error), (None, None));
            }
        }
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
                assert_eq!(response.error, None);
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
                assert!(response.hgvs_g.is_some());
            }
        }
    }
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
        assert_eq!(response.error, None);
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
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    assert!(response
        .error
        .expect("version mismatch")
        .contains("another version"));
}

/// Eager alternate-build fallback and deferred exact lookup may return
/// different records; coordinates and protein must come from the named one.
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
    for (id, coding, protein) in [
        ("NM_SELECT.1", "NM_SELECT.1:c.2A>G", "NP_EXACT.1:p.1"),
        ("NM_SELECT.2", "NM_SELECT.2:c.4A>G", "NP_EAGER.2:p.2"),
        ("NM_SELECT", "NM_SELECT:c.4A>G", "NP_EAGER.2:p.2"),
        ("NM_DEFERRED.1", "NM_DEFERRED.1:c.2A>G", "NP_EXACT.1:p.1"),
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
        assert_eq!(response.hgvs_p.as_deref(), Some(protein), "{id}");
        assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.13:g.1003A>G"));
        assert_eq!(response.error, None);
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
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    assert!(response
        .error
        .expect("missing version")
        .contains("another version"));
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

/// POS, REF, ALT, then the expected g., c. and p. (`None` for no p.).
type Row = (
    u64,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
    Option<&'static str>,
);

/// The g., c. and p. of each record on `NM_PLUS.1`. The rows are the issue's
/// table moved onto the fixture: multi-base REF, an anchor trimmed from
/// either end, mixed case, `REF == ALT`, an insertion and a deletion.
#[tokio::test]
async fn genomic_coding_and_protein_descriptions() {
    let cases: [Row; 9] = [
        // A multi-base delins names its whole span.
        (
            1003,
            "ATG",
            "CCA",
            "g.1003_1005delinsCCA",
            "c.2_4delinsCCA",
            Some("p.1"),
        ),
        // A shared prefix is trimmed; the deletion is the two bases after it.
        (
            1003,
            "ATGC",
            "AT",
            "g.1005_1006del",
            "c.4_5del",
            Some("p.2"),
        ),
        // Shared prefix and suffix: one substituted base.
        (1003, "ATG", "ACG", "g.1004T>C", "c.3T>C", Some("p.1")),
        // Mixed case is folded, and the deletion is the base after the anchor.
        (1003, "aT", "A", "g.1004del", "c.3del", Some("p.1")),
        // A case-only difference is no change, so there is no p. position.
        (1003, "a", "A", "g.1003A=", "c.2A=", None),
        // Lower-case bases are emitted upper case.
        (1003, "a", "g", "g.1003A>G", "c.2A>G", Some("p.1")),
        // `REF == ALT` is an identity, not an empty result, and has no p.
        (1003, "A", "A", "g.1003A=", "c.2A=", None),
        // An anchored insertion names both flanking bases on c. too. Its p.
        // position is the codon of the 5' flank.
        (1003, "G", "GA", "g.1003_1004insA", "c.2_3insA", Some("p.1")),
        // An anchored deletion is named at the deleted base, not the anchor.
        (1003, "AG", "A", "g.1004del", "c.3del", Some("p.1")),
    ];
    for (pos, reference, alt, g, c, p) in cases {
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
        assert_eq!(
            response.hgvs_p,
            p.map(|p| format!("NP_TEST.1:{p}")),
            "{label}"
        );
        assert_eq!(response.error, None, "{label}");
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
            (response.hgvs_g.as_deref(), response.hgvs_c.as_deref()),
            (None, None),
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
/// strand. The p. position is the codon of the transcript-5' end, which is the
/// genomic end of the record.
#[tokio::test]
async fn minus_strand_transcript_is_described_on_its_own_strand() {
    let cases: [(u64, &str, &str, &str, &str, &str); 4] = [
        (1026, "A", "G", "g.1026A>G", "c.2T>C", "p.1"),
        (1025, "TA", "T", "g.1026del", "c.2del", "p.1"),
        (1025, "T", "TGA", "g.1025_1026insGA", "c.2_3insTC", "p.1"),
        // g.1025 is c.3 and g.1023 is c.5: the first changed base on the
        // transcript is c.3, in codon 1. A genomic-order start would be codon 2.
        (1022, "AGTC", "A", "g.1023_1025del", "c.3_5del", "p.1"),
    ];
    for (pos, reference, alt, g, c, p) in cases {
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
        assert_eq!(
            response.hgvs_p.as_deref(),
            Some(format!("NP_TEST.1:{p}").as_str()),
            "{label}"
        );
    }
}

/// The p. position is the codon of the first changed base, not of the VCF
/// anchor: deleting c.4 after the anchor c.3 touches codon 2.
#[tokio::test]
async fn protein_position_follows_the_changed_base() {
    let response = convert(1004, "TG", "T", Some(PLUS)).await;
    assert_eq!(response.hgvs_c.as_deref(), Some("NM_PLUS.1:c.4del"));
    assert_eq!(response.hgvs_p.as_deref(), Some("NP_TEST.1:p.2"));
}

/// A record whose transcript-5' end is in a UTR gets a c. but no p., even
/// when the interval runs on into the CDS.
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
        assert_eq!((response.hgvs_p, response.error), (None, None), "{label}");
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
    assert_eq!((response.hgvs_p, response.error), (None, None));
}

#[tokio::test]
async fn intronic_noncoding_description_retains_genomic_context_in_error() {
    let response = convert(1012, "A", "G", Some("NM_PARTIAL.1")).await;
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
        assert_eq!(response.hgvs_p.as_deref(), Some("NP_TEST.1:p.1"), "{id}");
        assert_eq!(response.error, None, "{id}");
    }
}

/// A transcript described on n. gets no c. or p.; the error says why and
/// names the n. description under the requested identifier.
#[tokio::test]
async fn transcripts_described_on_n_report_it_in_error() {
    for id in ["CUSTOM_NC", "NM_PARTIAL.1"] {
        let response = convert(1003, "A", "G", Some(id)).await;
        assert_eq!((response.hgvs_c, response.hgvs_p), (None, None), "{id}");
        assert!(response.hgvs_g.is_some(), "{id}");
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
    assert_eq!((response.hgvs_c, response.hgvs_p), (None, None));
    let error = response.error.expect("a refusal must say why");
    assert!(error.contains("NM_PLUS.2"), "{error}");

    let response = convert(1003, "A", "G", Some("NM_PLUS")).await;
    assert_eq!(response.hgvs_c.as_deref(), Some("NM_PLUS:c.2A>G"));
    assert_eq!(response.error, None);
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
        assert!(response.hgvs_g.is_some(), "g.{pos}");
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
    assert_eq!(response.hgvs_p.as_deref(), Some("NP_TEST.1:p.5"));
    assert_eq!(response.error, None);
}
