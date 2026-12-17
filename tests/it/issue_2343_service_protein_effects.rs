//! Forward-service effects use verified transcript sequence and typed protein prediction.
#![cfg(feature = "dev")]

use axum::{extract::State, response::Json};
use ferro_hgvs::data::cdot::{CdotMapper, CdotTranscript};
use ferro_hgvs::error::FerroError;
use ferro_hgvs::reference::mock::JsonProvider;
use ferro_hgvs::reference::transcript::{
    Exon, GenomeBuild as ReferenceBuild, ManeStatus, Transcript,
};
use ferro_hgvs::reference::{ReferenceProvider, Strand};
use ferro_hgvs::service::config::ServiceConfig;
use ferro_hgvs::service::handlers::vcf_convert::vcf_to_hgvs;
use ferro_hgvs::service::server::{AppState, HealthCache};
use ferro_hgvs::service::tools::ToolManager;
use ferro_hgvs::service::types::{GenomeBuild, VcfToHgvsRequest};
use serde_json::json;
use std::sync::Arc;

const TRANSCRIPT: &str = "NM_000068.1";
const PROTEIN: &str = "NP_000068.1";
// Two 5' UTR bases, CDS translating to MGRFEP*, then three 3' UTR bases.
const SEQUENCE: &str = "CCATGGGACGATTTGAACCTTAAGGG";

fn fixture(minus: bool, old_build: bool) -> (CdotTranscript, Transcript) {
    let strand = if minus { Strand::Minus } else { Strand::Plus };
    let exons = if minus {
        vec![[127, 136, 0, 9], [100, 117, 9, 26]]
    } else {
        vec![[100, 109, 0, 9], [119, 136, 9, 26]]
    };
    let cdot = CdotTranscript {
        cds_start_incomplete: false,
        gene_name: Some("TEST".into()),
        contig: if old_build {
            "NC_000007.13"
        } else {
            "NC_000007.14"
        }
        .into(),
        strand,
        exons: exons.clone(),
        cds_start: Some(2),
        cds_end: Some(23),
        gene_id: None,
        protein: Some(PROTEIN.into()),
        exon_cigars: Vec::new(),
    };
    let tx = Transcript::new(
        TRANSCRIPT.into(),
        None,
        strand,
        Some(SEQUENCE.into()),
        Some(3),
        Some(23),
        exons
            .iter()
            .enumerate()
            .map(|(i, e)| Exon::with_genomic(i as u32 + 1, e[2] + 1, e[3], e[0], e[1] - 1))
            .collect(),
        Some("chr7".into()),
        Some(100),
        Some(135),
        if old_build {
            ReferenceBuild::GRCh37
        } else {
            ReferenceBuild::GRCh38
        },
        ManeStatus::None,
        None,
        None,
    )
    .with_protein_id(Some(PROTEIN.into()));
    (cdot, tx)
}

fn state(
    cdot: CdotTranscript,
    provider: Option<Arc<dyn ReferenceProvider + Send + Sync>>,
) -> AppState {
    let build = if cdot.contig == "NC_000007.13" {
        "GRCh37"
    } else {
        "GRCh38"
    };
    let mut mapper =
        CdotMapper::from_transcripts_with_build(std::iter::empty::<&Transcript>(), build);
    mapper.add_transcript(TRANSCRIPT.into(), cdot);
    AppState {
        tool_manager: Arc::new(ToolManager::empty()),
        config: Arc::new(ServiceConfig::default()),
        health_cache: HealthCache::default(),
        cdot: Some(Arc::new(mapper)),
        reference: provider,
        liftover: None,
    }
}

fn provider(tx: Transcript) -> Arc<dyn ReferenceProvider + Send + Sync> {
    let mut provider = JsonProvider::new();
    provider.add_transcript(tx);
    Arc::new(provider)
}

fn reverse_complement(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => panic!("not DNA"),
        })
        .collect()
}

// Error diagnostics may contain private provider paths; they must not cross the service boundary.
struct FailedProvider;
impl ReferenceProvider for FailedProvider {
    fn get_transcript(&self, _: &str) -> Result<Arc<Transcript>, FerroError> {
        Err(FerroError::Io {
            msg: "/private/provider/secret.fa".into(),
        })
    }
    fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
        Err(FerroError::Io {
            msg: "/private/provider/secret.fa".into(),
        })
    }
}

struct Case<'a> {
    name: &'a str,
    pos: u64,
    reference: &'a str,
    alt: &'a str,
    g: &'a str,
    minus_g: &'a str,
    c: &'a str,
    p: Option<&'a str>,
}

async fn check(
    state: &AppState,
    case: &Case<'_>,
    fixture: &str,
    minus: bool,
    old_build: bool,
    transcript: Option<&str>,
    failures: &mut Vec<String>,
) {
    let (pos, reference, alt) = if minus {
        (
            235 - (case.pos + case.reference.len() as u64 - 1),
            reverse_complement(case.reference),
            reverse_complement(case.alt),
        )
    } else {
        (case.pos, case.reference.into(), case.alt.into())
    };
    let build = if old_build {
        GenomeBuild::GRCh37
    } else {
        GenomeBuild::GRCh38
    };
    let request = VcfToHgvsRequest {
        chrom: "chr7".into(),
        pos,
        ref_allele: reference.clone(),
        alt: alt.clone(),
        build,
        transcript: transcript.map(str::to_string),
    };
    let response = vcf_to_hgvs(State(state.clone()), Json(request))
        .await
        .unwrap()
        .0;
    let accession = if old_build {
        "NC_000007.13"
    } else {
        "NC_000007.14"
    };
    let expected_g = format!("{accession}:{}", if minus { case.minus_g } else { case.g });
    let expected_c = transcript.map(|id| {
        if case.name == "intron" {
            format!("{accession}({id}):{}", case.c)
        } else if minus && case.name == "frameshift" {
            // VCF trims the genomic-left shared anchor, which is transcript-right here.
            format!("{id}:c.4del")
        } else if minus && case.name == "supported-in-frame-insertion" {
            format!("{id}:c.11_12insTGC")
        } else if minus && case.name == "wrong-prefix-anchor" {
            format!("{id}:c.3_5del")
        } else {
            format!("{id}:{}", case.c)
        }
    });
    let expected_p = case.p.map(|p| format!("{PROTEIN}:{p}"));
    let should_error = transcript.is_some() && expected_p.is_none();
    let expected_error = should_error.then(|| {
        let reason = match fixture {
            "no-provider" => "reference provider is not configured",
            "no-sequence" => "transcript sequence is unavailable",
            "no-protein" => "an authoritative protein accession is unavailable",
            "wrong-version" | "source-not-exact" => "the exact transcript version is unavailable",
            "unversioned-wrong-candidate" => {
                "the selected transcript identity or build could not be verified"
            }
            "wrong-build" | "wrong-strand" | "wrong-cds" | "wrong-exons" | "wrong-contig"
            | "wrong-origin" | "zero-cds" => {
                "reference metadata disagrees with the selected transcript frame"
            }
            "conflicting-protein" => "reference protein identities conflict",
            "short-sequence" | "ambiguous-cds" | "ambiguous-utr" => {
                "transcript sequence is incomplete or ambiguous"
            }
            "incomplete-cds" | "cds-out-of-bounds" => "CDS bounds are incomplete or invalid",
            "unterminated-cds" => "the reference CDS has no complete termination codon",
            "unrecognized-start" => "the effect predictor does not support this edit",
            "hard-read-error" => "the selected transcript sequence could not be read",
            "verified" => match case.name {
                "in-frame-insertion" => "the effect predictor could not resolve this edit",
                "wrong-ref"
                | "wrong-deleted-ref"
                | "wrong-prefix-anchor"
                | "wrong-suffix-anchor" => {
                    "original VCF REF disagrees with the selected transcript sequence"
                }
                "identity" | "initiation-identity" => {
                    "the effect predictor does not support identity edits"
                }
                "intron" => "original REF cannot be verified from the selected transcript sequence",
                "5-prime-utr" | "3-prime-utr" | "3-prime-utr-deletion" => {
                    "the effect predictor does not support this noncoding edit"
                }
                name => panic!("missing expected refusal for {name}"),
            },
            name => panic!("missing expected refusal for {name}"),
        };
        format!("Protein prediction unavailable: {reason}")
    });
    let parsed = response.hgvs_p.as_ref().is_none_or(|p| {
        ferro_hgvs::hgvs::parser::parse_hgvs_with_config(
            p,
            ferro_hgvs::error_handling::ErrorConfig::strict(),
        )
        .is_ok()
    });
    let mut semantic = serde_json::to_value(&response).unwrap();
    semantic
        .as_object_mut()
        .unwrap()
        .remove("processing_time_ms");
    let key = json!({"fixture":fixture, "case":case.name, "minus":minus, "build":build.as_str(),
        "transcript":transcript, "chrom":"chr7", "pos":pos, "ref":reference, "alt":alt});
    let valid = response.hgvs_g.as_deref() == Some(expected_g.as_str())
        && response.hgvs_c == expected_c
        && response.hgvs_p == expected_p
        && response.error == expected_error
        && parsed
        && response
            .error
            .as_ref()
            .is_none_or(|e| !e.is_empty() && !e.contains("/private/") && !e.contains("secret.fa"))
        && response.vcf.chrom == "chr7"
        && response.vcf.pos == pos
        && response.vcf.ref_allele == reference
        && response.vcf.alt == alt
        && response.vcf.build == build.as_str();
    let keys: Vec<_> = serde_json::to_value(&response)
        .unwrap()
        .as_object()
        .unwrap()
        .keys()
        .cloned()
        .collect();
    let mut expected_keys = vec!["hgvs_g", "processing_time_ms", "vcf"];
    if response.error.is_some() {
        expected_keys.push("error");
    }
    if response.hgvs_c.is_some() {
        expected_keys.push("hgvs_c");
    }
    if response.hgvs_p.is_some() {
        expected_keys.push("hgvs_p");
    }
    expected_keys.sort_unstable();
    assert_eq!(keys, expected_keys);
    println!(
        "PROTEIN_CENSUS\t{}",
        json!({"key":key,"response":semantic,"expected":{"g":expected_g,"c":expected_c,"p":expected_p,"error":expected_error},"valid":valid})
    );
    if !valid {
        failures.push(format!("{key}: {response:?}"));
    }
}

#[tokio::test]
async fn coding_effects_are_strictly_parseable_protein_descriptions() {
    let cases = [
        Case {
            name: "missense",
            pos: 105,
            reference: "G",
            alt: "A",
            g: "g.105G>A",
            minus_g: "g.130C>T",
            c: "c.4G>A",
            p: Some("p.(Gly2Arg)"),
        },
        Case {
            name: "synonymous",
            pos: 107,
            reference: "A",
            alt: "G",
            g: "g.107A>G",
            minus_g: "g.128T>C",
            c: "c.6A>G",
            p: Some("p.(Gly2=)"),
        },
        Case {
            name: "stop-gain",
            pos: 108,
            reference: "C",
            alt: "T",
            g: "g.108C>T",
            minus_g: "g.127G>A",
            c: "c.7C>T",
            p: Some("p.(Arg3Ter)"),
        },
        Case {
            name: "frameshift",
            pos: 105,
            reference: "GG",
            alt: "G",
            g: "g.106del",
            minus_g: "g.130del",
            c: "c.5del",
            p: Some("p.(Gly2AspfsTer?)"),
        },
        Case {
            name: "in-frame-deletion",
            pos: 104,
            reference: "GGGA",
            alt: "G",
            g: "g.105_107del",
            minus_g: "g.128_130del",
            c: "c.4_6del",
            p: Some("p.(Gly2del)"),
        },
        Case {
            name: "in-frame-insertion",
            pos: 107,
            reference: "A",
            alt: "AGCT",
            g: "g.107_108insGCT",
            minus_g: "g.127_128insAGC",
            c: "c.6_7insGCT",
            p: None,
        },
        // The strict normalizer requires genomic junction bases for the preceding insertion.
        // This insertion is away from the junction and has the same independent codon oracle.
        Case {
            name: "supported-in-frame-insertion",
            pos: 123,
            reference: "T",
            alt: "TGCT",
            g: "g.123_124insGCT",
            minus_g: "g.112_113insGCA",
            c: "c.12_13insGCT",
            p: Some("p.(Phe4_Glu5insAla)"),
        },
        Case {
            name: "delins",
            pos: 105,
            reference: "GGA",
            alt: "TTC",
            g: "g.105_107delinsTTC",
            minus_g: "g.128_130delinsGAA",
            c: "c.4_6delinsTTC",
            p: Some("p.(Gly2Phe)"),
        },
        Case {
            name: "spanning-initiation",
            pos: 100,
            reference: "CCA",
            alt: "C",
            g: "g.101_102del",
            minus_g: "g.133_134del",
            c: "c.-1_1del",
            p: Some("p.(Met1?)"),
        },
        Case {
            name: "initiation",
            pos: 102,
            reference: "A",
            alt: "G",
            g: "g.102A>G",
            minus_g: "g.133T>C",
            c: "c.1A>G",
            p: Some("p.(Met1?)"),
        },
        Case {
            name: "stop-loss",
            pos: 130,
            reference: "T",
            alt: "C",
            g: "g.130T>C",
            minus_g: "g.105A>G",
            c: "c.19T>C",
            p: Some("p.(Ter7GlnextTer?)"),
        },
    ];
    let mut failures = Vec::new();
    let integrity_cases = [
        Case {
            name: "wrong-ref",
            pos: 105,
            reference: "T",
            alt: "A",
            g: "g.105T>A",
            minus_g: "g.130A>T",
            c: "c.4T>A",
            p: None,
        },
        Case {
            name: "wrong-deleted-ref",
            pos: 104,
            reference: "GTGA",
            alt: "G",
            g: "g.105_107del",
            minus_g: "g.128_130del",
            c: "c.4_6del",
            p: None,
        },
        Case {
            name: "wrong-prefix-anchor",
            pos: 104,
            reference: "AGGA",
            alt: "A",
            g: "g.105_107del",
            minus_g: "g.129_131del",
            c: "c.4_6del",
            p: None,
        },
        Case {
            name: "wrong-suffix-anchor",
            pos: 105,
            reference: "GGAT",
            alt: "TTCT",
            g: "g.105_107delinsTTC",
            minus_g: "g.128_130delinsGAA",
            c: "c.4_6delinsTTC",
            p: None,
        },
    ];
    for minus in [false, true] {
        for old_build in [false, true] {
            let (cdot, tx) = fixture(minus, old_build);
            let state = state(cdot, Some(provider(tx)));
            for case in cases.iter().chain(&integrity_cases) {
                check(
                    &state,
                    case,
                    "verified",
                    minus,
                    old_build,
                    Some(TRANSCRIPT),
                    &mut failures,
                )
                .await;
            }
        }
    }
    assert!(failures.is_empty(), "wrong effects: {failures:#?}");
}

#[tokio::test]
async fn unavailable_protein_effects_return_no_description_and_a_reason() {
    let missense = Case {
        name: "missense",
        pos: 105,
        reference: "G",
        alt: "A",
        g: "g.105G>A",
        minus_g: "g.130C>T",
        c: "c.4G>A",
        p: None,
    };
    let mut failures = Vec::new();
    for (minus, old_build) in [(false, false), (true, false), (false, true), (true, true)] {
        for mode in [
            "no-provider",
            "no-sequence",
            "no-protein",
            "wrong-version",
            "source-not-exact",
            "wrong-build",
            "wrong-strand",
            "wrong-cds",
            "wrong-exons",
            "wrong-contig",
            "wrong-origin",
            "conflicting-protein",
            "short-sequence",
            "ambiguous-cds",
            "ambiguous-utr",
            "incomplete-cds",
            "zero-cds",
            "cds-out-of-bounds",
            "unterminated-cds",
            "unrecognized-start",
            "hard-read-error",
        ] {
            let (mut cdot, mut tx) = fixture(minus, old_build);
            match mode {
                "no-sequence" => tx.sequence = None,
                "no-protein" => {
                    cdot.protein = None;
                    tx.protein_id = None;
                }
                "wrong-version" => tx.id = "NM_000068.2".into(),
                "wrong-build" => {
                    tx.genome_build = if old_build {
                        ReferenceBuild::GRCh38
                    } else {
                        ReferenceBuild::GRCh37
                    }
                }
                "wrong-strand" => tx.strand = if minus { Strand::Plus } else { Strand::Minus },
                "wrong-cds" => tx.cds_start = Some(4),
                "wrong-exons" => tx.exons[0].genomic_end = Some(107),
                "wrong-contig" => tx.chromosome = Some("chr8".into()),
                "wrong-origin" => tx.genomic_start = Some(99),
                "conflicting-protein" => tx.protein_id = Some("NP_OTHER.1".into()),
                "unterminated-cds" => tx.sequence = Some(SEQUENCE.replace("TAA", "CAA")),
                "unrecognized-start" => tx.sequence = Some(SEQUENCE.replace("ATG", "ACG")),
                "short-sequence" => tx.sequence = Some(SEQUENCE[..20].into()),
                "ambiguous-cds" => tx.sequence = Some(SEQUENCE.replacen("GGA", "NGA", 1)),
                "ambiguous-utr" => tx.sequence = Some(format!("{}NNN", &SEQUENCE[..23])),
                "incomplete-cds" => {
                    cdot.cds_end = Some(22);
                    tx.cds_end = Some(22);
                }
                "zero-cds" => {
                    cdot.cds_start = Some(0);
                    tx.cds_start = Some(0);
                }
                "cds-out-of-bounds" => {
                    cdot.cds_end = Some(29);
                    tx.cds_end = Some(29);
                }
                _ => {}
            }
            let reference = match mode {
                "wrong-version" => {
                    let mut p = JsonProvider::new();
                    p.add_transcript(tx);
                    p.mark_version_substitution(TRANSCRIPT, "NM_000068.2");
                    Some(Arc::new(p) as Arc<dyn ReferenceProvider + Send + Sync>)
                }
                "no-provider" => None,
                "hard-read-error" => {
                    Some(Arc::new(FailedProvider) as Arc<dyn ReferenceProvider + Send + Sync>)
                }
                "source-not-exact" => {
                    let mut p = JsonProvider::new();
                    p.add_transcript(tx);
                    p.mark_non_version_exact(TRANSCRIPT);
                    Some(Arc::new(p) as Arc<dyn ReferenceProvider + Send + Sync>)
                }
                _ => Some(provider(tx)),
            };
            let state = state(cdot, reference);
            // Changing CDS coordinates changes c.; those rows are checked separately below.
            let case = if mode == "zero-cds" {
                Case {
                    c: "c.6G>A",
                    ..missense
                }
            } else {
                Case { ..missense }
            };
            check(
                &state,
                &case,
                mode,
                minus,
                old_build,
                Some(TRANSCRIPT),
                &mut failures,
            )
            .await;
        }
    }
    let (cdot, tx) = fixture(false, false);
    let state = state(cdot, Some(provider(tx)));
    for case in [
        Case {
            name: "5-prime-utr",
            pos: 100,
            reference: "C",
            alt: "A",
            g: "g.100C>A",
            minus_g: "",
            c: "c.-2C>A",
            p: None,
        },
        Case {
            name: "3-prime-utr",
            pos: 134,
            reference: "G",
            alt: "A",
            g: "g.134G>A",
            minus_g: "",
            c: "c.*2G>A",
            p: None,
        },
        Case {
            name: "intron",
            pos: 112,
            reference: "A",
            alt: "G",
            g: "g.112A>G",
            minus_g: "",
            c: "c.7+4A>G",
            p: None,
        },
        Case {
            name: "initiation-identity",
            pos: 102,
            reference: "A",
            alt: "A",
            g: "g.102A=",
            minus_g: "",
            c: "c.1A=",
            p: None,
        },
        Case {
            name: "identity",
            pos: 105,
            reference: "G",
            alt: "G",
            g: "g.105G=",
            minus_g: "",
            c: "c.4G=",
            p: None,
        },
        Case {
            name: "3-prime-utr-deletion",
            pos: 133,
            reference: "GG",
            alt: "G",
            g: "g.134del",
            minus_g: "",
            c: "c.*2del",
            p: None,
        },
    ] {
        check(
            &state,
            &case,
            "verified",
            false,
            false,
            Some(TRANSCRIPT),
            &mut failures,
        )
        .await;
    }
    assert!(
        failures.is_empty(),
        "availability violations: {failures:#?}"
    );
}

#[tokio::test]
async fn metadata_controls_and_genomic_only_requests() {
    let case = Case {
        name: "missense",
        pos: 105,
        reference: "G",
        alt: "A",
        g: "g.105G>A",
        minus_g: "",
        c: "c.4G>A",
        p: Some("p.(Gly2Arg)"),
    };
    let mut failures = Vec::new();
    for mode in [
        "unversioned",
        "nc-alias",
        "cdot-protein-only",
        "reference-protein-only",
        "build-keyed",
        "near-cognate-start",
        "lowercase-sequence",
        "extension-with-stop",
        "unversioned-wrong-candidate",
        "no-transcript",
    ] {
        let (mut cdot, mut tx) = fixture(false, false);
        match mode {
            "nc-alias" => tx.chromosome = Some("NC_000007.14".into()),
            "unversioned-wrong-candidate" => tx.id = "NM_000068.2".into(),
            "near-cognate-start" => tx.sequence = Some(SEQUENCE.replace("ATG", "CTG")),
            "lowercase-sequence" => tx.sequence = Some(SEQUENCE.to_ascii_lowercase()),
            "extension-with-stop" => tx.sequence = Some(format!("{}TAG", &SEQUENCE[..23])),
            "cdot-protein-only" => tx.protein_id = None,
            "reference-protein-only" => cdot.protein = None,
            _ => {}
        }
        let p = if mode == "build-keyed" {
            let mut p = JsonProvider::new();
            p.add_transcript_on_build("GRCh38", tx.clone());
            tx.genome_build = ReferenceBuild::GRCh37;
            tx.sequence = Some(SEQUENCE.replace("GGA", "TTC"));
            p.add_transcript(tx);
            Arc::new(p) as Arc<dyn ReferenceProvider + Send + Sync>
        } else {
            provider(tx)
        };
        let state = state(cdot, Some(p));
        let transcript = match mode {
            "unversioned" | "unversioned-wrong-candidate" => Some("NM_000068"),
            "no-transcript" => None,
            _ => Some(TRANSCRIPT),
        };
        let case = if transcript.is_none() || mode == "unversioned-wrong-candidate" {
            Case { p: None, ..case }
        } else if mode == "extension-with-stop" {
            Case {
                name: "bounded-stop-loss",
                pos: 130,
                reference: "T",
                alt: "C",
                g: "g.130T>C",
                minus_g: "",
                c: "c.19T>C",
                p: Some("p.(Ter7GlnextTer1)"),
            }
        } else {
            Case { ..case }
        };
        check(&state, &case, mode, false, false, transcript, &mut failures).await;
    }
    assert!(failures.is_empty(), "positive controls: {failures:#?}");
}

fn review_request(id: &str, chrom: &str, pos: u64, reference: &str, alt: &str) -> VcfToHgvsRequest {
    VcfToHgvsRequest {
        chrom: chrom.into(),
        pos,
        ref_allele: reference.into(),
        alt: alt.into(),
        build: GenomeBuild::GRCh38,
        transcript: Some(id.into()),
    }
}

async fn review_check(
    state: &AppState,
    fixture: &str,
    request: VcfToHgvsRequest,
    expected: (&str, &str, Option<&str>, Option<&str>),
    failures: &mut Vec<String>,
) {
    let key = json!({"fixture":fixture, "provider":"selected-reference", "chrom":request.chrom, "pos":request.pos, "ref":request.ref_allele, "alt":request.alt, "build":request.build.as_str(), "transcript":request.transcript});
    let mut expected_response = json!({"vcf":{"chrom":request.chrom,"pos":request.pos,"ref":request.ref_allele,"alt":request.alt,"build":request.build.as_str()},"hgvs_g":expected.0,"hgvs_c":expected.1});
    if let Some(p) = expected.2 {
        expected_response["hgvs_p"] = json!(p);
    }
    if let Some(reason) = expected.3 {
        expected_response["error"] = json!(format!("Protein prediction unavailable: {reason}"));
    }
    let response = vcf_to_hgvs(State(state.clone()), Json(request))
        .await
        .unwrap()
        .0;
    let mut semantic = serde_json::to_value(&response).unwrap();
    semantic
        .as_object_mut()
        .unwrap()
        .remove("processing_time_ms");
    let valid = semantic == expected_response
        && response.hgvs_p.as_ref().is_none_or(|p| {
            ferro_hgvs::hgvs::parser::parse_hgvs_with_config(
                p,
                ferro_hgvs::error_handling::ErrorConfig::strict(),
            )
            .is_ok()
        });
    println!(
        "PROTEIN_CENSUS\t{}",
        json!({"key":key,"response":semantic,"expected":expected_response,"valid":valid})
    );
    if !valid {
        failures.push(format!(
            "{key}: expected {expected_response}, got {semantic}"
        ));
    }
}

#[tokio::test]
async fn review_production_provider_unversioned_and_competing_versions() {
    use ferro_hgvs::reference::MultiFastaProvider;
    let root = tempfile::tempdir().unwrap();
    let fasta = root.path().join("reference.fa");
    let cdot_path = root.path().join("cdot.json");
    let header = format!(">{TRANSCRIPT}\n");
    std::fs::write(&fasta, format!("{header}{SEQUENCE}\n")).unwrap();
    std::fs::write(
        fasta.with_extension("fa.fai"),
        format!(
            "{TRANSCRIPT}\t{}\t{}\t{}\t{}\n",
            SEQUENCE.len(),
            header.len(),
            SEQUENCE.len(),
            SEQUENCE.len() + 1
        ),
    )
    .unwrap();
    let raw_record = json!({"gene_name":"TEST", "protein":PROTEIN, "start_codon":2, "stop_codon":23,
        "genome_builds":{"GRCh38":{"contig":"NC_000007.14","strand":"+","exons":[[99,108,1,1,9],[118,135,2,10,26]]}}});
    let text = json!({"transcripts":{TRANSCRIPT:raw_record}}).to_string();
    std::fs::write(&cdot_path, &text).unwrap();
    let provider = Arc::new(MultiFastaProvider::with_cdot(&fasta, &cdot_path).unwrap());
    assert!(provider.has_transcript_version_exact(TRANSCRIPT));
    assert!(!provider.has_transcript_version_exact("NM_000068"));
    let mapper = CdotMapper::from_reader(text.as_bytes()).unwrap();
    let selected = mapper.get_transcript_exact(TRANSCRIPT).unwrap();
    assert_eq!(selected.exons, vec![[100, 109, 0, 9], [119, 136, 9, 26]]);
    assert_eq!((selected.cds_start, selected.cds_end), (Some(2), Some(23)));
    let loaded = provider.get_transcript(TRANSCRIPT).unwrap();
    assert_eq!((loaded.cds_start, loaded.cds_end), (Some(3), Some(23)));
    assert_eq!(loaded.sequence.as_deref(), Some(SEQUENCE));
    let mut state = state(selected.clone(), Some(provider));
    state.cdot = Some(Arc::new(mapper));
    let mut failures = Vec::new();
    for id in [TRANSCRIPT, "NM_000068"] {
        review_check(
            &state,
            "production-indexed-fasta",
            review_request(id, "chr7", 105, "G", "A"),
            (
                "NC_000007.14:g.105G>A",
                &format!("{id}:c.4G>A"),
                Some("NP_000068.1:p.(Gly2Arg)"),
                None,
            ),
            &mut failures,
        )
        .await;
    }
    // Both concrete records exist and have otherwise identical metadata. The
    // provider serves .1 while the mapper selects .2 for an unversioned input.
    let mut competing = (*state.cdot.as_ref().unwrap()).as_ref().clone();
    competing.add_transcript(
        "NM_000068.2".into(),
        competing.get_transcript_exact(TRANSCRIPT).unwrap().clone(),
    );
    assert!(std::ptr::eq(
        competing.get_transcript("NM_000068").unwrap(),
        competing.get_transcript_exact("NM_000068.2").unwrap()
    ));
    assert!(!std::ptr::eq(
        competing.get_transcript_exact(TRANSCRIPT).unwrap(),
        competing.get_transcript_exact("NM_000068.2").unwrap()
    ));
    state.cdot = Some(Arc::new(competing));
    review_check(
        &state,
        "production-fasta-serves-existing-other-version",
        review_request("NM_000068", "chr7", 105, "G", "A"),
        (
            "NC_000007.14:g.105G>A",
            "NM_000068:c.4G>A",
            None,
            Some("the selected transcript identity or build could not be verified"),
        ),
        &mut failures,
    )
    .await;
    review_check(
        &state,
        "production-fasta-explicit-existing-version",
        review_request(TRANSCRIPT, "chr7", 105, "G", "A"),
        (
            "NC_000007.14:g.105G>A",
            "NM_000068.1:c.4G>A",
            Some("NP_000068.1:p.(Gly2Arg)"),
            None,
        ),
        &mut failures,
    )
    .await;
    let (_, mut tx) = fixture(false, false);
    tx.id = "NM_000068.2".into();
    state.reference = Some(self::provider(tx));
    for id in ["NM_000068", "NM_000068.2"] {
        review_check(
            &state,
            "both-versions-provider-matches-selected-2",
            review_request(id, "chr7", 105, "G", "A"),
            (
                "NC_000007.14:g.105G>A",
                &format!("{id}:c.4G>A"),
                Some("NP_000068.1:p.(Gly2Arg)"),
                None,
            ),
            &mut failures,
        )
        .await;
    }
    assert!(
        failures.is_empty(),
        "production/version guards: {failures:#?}"
    );
}

#[tokio::test]
async fn review_unaligned_tail_finite_frameshift_and_discontinuous_frame() {
    let mut failures = Vec::new();
    for mode in [
        "valid-tail",
        "cds-in-tail",
        "finite-frameshift",
        "matching-discontinuous-frame",
    ] {
        let (mut cdot, mut tx) = fixture(false, false);
        let mut req = review_request(TRANSCRIPT, "chr7", 105, "G", "A");
        let expected = match mode {
            "valid-tail" => {
                tx.sequence = Some(format!("{SEQUENCE}AAA"));
                (
                    "NC_000007.14:g.105G>A",
                    "NM_000068.1:c.4G>A",
                    Some("NP_000068.1:p.(Gly2Arg)"),
                    None,
                )
            }
            "cds-in-tail" => {
                tx.sequence = Some(format!("{}TAA", SEQUENCE.replace("TAA", "CAA")));
                cdot.cds_end = Some(29);
                tx.cds_end = Some(29);
                (
                    "NC_000007.14:g.105G>A",
                    "NM_000068.1:c.4G>A",
                    None,
                    Some("CDS bounds are incomplete or invalid"),
                )
            }
            "finite-frameshift" => {
                tx.sequence = Some(format!("{}GTAA", &SEQUENCE[..23]));
                cdot.exons[1][1] = 137;
                cdot.exons[1][3] = 27;
                tx.exons[1].end = 27;
                tx.exons[1].genomic_end = Some(136);
                tx.genomic_end = Some(136);
                req = review_request(TRANSCRIPT, "chr7", 105, "GG", "G");
                (
                    "NC_000007.14:g.106del",
                    "NM_000068.1:c.5del",
                    Some("NP_000068.1:p.(Gly2AspfsTer7)"),
                    None,
                )
            }
            _ => {
                cdot.exons[1][2] = 10;
                tx.exons[1].start = 11;
                (
                    "NC_000007.14:g.105G>A",
                    "NM_000068.1:c.4G>A",
                    None,
                    Some("transcript sequence bounds are incomplete"),
                )
            }
        };
        review_check(
            &state(cdot, Some(provider(tx))),
            mode,
            req,
            expected,
            &mut failures,
        )
        .await;
    }
    assert!(failures.is_empty(), "tail/frameshift/frame: {failures:#?}");
}

#[tokio::test]
async fn review_mitochondrial_and_recoded_effects() {
    let mut failures = Vec::new();
    let (mut cdot, mut tx) = fixture(false, false);
    cdot.contig = "NC_012920.1".into();
    tx.chromosome = Some("chrM".into());
    tx.sequence = Some(SEQUENCE.replace("GGA", "TGA"));
    let mitochondrial = state(cdot, Some(provider(tx)));
    for alias in ["chrM", "chrMT", "M", "MT"] {
        review_check(
            &mitochondrial,
            "mitochondrial-code",
            review_request(TRANSCRIPT, alias, 105, "T", "C"),
            (
                "NC_012920.1:g.105T>C",
                "NM_000068.1:c.4T>C",
                None,
                Some("the mitochondrial genetic code is not supported"),
            ),
            &mut failures,
        )
        .await;
    }
    let (mut cdot, mut tx) = fixture(false, false);
    cdot.contig = "NC_012920.1".into();
    tx.chromosome = Some("chrMT".into());
    tx.sequence = Some(SEQUENCE.replace("GGA", "ATA"));
    let mitochondrial_ata = state(cdot, Some(provider(tx)));
    for alias in ["chrM", "chrMT", "M", "MT"] {
        review_check(
            &mitochondrial_ata,
            "mitochondrial-ATA-without-internal-stop",
            review_request(TRANSCRIPT, alias, 105, "A", "G"),
            (
                "NC_012920.1:g.105A>G",
                "NM_000068.1:c.4A>G",
                None,
                Some("the mitochondrial genetic code is not supported"),
            ),
            &mut failures,
        )
        .await;
    }
    for (mode, sequence, protein) in [
        ("sec2", "CCATGTGACGATTTGAACCTTAAGGG", "MURFEP"),
        ("sec4", "CCATGGGACGATGAGAACCTTAAGGG", "MGRUEP"),
    ] {
        let (cdot, mut tx) = fixture(false, false);
        tx.sequence = Some(sequence.into());
        let mut p = JsonProvider::new();
        p.add_transcript(tx);
        p.add_protein(PROTEIN, protein);
        let state = state(cdot, Some(Arc::new(p)));
        if mode == "sec2" {
            review_check(
                &state,
                mode,
                review_request(TRANSCRIPT, "chr7", 107, "A", "G"),
                (
                    "NC_000007.14:g.107A>G",
                    "NM_000068.1:c.6A>G",
                    None,
                    Some("this effect requires unsupported CDS translation semantics"),
                ),
                &mut failures,
            )
            .await;
        } else {
            for (name, pos, reference, alt, g, c, p) in [
                (
                    "upstream",
                    105,
                    "G",
                    "A",
                    "g.105G>A",
                    "c.4G>A",
                    Some("NP_000068.1:p.(Gly2Arg)"),
                ),
                (
                    "downstream",
                    124,
                    "G",
                    "A",
                    "g.124G>A",
                    "c.13G>A",
                    Some("NP_000068.1:p.(Glu5Lys)"),
                ),
                (
                    "initiation",
                    102,
                    "A",
                    "G",
                    "g.102A>G",
                    "c.1A>G",
                    Some("NP_000068.1:p.(Met1?)"),
                ),
                ("affected", 121, "T", "C", "g.121T>C", "c.10T>C", None),
                ("frameshift", 105, "GG", "G", "g.106del", "c.5del", None),
                (
                    "deletion",
                    104,
                    "GGGA",
                    "G",
                    "g.105_107del",
                    "c.4_6del",
                    None,
                ),
                (
                    "insertion",
                    123,
                    "A",
                    "AGCT",
                    "g.123_124insGCT",
                    "c.12_13insGCT",
                    None,
                ),
                (
                    "delins",
                    105,
                    "GGA",
                    "TTC",
                    "g.105_107delinsTTC",
                    "c.4_6delinsTTC",
                    None,
                ),
                ("stop-loss", 130, "T", "C", "g.130T>C", "c.19T>C", None),
            ] {
                review_check(
                    &state,
                    &format!("{mode}-{name}"),
                    review_request(TRANSCRIPT, "chr7", pos, reference, alt),
                    (
                        &format!("NC_000007.14:{g}"),
                        &format!("{TRANSCRIPT}:{c}"),
                        p,
                        if p.is_none() {
                            Some("this effect requires unsupported CDS translation semantics")
                        } else {
                            None
                        },
                    ),
                    &mut failures,
                )
                .await;
            }
        }
    }
    assert!(failures.is_empty(), "translation guards: {failures:#?}");
}

#[tokio::test]
async fn review_normalized_edit_controls_recoding_eligibility() {
    let mut failures = Vec::new();
    for (name, sequence, protein, split, requests) in [
        (
            "repeat-MUK",
            "CCATGTGAAAAATGTGAAAATAAGGG",
            "MUKMUK",
            false,
            vec![
                (101, "CATGTGAAAA", "C", "g.102_110del", "c.1_9del"),
                (110, "AATGTGAAAA", "A", "g.111_119del", "c.10_18del"),
            ],
        ),
        (
            "repeat-MMU",
            "CCATGATGTGAATGATGTGATAAGGG",
            "MMUMMU",
            false,
            vec![
                (101, "CATGATGTGA", "C", "g.102_110del", "c.1_9del"),
                (110, "AATGATGTGA", "A", "g.111_119del", "c.10_18del"),
            ],
        ),
        (
            "repeat-MU",
            "CCATGTGAATGTGAAAACCTTAAGGG",
            "MUMUKP",
            false,
            vec![
                (101, "CATGTGA", "C", "g.102_107del", "c.1_6del"),
                (108, "ATGTGAA", "A", "g.109_114del", "c.8_13del"),
            ],
        ),
        (
            "frameshift",
            "CCATGGGATGATTTGAACCTTAAGGG",
            "MGUFEP",
            true,
            vec![
                (103, "TG", "T", "g.104del", "c.3del"),
                (105, "GG", "G", "g.106del", "c.5del"),
            ],
        ),
    ] {
        assert_eq!(sequence.len(), 26);
        let (mut cdot, mut tx) = fixture(false, false);
        if !split {
            cdot.exons = vec![[100, 126, 0, 26]];
            tx.exons = vec![Exon::with_genomic(1, 1, 26, 100, 125)];
            tx.genomic_end = Some(125);
        }
        tx.sequence = Some(sequence.into());
        let mut p = JsonProvider::new();
        p.add_transcript(tx);
        p.add_protein(PROTEIN, protein);
        let state = state(cdot, Some(Arc::new(p)));
        for (pos, reference, alt, g, c) in requests {
            // Each witness is exonic and authenticates every original VCF REF
            // base, including the anchor, independently of normalization.
            let offset = (pos - 100) as usize;
            assert_eq!(&sequence[offset..offset + reference.len()], reference);
            review_check(
                &state,
                &format!("normalization-order-{name}"),
                review_request(TRANSCRIPT, "chr7", pos, reference, alt),
                (
                    &format!("NC_000007.14:{g}"),
                    &format!("{TRANSCRIPT}:{c}"),
                    None,
                    Some("this effect requires unsupported CDS translation semantics"),
                ),
                &mut failures,
            )
            .await;
        }
        if name == "frameshift" {
            // The unique A in the initiation codon cannot shuffle into the GGG
            // run; the library must still produce its initiation-unknown form.
            assert_eq!(&sequence[1..3], "CA");
            review_check(
                &state,
                "nonshifting-initiation-deletion-internal-stop",
                review_request(TRANSCRIPT, "chr7", 101, "CA", "C"),
                (
                    "NC_000007.14:g.102del",
                    "NM_000068.1:c.1del",
                    Some("NP_000068.1:p.(Met1?)"),
                    None,
                ),
                &mut failures,
            )
            .await;
        }
    }
    assert!(
        failures.is_empty(),
        "normalization-order support decisions: {failures:#?}"
    );
}

/// A flat cdot row that does not name its build is loaded under the reader's
/// default build (GRCh38), but its exact `NC_000007.13` contig places it on
/// GRCh37. The protein identity check must accept the same record the c.
/// came from, so a GRCh37 request is predicted from it.
#[tokio::test]
async fn flat_row_placed_by_its_exact_accession_is_predicted() {
    let (cdot, tx) = fixture(false, true);
    let flat = json!({"transcripts": {TRANSCRIPT: {
        "contig": cdot.contig,
        "strand": "+",
        "exons": cdot.exons,
        "cds_start": cdot.cds_start,
        "cds_end": cdot.cds_end,
        "protein": PROTEIN,
    }}});
    let mapper = CdotMapper::from_reader(flat.to_string().as_bytes()).unwrap();
    assert_eq!(mapper.primary_build(), Some("GRCh38"));
    let state = AppState {
        tool_manager: Arc::new(ToolManager::empty()),
        config: Arc::new(ServiceConfig::default()),
        health_cache: HealthCache::default(),
        cdot: Some(Arc::new(mapper)),
        reference: Some(provider(tx)),
        liftover: None,
    };
    let request = VcfToHgvsRequest {
        chrom: "chr7".into(),
        pos: 105,
        ref_allele: "G".into(),
        alt: "A".into(),
        build: GenomeBuild::GRCh37,
        transcript: Some(TRANSCRIPT.into()),
    };
    let Ok(Json(response)) = vcf_to_hgvs(State(state), Json(request)).await else {
        panic!("the request must not fail");
    };
    assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.13:g.105G>A"));
    assert_eq!(
        response.hgvs_c.as_deref(),
        Some(format!("{TRANSCRIPT}:c.4G>A").as_str())
    );
    assert_eq!(
        (response.hgvs_p.as_deref(), response.error.as_deref()),
        (Some(format!("{PROTEIN}:p.(Gly2Arg)").as_str()), None)
    );
}

/// A provider that serves a transcript's bases but did not deposit them (as a
/// manifest provider reconstructs a cdot-only transcript from the genome).
struct SynthesizedProvider(JsonProvider);
impl ReferenceProvider for SynthesizedProvider {
    fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
        self.0.get_transcript(id)
    }
    fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
        self.0.get_sequence(id, start, end)
    }
}

/// Genome-reconstructed transcript bases can differ from the deposited
/// transcript where cdot records no difference, so a protein is predicted
/// only from a deposited sequence; g. and c. are kept either way.
#[tokio::test]
async fn protein_requires_a_deposited_transcript_sequence() {
    let (cdot, tx) = fixture(false, false);
    let mut inner = JsonProvider::new();
    inner.add_transcript(tx.clone());
    assert!(inner.has_deposited_transcript_sequence(TRANSCRIPT));
    let synthesized: Arc<dyn ReferenceProvider + Send + Sync> =
        Arc::new(SynthesizedProvider(inner));
    assert!(synthesized.has_transcript_version_exact(TRANSCRIPT));
    assert!(!synthesized.has_deposited_transcript_sequence(TRANSCRIPT));
    for (provider, expected) in [
        (provider(tx), (Some(format!("{PROTEIN}:p.(Gly2Arg)")), None)),
        (
            synthesized,
            (
                None,
                Some(
                    "Protein prediction unavailable: the transcript sequence is not a deposited \
                     sequence"
                        .to_string(),
                ),
            ),
        ),
    ] {
        let state = state(cdot.clone(), Some(provider));
        let Ok(Json(response)) = vcf_to_hgvs(
            State(state),
            Json(review_request(TRANSCRIPT, "chr7", 105, "G", "A")),
        )
        .await
        else {
            panic!("the request must not fail");
        };
        assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.14:g.105G>A"));
        assert_eq!(
            response.hgvs_c.as_deref(),
            Some(format!("{TRANSCRIPT}:c.4G>A").as_str())
        );
        assert_eq!((response.hgvs_p, response.error), expected);
    }
}

/// A transcript layered as a deferred secondary build is predicted from the
/// exact record the c. came from; a provider whose concrete record is another
/// version of an unversioned request's selection is refused.
#[tokio::test]
async fn deferred_secondary_build_predicts_from_the_selected_record() {
    let (cdot, tx) = fixture(false, true);
    let other = "NM_000068.2";
    let deferred = json!({"transcripts": {
        TRANSCRIPT: {"start_codon": 2, "stop_codon": 23, "protein": PROTEIN, "genome_builds": {
            "GRCh37": {"contig": "NC_000007.13", "strand": "+", "exons": [
                [99, 108, 1, 1, 9, "M9"], [118, 135, 2, 10, 26, "M17"]
            ]}
        }}
    }});
    let eager = json!({"transcripts": {
        other: {"start_codon": 2, "stop_codon": 23, "protein": "NP_000068.2", "genome_builds": {
            "GRCh37": {"contig": "NC_000007.13", "strand": "+", "exons": [
                [99, 108, 1, 1, 9, "M9"], [118, 135, 2, 10, 26, "M17"]
            ]}
        }}
    }});
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("deferred.json");
    std::fs::write(&path, deferred.to_string()).unwrap();
    let mut mapper = CdotMapper::from_reader(eager.to_string().as_bytes()).unwrap();
    mapper.defer_secondary_build("GRCh37", path);
    // The deferred record is the fixture's GRCh37 alignment.
    assert_eq!(
        mapper
            .get_transcript_on_build_exact(TRANSCRIPT, "GRCh37")
            .map(|record| (record.exons.clone(), record.cds_start, record.cds_end)),
        Some((cdot.exons.clone(), cdot.cds_start, cdot.cds_end))
    );
    let state = AppState {
        tool_manager: Arc::new(ToolManager::empty()),
        config: Arc::new(ServiceConfig::default()),
        health_cache: HealthCache::default(),
        cdot: Some(Arc::new(mapper)),
        reference: Some(provider(tx)),
        liftover: None,
    };
    let mut request = review_request(TRANSCRIPT, "chr7", 105, "G", "A");
    request.build = GenomeBuild::GRCh37;
    let Ok(Json(response)) = vcf_to_hgvs(State(state.clone()), Json(request.clone())).await else {
        panic!("the request must not fail");
    };
    assert_eq!(response.hgvs_g.as_deref(), Some("NC_000007.13:g.105G>A"));
    assert_eq!(
        (
            response.hgvs_c.as_deref(),
            response.hgvs_p.as_deref(),
            response.error
        ),
        (
            Some(format!("{TRANSCRIPT}:c.4G>A").as_str()),
            Some(format!("{PROTEIN}:p.(Gly2Arg)").as_str()),
            None
        )
    );

    // Unversioned: the c. comes from the highest version on GRCh37 (.2), but
    // the provider serves .1, so the protein identity cannot be verified.
    request.transcript = Some("NM_000068".into());
    let Ok(Json(response)) = vcf_to_hgvs(State(state), Json(request)).await else {
        panic!("the request must not fail");
    };
    assert_eq!(response.hgvs_c.as_deref(), Some("NM_000068:c.4G>A"));
    assert_eq!(response.hgvs_p, None);
    assert_eq!(
        response.error.as_deref(),
        Some(
            "Protein prediction unavailable: the selected transcript identity or build could \
             not be verified"
        )
    );
}
