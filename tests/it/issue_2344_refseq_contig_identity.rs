//! Unknown RefSeq genomic contigs retain their full identity in both VCF paths.

use ferro_hgvs::hgvs::edit::{Base, InsertedSequence, NaEdit, RepeatCount, Sequence};
use ferro_hgvs::hgvs::uncertainty::Mu;
use ferro_hgvs::hgvs::variant::{GenomeVariant, HgvsVariant};
use ferro_hgvs::parse_hgvs;
use ferro_hgvs::reference::transcript::{GenomeBuild, ManeStatus, Strand, Transcript};
use ferro_hgvs::reference::MockProvider;
use ferro_hgvs::vcf::{genomic_hgvs_to_vcf, vcf_to_genomic_hgvs, HgvsToVcfConverter, VcfRecord};
use ferro_hgvs::{FerroError, MultiFastaProvider, ReferenceProvider};
use std::io::Write;
use std::process::Command;
use std::str::FromStr;

const UNKNOWN_CONTIGS: [&str; 3] = ["NC_007112.7", "NT_167244.2", "NW_003315947.1"];
const SIBLING_CONTIGS: [&str; 3] = ["NC_007112.8", "NT_167244.3", "NW_003315947.2"];

fn genomic(text: &str) -> GenomeVariant {
    match parse_hgvs(text).unwrap() {
        HgvsVariant::Genome(variant) => variant,
        other => panic!("expected genomic variant: {other:?}"),
    }
}

/// Every supported reference-dependent builder branch, including authored
/// deletion/duplication payloads that still require a fetched anchor.
fn reference_dependent_variants(accession: &str) -> Vec<GenomeVariant> {
    let mut variants: Vec<_> = [
        "3del",
        "3delA",
        "3_4insA",
        "3_4delinsA",
        "3_4delinsAA",
        "3dup",
        "3dupA",
        "3_4inv",
    ]
    .into_iter()
    .map(|edit| genomic(&format!("{accession}:g.{edit}")))
    .collect();
    let sequence = || InsertedSequence::Literal(Sequence::from_str("A").unwrap());
    for edit in [
        NaEdit::SubstitutionNoRef {
            alternative: Base::G,
        },
        NaEdit::DupIns {
            sequence: sequence(),
        },
        NaEdit::position_identity(),
        NaEdit::CopyNumber { count: 3 },
    ] {
        let mut variant = genomic(&format!("{accession}:g.3A>G"));
        variant.loc_edit.edit = Mu::Certain(edit);
        variants.push(variant);
    }
    variants
}

#[test]
fn every_reference_dependent_branch_declines_a_missing_exact_version() {
    let transcript = fixture_transcript();
    for (accession, sibling) in UNKNOWN_CONTIGS.into_iter().zip(SIBLING_CONTIGS) {
        let dir =
            super::issue_2342_exact_genomic_reference::indexed_reference(&[(sibling, "AACCGGTT")]);
        let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
        assert!(!provider.contains_exact_sequence(accession));
        // The global legacy fallback remains available; only this conversion opts out.
        if accession.starts_with("NT_") || accession.starts_with("NW_") {
            assert_eq!(
                provider.get_genomic_sequence(accession, 0, 4).unwrap(),
                "AACC"
            );
        }
        let converter = HgvsToVcfConverter::new(&transcript, &provider);
        let results: Vec<_> = reference_dependent_variants(accession)
            .into_iter()
            .map(|variant| {
                let input = variant.to_string();
                let result = converter.convert(&HgvsVariant::Genome(variant));
                let outcome = match result {
                    Err(FerroError::GenomicReferenceNotAvailable { contig, .. })
                        if contig == accession =>
                    {
                        "missing exact genomic reference".to_string()
                    }
                    other => format!("{other:?}"),
                };
                (input, outcome)
            })
            .collect();
        assert!(
            results
                .iter()
                .all(|(_, outcome)| outcome == "missing exact genomic reference"),
            "{results:#?}"
        );
        // Authored substitutions perform no fetch, even with only a sibling present.
        let record = converter
            .convert(&parse_hgvs(&format!("{accession}:g.3A>G")).unwrap())
            .unwrap()
            .record;
        assert_eq!(
            record_fields(&record),
            (
                accession.to_string(),
                3,
                "A".to_string(),
                vec!["G".to_string()]
            )
        );
    }
}

#[test]
fn provider_backed_deletions_use_the_full_version_not_the_versionless_record() {
    let transcript = fixture_transcript();
    for accession in UNKNOWN_CONTIGS {
        let base = accession.split('.').next().unwrap();
        let dir = super::issue_2342_exact_genomic_reference::indexed_reference(&[
            (accession, "ACGTACGT"),
            (base, "TTTTTTTT"),
        ]);
        let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
        assert_eq!(provider.get_genomic_sequence(base, 1, 4).unwrap(), "TTT");
        let record = HgvsToVcfConverter::new(&transcript, &provider)
            .convert(&parse_hgvs(&format!("{accession}:g.3_4del")).unwrap())
            .unwrap()
            .record;
        assert_eq!(
            record_fields(&record),
            (
                accession.to_string(),
                2,
                "CGT".to_string(),
                vec!["C".to_string()]
            )
        );
    }
}

#[test]
fn exact_present_sibling_controls_keep_the_requested_versions_alleles() {
    let transcript = fixture_transcript();
    for (accession, sibling) in UNKNOWN_CONTIGS.into_iter().zip(SIBLING_CONTIGS) {
        let dir = super::issue_2342_exact_genomic_reference::indexed_reference(&[
            (accession, "GGAATTCC"),
            (sibling, "AACCGGTT"),
        ]);
        let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
        let converter = HgvsToVcfConverter::new(&transcript, &provider);
        for (edit, pos, reference, alternate) in [
            ("3del", 2, "GA", "G"),
            ("3delA", 2, "GA", "G"),
            ("3_4insA", 3, "A", "AA"),
            ("3_4delinsA", 2, "GAA", "GA"),
            ("3dup", 3, "A", "AA"),
            ("3_4inv", 3, "AA", "TT"),
            ("3A>G", 3, "A", "G"),
        ] {
            let input = format!("{accession}:g.{edit}");
            let record = converter
                .convert(&parse_hgvs(&input).unwrap())
                .unwrap()
                .record;
            assert_eq!(
                record_fields(&record),
                (
                    accession.to_string(),
                    pos,
                    reference.to_string(),
                    vec![alternate.to_string()]
                ),
                "{input}"
            );
        }
        // Pin every fetch-dependent branch, including its recovered alleles.
        let expected = [
            (2, "GA", "G"),
            (2, "GA", "G"),
            (3, "A", "AA"),
            (2, "GAA", "GA"),
            (3, "AA", "AA"),
            (3, "A", "AA"),
            (3, "A", "AA"),
            (3, "AA", "TT"),
            (3, "A", "G"),
            (3, "A", "AAA"),
            (3, "A", "A"),
        ];
        let (symbolic, variants): (Vec<_>, Vec<_>) = reference_dependent_variants(accession)
            .into_iter()
            .partition(|variant| {
                matches!(
                    variant.loc_edit.edit.inner(),
                    Some(NaEdit::CopyNumber { .. })
                )
            });
        // The parent exact-mode contract rejects symbolic lowering even when
        // the requested reference is available; legacy CNV output is separate.
        assert!(!symbolic.is_empty());
        for variant in symbolic {
            let error = converter
                .convert(&HgvsVariant::Genome(variant))
                .unwrap_err();
            assert!(
                matches!(
                    error,
                    FerroError::ConversionError { ref msg }
                        if msg == "Exact conversion requires nonempty literal VCF alleles (A, C, G, T or N)"
                ),
                "{accession}: {error}"
            );
        }
        assert_eq!(variants.len(), expected.len());
        for (variant, (pos, reference, alternate)) in variants.into_iter().zip(expected) {
            let input = variant.to_string();
            let record = converter
                .convert(&HgvsVariant::Genome(variant))
                .unwrap()
                .record;
            assert_eq!(
                record_fields(&record),
                (
                    accession.to_string(),
                    pos,
                    reference.to_string(),
                    vec![alternate.to_string()]
                ),
                "{input}"
            );
        }
    }
}

/// Repeat counts describe total copies, not an insertion after the named base.
/// In GGAATTCC, g.3A[2] would leave the haplotype unchanged. Until exact repeat
/// lowering models that replacement, it must refuse rather than add two As.
#[test]
fn exact_versioned_contig_repeats_are_explicitly_refused() {
    let transcript = fixture_transcript();
    for accession in UNKNOWN_CONTIGS {
        let dir = super::issue_2342_exact_genomic_reference::indexed_reference(&[(
            accession, "GGAATTCC",
        )]);
        let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
        let converter = HgvsToVcfConverter::new(&transcript, &provider);
        for count in [1, 2, 3] {
            let mut variant = genomic(&format!("{accession}:g.3A>G"));
            variant.loc_edit.edit = Mu::Certain(NaEdit::Repeat {
                sequence: Some(Sequence::from_str("A").unwrap()),
                count: RepeatCount::Exact(count),
                additional_counts: vec![],
                trailing: None,
            });
            let result = converter.convert(&HgvsVariant::Genome(variant));
            assert!(
                matches!(&result, Err(FerroError::ConversionError { msg }) if msg.contains("Repeat lowering with an exact genomic reference is not supported")),
                "{accession}, total copies {count}: {result:?}"
            );
        }
    }
}

#[test]
fn compound_genomic_references_are_refused_by_both_entry_points() {
    let transcript = fixture_transcript();
    let provider = MockProvider::new();
    let converter = HgvsToVcfConverter::new(&transcript, &provider);
    for accession in [
        "NC_000023.11(LRG_199)",
        "NW_003315947.1(NG_000007.3)",
        "NT_167244.2(NM_000088.3)",
        "NC_007112.7(NM_000088.3)",
    ] {
        let input = format!("{accession}:g.2A>G");
        let variant = genomic(&input);
        assert!(variant.accession.genomic_context.is_some(), "{input}");
        for result in [
            genomic_hgvs_to_vcf(&variant),
            converter
                .convert(&HgvsVariant::Genome(variant))
                .map(|converted| converted.record),
        ] {
            assert!(
                matches!(&result, Err(FerroError::ConversionError { msg }) if msg.contains("compound genomic reference") && msg.contains(accession)),
                "{input}: {result:?}"
            );
        }
    }
}

#[test]
fn gene_symbol_selectors_and_legacy_alias_reference_reads_remain_supported() {
    let transcript = fixture_transcript();
    let dir = super::issue_2342_exact_genomic_reference::indexed_reference(&[
        ("chr1", "AACCGGTT"),
        ("chrM", "AACCGGTT"),
    ]);
    let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
    let converter = HgvsToVcfConverter::new(&transcript, &provider);
    for (accession, chrom) in [
        ("NC_000001.10", "chr1"),
        ("NC_000001.11", "chr1"),
        ("NC_012920.1", "chrM"),
    ] {
        let record = converter
            .convert(&parse_hgvs(&format!("{accession}:g.3del")).unwrap())
            .unwrap()
            .record;
        assert_eq!(
            record_fields(&record),
            (
                chrom.to_string(),
                2,
                "AC".to_string(),
                vec!["A".to_string()]
            )
        );
    }
    let variant = genomic("NC_000023.11(BRCA1):g.2A>G");
    assert!(variant.accession.genomic_context.is_none());
    assert_eq!(variant.gene_symbol.as_deref(), Some("BRCA1"));
    let expected = (
        "chrX".to_string(),
        2,
        "A".to_string(),
        vec!["G".to_string()],
    );
    assert_eq!(
        record_fields(&genomic_hgvs_to_vcf(&variant).unwrap()),
        expected
    );
    assert_eq!(
        record_fields(
            &converter
                .convert(&HgvsVariant::Genome(variant))
                .unwrap()
                .record
        ),
        expected
    );
}

#[cfg(feature = "web-service")]
#[tokio::test]
async fn service_refuses_compound_genomic_references_but_keeps_plain_and_gene_selectors() {
    use axum::{extract::State, response::Json};
    use ferro_hgvs::service::config::ServiceConfig;
    use ferro_hgvs::service::handlers::vcf_convert::hgvs_to_vcf;
    use ferro_hgvs::service::server::{AppState, HealthCache};
    use ferro_hgvs::service::tools::ToolManager;
    use ferro_hgvs::service::types::{GenomeBuild as ServiceBuild, HgvsToVcfRequest};
    use std::sync::Arc;

    let state = AppState {
        tool_manager: Arc::new(ToolManager::empty()),
        config: Arc::new(ServiceConfig::default()),
        health_cache: HealthCache::default(),
        cdot: None,
        reference: None,
        liftover: None,
    };
    for accession in [
        "NC_000023.11(LRG_199)",
        "NW_003315947.1(NG_000007.3)",
        "NT_167244.2(NM_000088.3)",
        "NC_007112.7(NM_000088.3)",
    ] {
        let input = format!("{accession}:g.2A>G");
        let response = hgvs_to_vcf(
            State(state.clone()),
            Json(HgvsToVcfRequest {
                hgvs: input.clone(),
                build: ServiceBuild::GRCh38,
            }),
        )
        .await
        .unwrap()
        .0;
        assert!(response.vcf.is_none(), "{input}: {response:?}");
        assert_eq!(response.error.as_deref(), Some("HGVS description cannot be converted to a single VCF record with the available reference data"), "{input}");
    }
    for (accession, chrom) in [
        ("NC_007112.7", "NC_007112.7"),
        ("NT_167244.2", "NT_167244.2"),
        ("NW_003315947.1", "NW_003315947.1"),
        ("NC_000023.11(BRCA1)", "chrX"),
    ] {
        let input = format!("{accession}:g.2A>G");
        let response = hgvs_to_vcf(
            State(state.clone()),
            Json(HgvsToVcfRequest {
                hgvs: input.clone(),
                build: ServiceBuild::GRCh38,
            }),
        )
        .await
        .unwrap()
        .0;
        assert_eq!(response.error, None, "{input}");
        let record = response.vcf.unwrap();
        assert_eq!(
            (
                record.chrom.as_str(),
                record.pos,
                record.ref_allele.as_str(),
                record.alt.as_str()
            ),
            (chrom, 2, "A", "G"),
            "{input}"
        );
    }
}

fn snv(chrom: &str) -> VcfRecord {
    VcfRecord::snv(chrom, 1500, 'A', 'G')
}

fn record_fields(record: &VcfRecord) -> (String, u64, String, Vec<String>) {
    (
        record.chrom.clone(),
        record.pos,
        record.reference.clone(),
        record.alternate.clone(),
    )
}

#[test]
fn unknown_refseq_vcf_hgvs_vcf_round_trips_preserve_contig_position_and_alleles() {
    let mut expected = Vec::new();
    let mut actual = Vec::new();
    for chrom in UNKNOWN_CONTIGS {
        let input = snv(chrom);
        let hgvs = vcf_to_genomic_hgvs(&input, 0).unwrap();
        assert_eq!(hgvs.to_string(), format!("{chrom}:g.1500A>G"));
        actual.push(record_fields(&genomic_hgvs_to_vcf(&hgvs).unwrap()));
        expected.push(record_fields(&input));
    }
    assert_eq!(actual, expected);
}

fn fixture_transcript() -> Transcript {
    Transcript::new(
        "NM_TEST.1".to_string(),
        None,
        Strand::Plus,
        None,
        None,
        None,
        vec![],
        None,
        None,
        None,
        GenomeBuild::GRCh38,
        ManeStatus::None,
        None,
        None,
    )
}

/// Both converters share the accession helper, even though the provider-aware
/// API requires a transcript for genomic inputs that do not use its mapping.
#[test]
fn both_conversion_apis_preserve_unknown_contigs_and_known_human_aliases() {
    let transcript = fixture_transcript();
    let provider = MockProvider::new();
    let converter = HgvsToVcfConverter::new(&transcript, &provider);
    let cases = [
        ("NC_007112.7", "NC_007112.7"),
        ("NT_167244.2", "NT_167244.2"),
        ("NW_003315947.1", "NW_003315947.1"),
        ("NC_060925.1", "NC_060925.1"),
        ("NC_000001.99", "NC_000001.99"),
        ("NC_000001.10", "chr1"),
        ("NC_000001.11", "chr1"),
        ("NC_012920.1", "chrM"),
    ];
    let mut expected = Vec::new();
    let mut simple = Vec::new();
    let mut with_provider = Vec::new();
    for (accession, chrom) in cases {
        let input = parse_hgvs(&format!("{accession}:g.1500A>G")).unwrap();
        let HgvsVariant::Genome(genomic) = &input else {
            panic!("expected genomic variant");
        };
        expected.push(record_fields(&snv(chrom)));
        simple.push(record_fields(&genomic_hgvs_to_vcf(genomic).unwrap()));
        with_provider.push(record_fields(&converter.convert(&input).unwrap().record));
    }
    assert_eq!(simple, expected);
    assert_eq!(with_provider, expected);
}

#[test]
fn mitochondrial_axis_still_maps_to_chrm() {
    let transcript = fixture_transcript();
    let provider = MockProvider::new();
    let input = parse_hgvs("NC_012920.1:m.1500A>G").unwrap();
    let output = HgvsToVcfConverter::new(&transcript, &provider)
        .convert(&input)
        .unwrap();
    assert_eq!(record_fields(&output.record), record_fields(&snv("chrM")));
}

fn run_cli(lines: &str, format: &str) -> std::process::Output {
    let mut input = tempfile::NamedTempFile::new().unwrap();
    input.write_all(lines.as_bytes()).unwrap();
    input.flush().unwrap();
    Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(["hgvs-to-vcf", "-i"])
        .arg(input.path())
        .args(["-f", format])
        .output()
        .unwrap()
}

#[test]
fn cli_formats_preserve_unknown_contigs_and_human_aliases() {
    let cases = [
        ("NC_007112.7", "NC_007112.7"),
        ("NT_167244.2", "NT_167244.2"),
        ("NW_003315947.1", "NW_003315947.1"),
        ("NC_000001.99", "NC_000001.99"),
        ("NC_000001.10", "chr1"),
        ("NC_000001.11", "chr1"),
        ("NC_012920.1", "chrM"),
    ];
    let lines: String = cases
        .iter()
        .map(|(acc, _)| format!("{acc}:g.1500A>G\n"))
        .collect();
    for format in ["text", "json", "vcf"] {
        let output = run_cli(&lines, format);
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{format}: {stderr}");
        assert!(stderr.is_empty(), "{format}: {stderr}");
        let stdout = String::from_utf8(output.stdout).unwrap();
        let rows: Vec<_> = stdout
            .lines()
            .filter(|line| !line.starts_with('#'))
            .collect();
        assert_eq!(rows.len(), cases.len(), "{format}: {stdout}");
        for (row, (accession, chrom)) in rows.iter().zip(cases) {
            let hgvs = format!("{accession}:g.1500A>G");
            match format {
                "text" => assert_eq!(*row, format!("{hgvs} -> {chrom}:1500:A/G")),
                "json" => assert_eq!(
                    serde_json::from_str::<serde_json::Value>(row).unwrap(),
                    serde_json::json!({"hgvs": hgvs, "chrom": chrom, "pos": 1500, "ref": "A", "alt": "G"}),
                ),
                // No FILTER was applied, so FILTER is missing (`.`), not PASS (#2339).
                "vcf" => assert_eq!(*row, format!("{chrom}\t1500\t.\tA\tG\t.\t.\t.")),
                _ => unreachable!(),
            }
        }
    }
}

#[test]
fn unsupported_record_does_not_discard_unknown_contig_siblings() {
    let output = run_cli(
        "NC_007112.7:g.1500A>G\nNM_000088.3:c.459A>G\nNW_003315947.1:g.1500A>G\n",
        "vcf",
    );
    assert!(!output.status.success());
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(
        stderr.contains("ERROR (line 2): NM_000088.3:c.459A>G"),
        "{stderr}"
    );
    assert!(
        stderr.contains("1 variant(s) failed to convert"),
        "{stderr}"
    );
    let stdout = String::from_utf8(output.stdout).unwrap();
    let rows: Vec<_> = stdout
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect();
    assert_eq!(
        rows,
        [
            "NC_007112.7\t1500\t.\tA\tG\t.\t.\t.",
            "NW_003315947.1\t1500\t.\tA\tG\t.\t.\t.",
        ]
    );
}
