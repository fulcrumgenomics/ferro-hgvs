//! GENCODE PAR-Y references must retain typed identity, not just round-trip text.

use ferro_hgvs::error_handling::{ErrorConfig, ErrorType};
use ferro_hgvs::hgvs::parser::{parse_hgvs, parse_hgvs_with_config};
use ferro_hgvs::hgvs::variant::HgvsVariant;
use ferro_hgvs::FerroError;

fn parse(input: &str, mode: &str) -> Result<HgvsVariant, FerroError> {
    match mode {
        "plain" => parse_hgvs(input),
        "strict" => parse_hgvs_with_config(input, ErrorConfig::strict()).map(|r| r.result),
        "lenient" => parse_hgvs_with_config(input, ErrorConfig::lenient()).map(|r| r.result),
        _ => unreachable!("unknown test mode"),
    }
}

#[test]
fn tagged_references_preserve_primary_identity_and_context() {
    // The compound inputs already rendered identically before the fix, but their
    // primary reference was the chromosome and their transcript became a gene.
    let cases = [
        ("ENST00000000001.1_PAR_Y:c.1A>G", "ENST", None, None),
        ("ENST00000000001.1_PAR_Y:n.1A>G", "ENST", None, None),
        ("ENST00000000001.1_PAR_Y:r.1a>g", "ENST", None, None),
        (
            "NC_000024.10(ENST00000000001.1_PAR_Y):c.51+400A>G",
            "ENST",
            Some("NC_000024.10"),
            None,
        ),
        (
            "NC_000024.9(ENST00000000001.1_PAR_Y):n.51+400A>G",
            "ENST",
            Some("NC_000024.9"),
            None,
        ),
        (
            "ENST00000000001.1_PAR_Y(GENE):c.1A>G",
            "ENST",
            None,
            Some("GENE"),
        ),
        ("ENSP00000000001.1_PAR_Y:p.Gly2Arg", "ENSP", None, None),
        ("ENSG00000000001.1_PAR_Y:g.1A>G", "ENSG", None, None),
    ];
    let mut failures = Vec::new();
    for (input, prefix, context, gene) in cases {
        for mode in ["plain", "strict", "lenient"] {
            let variant = match parse(input, mode) {
                Ok(variant) => variant,
                Err(error) => {
                    failures.push(format!("{mode} {input}: {error}"));
                    continue;
                }
            };
            let accession = variant.accession().expect("reference-bearing variant");
            let expected_key = format!("{prefix}00000000001.1_PAR_Y");
            let actual_context = accession.genomic_context.as_ref().map(|a| a.full());
            if accession.transcript_accession() != expected_key
                || accession.version != Some(1)
                || accession.prefix.as_ref() != prefix
                || actual_context.as_deref() != context
                || variant.gene_symbol() != gene
            {
                failures.push(format!("{mode} {input}: {variant:?}"));
                continue;
            }
            assert!(accession.validate_ensembl(), "{mode} {input}");
            let expected_full = context.map_or_else(
                || expected_key.clone(),
                |outer| format!("{outer}({expected_key})"),
            );
            assert_eq!(accession.full(), expected_full, "{mode} {input}");
            assert_eq!(accession.to_string(), expected_full, "{mode} {input}");
            let expected_base = context.map_or_else(
                || format!("{prefix}00000000001_PAR_Y"),
                |outer| format!("{outer}({prefix}00000000001_PAR_Y)"),
            );
            assert_eq!(accession.base(), expected_base, "{mode} {input}");
            // Transcript-class display still drops a gene annotation; parsing
            // retains the field. This is the existing selector policy.
            let expected_display = input.replace("(GENE)", "");
            assert_eq!(variant.to_string(), expected_display, "{mode} {input}");
            let reparsed = parse(&expected_display, mode).unwrap();
            assert_eq!(reparsed.accession(), variant.accession(), "{mode} {input}");
            let json = serde_json::to_string(&variant).unwrap();
            let decoded: HgvsVariant = serde_json::from_str(&json).unwrap();
            assert_eq!(decoded, variant, "{mode} {input}");
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn tagged_and_untagged_twins_have_distinct_identity() {
    use std::collections::HashSet;

    for mode in ["plain", "strict", "lenient"] {
        let tagged = parse("ENST00000000001.1_PAR_Y:c.1A>G", mode).unwrap();
        let plain = parse("ENST00000000001.1:c.1A>G", mode).unwrap();
        let tagged_accession = tagged.accession().unwrap();
        let plain_accession = plain.accession().unwrap();
        assert_ne!(tagged_accession, plain_accession);
        assert_eq!(HashSet::from([tagged_accession, plain_accession]).len(), 2);
        let mut next_version = tagged_accession.clone();
        next_version.version = Some(2);
        assert_eq!(
            next_version.transcript_accession(),
            "ENST00000000001.2_PAR_Y"
        );
        assert_ne!(next_version, *tagged_accession);
    }
}

#[test]
fn provider_lookup_and_normalization_do_not_select_the_untagged_twin() {
    use ferro_hgvs::normalize::{NormalizeConfig, Normalizer};
    use ferro_hgvs::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
    use ferro_hgvs::reference::{JsonProvider, ReferenceProvider};
    use std::sync::Arc;

    let mut provider = JsonProvider::new();
    for (id, sequence) in [
        ("ENST00000000001.1", "ATGAAATAA"),
        ("ENST00000000001.1_PAR_Y", "ACGAAATAA"),
    ] {
        provider.add_transcript(Transcript::new(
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
        ));
    }
    let provider = Arc::new(provider);
    let normalizer = Normalizer::with_config(Arc::clone(&provider), NormalizeConfig::strict());
    for input in [
        "ENST00000000001.1_PAR_Y:c.2C>T",
        "ENST00000000001.1_PAR_Y(PAR):c.2C>T",
        "NC_000024.10(ENST00000000001.1_PAR_Y):c.2C>T",
    ] {
        for mode in ["plain", "strict", "lenient"] {
            let variant = parse(input, mode).unwrap();
            let accession = variant.accession().unwrap();
            let transcript = provider.get_transcript_for_accession(accession).unwrap();
            assert_eq!(transcript.id, "ENST00000000001.1_PAR_Y");
            assert_eq!(transcript.sequence.as_deref(), Some("ACGAAATAA"));
            let normalized = normalizer.normalize(&variant).unwrap();
            assert_eq!(normalized.to_string(), input.replace("(PAR)", ""));
            assert_eq!(normalized.accession(), variant.accession());
            assert_eq!(normalized.gene_symbol(), variant.gene_symbol());
            assert_eq!(normalizer.normalize(&normalized).unwrap(), normalized);
        }
    }
}

#[test]
fn version_requirement_and_padding_match_ordinary_ensembl() {
    for (spelling, version) in [("0", 0), ("1", 1), ("01", 1), ("4294967295", u32::MAX)] {
        for mode in ["plain", "strict", "lenient"] {
            let plain = parse(&format!("ENST00000000001.{spelling}:c.1A>G"), mode).unwrap();
            let tagged = parse(&format!("ENST00000000001.{spelling}_PAR_Y:c.1A>G"), mode).unwrap();
            assert_eq!(tagged.accession().unwrap().version, Some(version));
            assert_eq!(
                tagged.accession().unwrap().version,
                plain.accession().unwrap().version
            );
            assert_eq!(
                tagged.to_string(),
                format!("ENST00000000001.{version}_PAR_Y:c.1A>G")
            );
        }
    }
    let input = "ENST00000000001_PAR_Y:c.1A>G";
    assert!(parse(input, "strict").is_err());
    for mode in ["plain", "lenient"] {
        let tagged = parse(input, mode).unwrap();
        assert_eq!(tagged.accession().unwrap().version, None);
        assert_eq!(
            tagged.accession().unwrap().transcript_accession(),
            "ENST00000000001_PAR_Y"
        );
        assert_eq!(tagged.to_string(), input);
    }
    let tagged = parse_hgvs_with_config(input, ErrorConfig::lenient()).unwrap();
    let plain = parse_hgvs_with_config("ENST00000000001:c.1A>G", ErrorConfig::lenient()).unwrap();
    for parsed in [tagged, plain] {
        assert_eq!(
            parsed
                .warnings
                .iter()
                .map(|w| w.error_type)
                .collect::<Vec<_>>(),
            [ErrorType::MissingVersion]
        );
    }
}

#[test]
fn suffix_rendering_and_validation_are_limited_to_ensembl_identity() {
    use ferro_hgvs::hgvs::variant::Accession;

    for prefix in ["ENST", "ENSG", "ENSP", "ENSE", "ENSR", "ENSMUST"] {
        let accession = Accession::new(prefix, "00000000001_PAR_Y", Some(1));
        assert!(accession.validate_ensembl());
        assert_eq!(accession.full(), format!("{prefix}00000000001.1_PAR_Y"));
        assert_eq!(accession.base(), format!("{prefix}00000000001_PAR_Y"));
    }
    for number in [
        "0000000000_PAR_Y",
        "0000000000000000_PAR_Y",
        "00000000001_PAR_Y_PAR_Y",
        "opaque_PAR_Y",
    ] {
        assert!(!Accession::new("ENST", number, Some(1)).validate_ensembl());
    }
    for (accession, expected) in [
        (
            Accession::with_style("custom", "00000000001_PAR_Y", Some(1), true),
            "custom00000000001_PAR_Y.1",
        ),
        (
            Accession::with_style("ENST", "00000000001_PAR_Y", Some(1), false),
            "ENST_00000000001_PAR_Y.1",
        ),
        (
            Accession::with_style("ENST", "opaque_PAR_Y", Some(1), true),
            "ENSTopaque_PAR_Y.1",
        ),
    ] {
        assert_eq!(accession.full(), expected);
    }
}

#[test]
fn suffix_recognition_does_not_widen_other_identifier_grammars() {
    for mode in ["plain", "strict", "lenient"] {
        for accession in [
            "ENST00000000001.1_PAR_X",
            "ENST00000000001.1_par_y",
            "ENST00000000001.1_PAR_Y_EXTRA",
            "ENST00000000001.1_PAR_Y_PAR_Y",
            "ENST00000000001_PAR_Y.1",
            "ENST00000000001.4294967296_PAR_Y",
            "NM_000068.1_PAR_Y",
        ] {
            assert!(
                parse(&format!("{accession}:c.1A>G"), mode).is_err(),
                "{mode} {accession}"
            );
        }
        for accession in ["ENST00000000001.1", "tx1.1_PAR_Y", "NM_000068.1"] {
            let input = format!("{accession}:c.1A>G");
            let variant = parse(&input, mode).unwrap();
            assert_eq!(
                variant.accession().unwrap().transcript_accession(),
                accession
            );
            assert_eq!(variant.to_string(), input);
        }
    }
}
