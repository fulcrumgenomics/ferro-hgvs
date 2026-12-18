//! `ferro <subcommand> --format json` escapes the strings it writes (#2323).
//!
//! #2321 fixed the two `vcf-to-hgvs` lines. The other subcommands built their
//! JSON with `format!` templates of the form `"key": "{}"`, so a `"`, `\` or
//! control character in a value produced a line that is not JSON while the
//! command still exited 0. Each test here feeds a value carrying all three
//! (where the command accepts it), parses every stdout line as JSON and checks
//! the value came through unchanged. The last test pins the exact text of an
//! ordinary line per subcommand, so the layout does not move.

use super::common::{run_ferro_stdin, write_with_suffix};

/// A `"`, a `\` and a tab: the characters a template without escaping breaks on.
const NASTY: &str = "\"x\\y\t";

/// Run `ferro <args>`; return stdout, asserting the command succeeded.
fn ferro_ok(args: &[&str]) -> String {
    let out = run_ferro_stdin(args, "");
    assert!(
        out.status.success(),
        "ferro {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

/// The single stdout line of `ferro <args>`, parsed as a JSON object.
fn json_line(args: &[&str]) -> serde_json::Value {
    let stdout = ferro_ok(args);
    let lines: Vec<_> = stdout.lines().collect();
    assert_eq!(lines.len(), 1, "expected one line: {stdout}");
    serde_json::from_str(lines[0]).unwrap_or_else(|e| panic!("not JSON ({e}): {}", lines[0]))
}

/// A one-block chain file mapping `source` positions 0..1000 onto `target`
/// positions 100..1100.
fn chain_file(source: &str, target: &str) -> tempfile::NamedTempFile {
    write_with_suffix(
        ".chain",
        &format!("chain 1000 {source} 10000 + 0 1000 {target} 10000 + 100 1100 1\n1000\n\n"),
    )
}

/// `hgvs-to-vcf` echoes the positional argument, which is not trimmed.
#[test]
fn hgvs_to_vcf_escapes_the_input() {
    let input = "NC_000001.11:g.12345A>G\t";
    let line = json_line(&["hgvs-to-vcf", "-f", "json", input]);
    assert_eq!(line["hgvs"], input);
    assert_eq!(line["chrom"], "chr1");
    assert_eq!(line["pos"], 12345);
    assert_eq!(line["ref"], "A");
    assert_eq!(line["alt"], "G");
}

/// Lenient parsing repairs an embedded tab but echoes it in `input` and quotes
/// it in the W2003 correction message.
#[test]
fn parse_escapes_the_input_and_the_correction_message() {
    let input = "NC_000001.11:g.12345\tA>G";
    let line = json_line(&["parse", "-f", "json", "--error-mode", "lenient", input]);
    assert_eq!(line["input"], input);
    assert_eq!(line["parsed"], "NC_000001.11:g.12345A>G");
    let corrections = line["corrections"].as_array().unwrap();
    assert_eq!(corrections.len(), 1, "{line}");
    assert_eq!(corrections[0]["code"], "W2003");
    assert!(
        corrections[0]["message"].as_str().unwrap().contains('\t'),
        "{line}"
    );
}

/// Same repair as `parse`; `normalize` writes it on its own template.
#[test]
fn normalize_escapes_the_input_and_the_correction_message() {
    let input = "NC_000001.11:g.12345\tA>G";
    let line = json_line(&["normalize", "-f", "json", "--error-mode", "lenient", input]);
    assert_eq!(line["input"], input);
    assert_eq!(line["output"], "NC_000001.11:g.12345A>G");
    let corrections = line["corrections"].as_array().unwrap();
    assert_eq!(corrections.len(), 1, "{line}");
    assert_eq!(corrections[0]["code"], "W2003");
    assert!(
        corrections[0]["message"].as_str().unwrap().contains('\t'),
        "{line}"
    );
    assert_eq!(line["warnings"], serde_json::json!([]));
}

/// A lifted position: both contig names come from the chain file.
#[test]
fn liftover_escapes_the_source_and_target_contigs() {
    let source = format!("chr{NASTY}1");
    let target = format!("chr{NASTY}2");
    // A chain file splits on whitespace, so its contigs cannot carry the tab.
    let (source, target) = (source.replace('\t', ""), target.replace('\t', ""));
    let chain = chain_file(&source, &target);
    let line = json_line(&[
        "liftover",
        "--chain",
        chain.path().to_str().unwrap(),
        "-f",
        "json",
        &format!("{source}:50"),
    ]);
    assert_eq!(line["source"], format!("{source}:50"));
    assert_eq!(line["target"], format!("{target}:150"));
    assert_eq!(line["chain_id"], 1);
}

/// An unlifted position: the error goes to stdout and embeds the contig.
#[test]
fn liftover_escapes_the_source_and_the_error() {
    let chain = chain_file("chr1", "chr1");
    let source = format!("chr{NASTY}:50");
    let line = json_line(&[
        "liftover",
        "--chain",
        chain.path().to_str().unwrap(),
        "-f",
        "json",
        &source,
    ]);
    assert_eq!(line["source"], source);
    let error = line["error"].as_str().unwrap();
    assert!(error.contains(&source), "{line}");
}

/// Identical sequences: `reference` and `observed` are echoed unvalidated.
#[test]
fn describe_escapes_the_sequences_when_no_variant_is_found() {
    let seq = format!("AC{NASTY}GT");
    let line = json_line(&[
        "describe",
        "--reference",
        &seq,
        "--observed",
        &seq,
        "-f",
        "json",
    ]);
    assert_eq!(line["reference"], seq);
    assert_eq!(line["observed"], seq);
    assert_eq!(line["hgvs"], serde_json::json!([]));
}

/// The `hgvs` array elements embed `--accession`, which is not validated.
#[test]
fn describe_escapes_the_accession_in_the_hgvs_array() {
    let accession = format!("NM_{NASTY}");
    let line = json_line(&[
        "describe",
        "--reference",
        "ACGTACGT",
        "--observed",
        "ACCTACGT",
        "--accession",
        &accession,
        "-f",
        "json",
    ]);
    assert_eq!(line["variants"], 1);
    assert_eq!(
        line["hgvs"],
        serde_json::json!([format!("{accession}:g.3G>C")])
    );
}

/// `effect` reads `V600E` and ignores what follows, but echoes all of it.
#[test]
fn effect_escapes_the_variant() {
    let variant = format!("V600E{NASTY}");
    let line = json_line(&["effect", "-f", "json", &variant]);
    assert_eq!(line["variant"], variant);
    assert_eq!(
        line["consequences"],
        serde_json::json!(["missense_variant"])
    );
    assert_eq!(line["impact"], "MODERATE");
}

/// `backtranslate` echoes the positional argument the same way.
#[test]
fn backtranslate_escapes_the_variant() {
    let variant = format!("V600E{NASTY}");
    let line = json_line(&["backtranslate", "-f", "json", &variant]);
    assert_eq!(line["variant"], variant);
    assert_eq!(line["ref_aa"], "Val");
    assert_eq!(line["alt_aa"], "Glu");
    assert!(
        !line["codon_changes"].as_array().unwrap().is_empty(),
        "{line}"
    );
}

/// With `--ref-aa`/`--alt-aa` only the first character is validated, and the
/// label is built from both values verbatim.
#[test]
fn backtranslate_escapes_the_label_built_from_the_amino_acid_flags() {
    let (ref_aa, alt_aa) = (format!("V{NASTY}"), "E\\".to_string());
    let line = json_line(&[
        "backtranslate",
        "-f",
        "json",
        "--ref-aa",
        &ref_aa,
        "--alt-aa",
        &alt_aa,
    ]);
    assert_eq!(line["variant"], format!("{ref_aa}->{alt_aa}"));
    assert_eq!(line["ref_aa"], "Val");
    assert_eq!(line["alt_aa"], "Glu");
}

/// `generate` echoes `--accession` and embeds it in `hgvs`; `--validate` only
/// warns, so the line is still written.
#[test]
fn generate_escapes_the_accession_and_the_hgvs() {
    let accession = format!("NM_{NASTY}");
    let line = json_line(&[
        "generate",
        "--accession",
        &accession,
        "--coord",
        "c",
        "--variant-type",
        "sub",
        "--pos",
        "10",
        "--ref-base",
        "A",
        "--alt-base",
        "G",
        "-f",
        "json",
    ]);
    assert_eq!(line["accession"], accession);
    assert_eq!(line["hgvs"], format!("{accession}:c.10A>G"));
    assert_eq!(line["valid"], false);
}

/// The exact text of an ordinary line per subcommand: escaping changes only
/// values that need it, never the layout.
#[test]
fn ordinary_json_lines_are_unchanged() {
    let chain = chain_file("chr1", "chr1");
    let chain = chain.path().to_str().unwrap();
    let cases: &[(&[&str], &str)] = &[
        (
            &["hgvs-to-vcf", "-f", "json", "NC_000001.11:g.12345A>G"],
            r#"{"hgvs": "NC_000001.11:g.12345A>G", "chrom": "chr1", "pos": 12345, "ref": "A", "alt": "G"}"#,
        ),
        (
            &["parse", "-f", "json", "NC_000001.11:g.12345A>G"],
            r#"{"input": "NC_000001.11:g.12345A>G", "parsed": "NC_000001.11:g.12345A>G", "status": "ok", "corrections": []}"#,
        ),
        (
            &["normalize", "-f", "json", "NC_000001.11:g.12345A>G"],
            r#"{"input": "NC_000001.11:g.12345A>G", "output": "NC_000001.11:g.12345A>G", "status": "ok", "corrections": [], "warnings": []}"#,
        ),
        (
            &["liftover", "--chain", chain, "-f", "json", "chr1:50"],
            r#"{"source": "chr1:50", "target": "chr1:150", "chain_id": 1}"#,
        ),
        (
            &["liftover", "--chain", chain, "-f", "json", "chr2:50"],
            r#"{"source": "chr2:50", "error": "Invalid coordinates: No chain found for chr2:50 in GRCh37 -> GRCh38 liftover. Position may not exist in GRCh38 (deleted region) or contig name may differ."}"#,
        ),
        (
            &[
                "describe",
                "--reference",
                "ACGT",
                "--observed",
                "ACGT",
                "-f",
                "json",
            ],
            r#"{"reference": "ACGT", "observed": "ACGT", "hgvs": [], "message": "No variants detected"}"#,
        ),
        (
            &[
                "describe",
                "--reference",
                "ACGTACGT",
                "--observed",
                "ACCTACGT",
                "--accession",
                "NC_000001.11",
                "-f",
                "json",
            ],
            r#"{"reference_length": 8, "observed_length": 8, "variants": 1, "hgvs": ["NC_000001.11:g.3G>C"]}"#,
        ),
        (
            &["effect", "-f", "json", "V600E"],
            r#"{"variant": "V600E", "consequences": ["missense_variant"], "impact": "MODERATE", "is_high_impact": false}"#,
        ),
        (
            &["backtranslate", "-f", "json", "V600E"],
            r#"{"variant": "V600E", "ref_aa": "Val", "alt_aa": "Glu", "codon_changes": [{"ref_codon": "GTA", "alt_codon": "GAA", "position": 2}, {"ref_codon": "GTG", "alt_codon": "GAG", "position": 2}]}"#,
        ),
        (
            &[
                "generate",
                "--accession",
                "NM_000088.3",
                "--coord",
                "c",
                "--variant-type",
                "sub",
                "--pos",
                "10",
                "--ref-base",
                "A",
                "--alt-base",
                "G",
                "-f",
                "json",
            ],
            r#"{"hgvs": "NM_000088.3:c.10A>G", "accession": "NM_000088.3", "coord": "c", "type": "sub", "position": 10, "valid": true}"#,
        ),
    ];
    for (args, want) in cases {
        assert_eq!(ferro_ok(args), format!("{want}\n"), "ferro {args:?}");
    }
}
