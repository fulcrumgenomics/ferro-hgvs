//! `ferro vcf-to-hgvs --format json` escapes the strings it writes (#2321).
//!
//! Both stdout lines were built with `format!` templates, so a `"` or `\` in a
//! value produced a line that is not JSON. On the genomic line every value is
//! now checked before it is written: CHROM must resolve to a RefSeq accession
//! and REF/ALT must be bases (#2305), so a CLI test cannot put a `"` or `\`
//! there. The unit test of `json_string` in `src/bin/ferro.rs` covers that
//! line's escaping. The transcript line still carries values from the
//! annotation file unchecked: the transcript ID (also part of `hgvs`) and the
//! gene symbol. Each test here edits the GFF in memory, parses the output as
//! JSON and checks the values came through unchanged. The exact text of an
//! ordinary transcript line is pinned here, and of an ordinary genomic line in
//! `issue_2294_vcf_build_flag.rs`.

use std::io::Write;
use std::process::{Command, Stdio};

const MICRO_GFF: &str = "tests/fixtures/annotation/refseq_chr21_micro.gff3";

/// Run `ferro vcf-to-hgvs -i - -f json <extra>` on `stdin`; return stdout.
fn vcf_to_hgvs_json(stdin: &str, extra: &[&str]) -> String {
    let mut child = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(["vcf-to-hgvs", "-i", "-", "-f", "json"])
        .args(extra)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn ferro");
    child
        .stdin
        .take()
        .unwrap()
        .write_all(stdin.as_bytes())
        .unwrap();
    let out = child.wait_with_output().expect("run ferro");
    assert!(
        out.status.success(),
        "ferro failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

/// Parse every stdout line as a JSON object, naming the line that is not.
fn parse_lines(stdout: &str) -> Vec<serde_json::Value> {
    stdout
        .lines()
        .map(|l| serde_json::from_str(l).unwrap_or_else(|e| panic!("not JSON ({e}): {l}")))
        .collect()
}

/// The micro GFF with `edit` applied, written to a temporary `.gff3` file.
fn edited_gff(edit: impl FnOnce(String) -> String) -> tempfile::NamedTempFile {
    let gff = edit(std::fs::read_to_string(MICRO_GFF).unwrap());
    let mut tf = tempfile::Builder::new().suffix(".gff3").tempfile().unwrap();
    tf.write_all(gff.as_bytes()).unwrap();
    tf.flush().unwrap();
    tf
}

/// The transcript lines of `stdout`, each parsed as JSON.
fn transcript_lines(stdout: &str) -> Vec<serde_json::Value> {
    parse_lines(stdout)
        .into_iter()
        .filter(|l| l.get("transcript").is_some())
        .collect()
}

/// A `"` and `\` in the GFF transcript ID reach two fields of the transcript
/// line: `transcript`, and `hgvs`, whose accession is that ID.
#[test]
fn a_quote_and_backslash_in_the_transcript_id_are_escaped_on_the_transcript_line() {
    let tx_id = r#"NR_"0272\28.1"#;
    let gff = edited_gff(|g| {
        assert!(
            g.contains("NR_027228.1"),
            "fixture no longer has NR_027228.1"
        );
        g.replace("NR_027228.1", tx_id)
    });
    let out = vcf_to_hgvs_json(
        "NC_000021.9\t5016910\tv1\tA\tG\t.\tPASS\t.\n",
        &["--gff", gff.path().to_str().unwrap()],
    );
    let lines = transcript_lines(&out);
    assert_eq!(lines.len(), 1, "{out}");
    assert_eq!(lines[0]["transcript"], tx_id);
    assert_eq!(lines[0]["gene"], "");
    // NR_027228.1 is on the minus strand, so the plus-strand A>G is n.269T>C.
    assert_eq!(lines[0]["hgvs"], format!("{tx_id}:n.269T>C"));
}

/// Each ALT of a multi-ALT record gets its own genomic line and its own escaped
/// transcript line, each with that ALT's values (#2299 converts the ALTs
/// independently).
#[test]
fn each_alt_of_a_multi_alt_record_gets_an_escaped_transcript_line() {
    let tx_id = r#"NR_"0272\28.1"#;
    let gene = r#"MIR"99\AHG"#;
    let gff = edited_gff(|g| {
        let anchor = "transcript_id=NR_027228.1;";
        assert!(g.contains(anchor), "fixture no longer has {anchor}");
        g.replacen(anchor, &format!("{anchor}gene={gene};"), 1)
            .replace("NR_027228.1", tx_id)
    });
    let out = vcf_to_hgvs_json(
        "NC_000021.9\t5016910\tv1\tA\tG,C\t.\tPASS\t.\n",
        &["--gff", gff.path().to_str().unwrap()],
    );
    // The genomic lines too: each carries its own ALT, the one #2299's loop binds.
    let genomic: Vec<_> = parse_lines(&out)
        .into_iter()
        .filter(|l| l.get("chrom").is_some())
        .collect();
    assert_eq!(genomic.len(), 2, "{out}");
    for (line, alt) in genomic.iter().zip(["G", "C"]) {
        assert_eq!(line["alt"], alt);
        assert_eq!(line["hgvs"], format!("NC_000021.9:g.5016910A>{alt}"));
    }
    let lines = transcript_lines(&out);
    assert_eq!(lines.len(), 2, "{out}");
    // Plus-strand G and C are C and G on the minus-strand transcript.
    for (line, tx_alt) in lines.iter().zip(["C", "G"]) {
        assert_eq!(line["transcript"], tx_id);
        assert_eq!(line["gene"], gene);
        assert_eq!(line["hgvs"], format!("{tx_id}:n.269T>{tx_alt}"));
    }
}

/// The transcript line's exact text for an ordinary record, so a change to its
/// layout is caught. (The genomic line's text is pinned in
/// `issue_2294_vcf_build_flag.rs`.)
#[test]
fn the_transcript_line_layout_is_unchanged() {
    let out = vcf_to_hgvs_json(
        "NC_000021.9\t5016910\tv1\tA\tG\t.\tPASS\t.\n",
        &["--gff", MICRO_GFF],
    );
    assert_eq!(
        out,
        "{\"chrom\": \"NC_000021.9\", \"pos\": 5016910, \"ref\": \"A\", \"alt\": \"G\", \
         \"hgvs\": \"NC_000021.9:g.5016910A>G\"}\n\
         {\"transcript\": \"NR_027228.1\", \"gene\": \"\", \"hgvs\": \"NR_027228.1:n.269T>C\"}\n"
    );
}

/// A `"` and `\` in the GFF gene symbol reach the transcript line's `gene`.
#[test]
fn a_quote_and_backslash_in_the_gene_symbol_are_escaped_on_the_transcript_line() {
    let gene = r#"MIR"99\AHG"#;
    let gff = edited_gff(|g| {
        let anchor = "transcript_id=NR_027228.1;";
        assert!(g.contains(anchor), "fixture no longer has {anchor}");
        g.replacen(anchor, &format!("{anchor}gene={gene};"), 1)
    });
    let out = vcf_to_hgvs_json(
        "NC_000021.9\t5016910\tv1\tA\tG\t.\tPASS\t.\n",
        &["--gff", gff.path().to_str().unwrap()],
    );
    let lines = transcript_lines(&out);
    assert_eq!(lines.len(), 1, "{out}");
    assert_eq!(lines[0]["transcript"], "NR_027228.1");
    assert_eq!(lines[0]["gene"], gene);
    assert_eq!(lines[0]["hgvs"], "NR_027228.1:n.269T>C");
}
