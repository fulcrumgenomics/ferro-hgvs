//! `ferro vcf-to-hgvs` and `ferro annotate-vcf` honour `--build` when parsing
//! VCF records (#2294).
//!
//! Both subcommands passed `--build` to the annotation loader only. Records read
//! from stdin went through `parse_vcf_line`, which always tags GRCh38, and
//! records read from a file through `open_vcf`, whose reader defaults to GRCh38.
//! So `vcf-to-hgvs --build GRCh37` emitted `NC_000001.11:g.100A>G` (the GRCh38
//! chromosome accession) where `NC_000001.10:g.100A>G` was asked for.
//!
//! `vcf-to-hgvs` is pinned on its output, for both input paths and for the
//! default build, so a fix that hard-coded GRCh37 would also fail. `annotate-vcf`
//! emits only transcript-level HGVS. The record's build does not enter it: an
//! intronic position is written on the genomic reference of the transcript's
//! placement (#2302), resolved on the build the annotation was loaded with,
//! which `--build` also sets. So there is no record-level effect to pin there. The
//! record-level build tagging that both subcommands now rely on is covered by the
//! `parse_vcf_line_with_build` doctest and
//! `vcf::parser::tests::test_genome_build_propagation`.
//!
//! Also pinned here, because they decide whether `--build` can be trusted:
//! - every genome-build flag rejects a spelling it does not recognise instead of
//!   running as GRCh38, and still accepts the known spellings in any case;
//! - `vcf-to-hgvs` reports a stdin line it cannot parse instead of dropping it;
//! - `annotate-vcf` warns about a stdin line it passes through unannotated.
//!
//! All tests run without a reference, so they need no external data.

use ferro_hgvs::sequence::reverse_complement;
use std::io::Write;
use std::process::{Command, Output, Stdio};
use tempfile::NamedTempFile;

/// A single chr1 SNV, as a VCF data line.
const CHR1_RECORD: &str = "chr1\t100\t.\tA\tG\t.\t.\t.";

/// A record inside an exon of `NR_027228.1` in the micro chr21 GFF.
const CHR21_RECORD: &str = "NC_000021.9\t5016910\tv1\tA\tG\t.\tPASS\t.";

const MICRO_GFF: &str = "tests/fixtures/annotation/refseq_chr21_micro.gff3";

/// The message every genome-build flag gives for a spelling it does not recognise.
const UNKNOWN_BUILD_MSG: &str =
    "unrecognised genome build; expected one of GRCh37, hg19, GRCh38, hg38 (case-insensitive)";

/// Write a minimal VCF holding `record` and return it (kept alive by the caller).
fn write_vcf(record: &str) -> NamedTempFile {
    let mut tf = tempfile::Builder::new().suffix(".vcf").tempfile().unwrap();
    writeln!(tf, "##fileformat=VCFv4.2").unwrap();
    writeln!(tf, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    writeln!(tf, "{record}").unwrap();
    tf.flush().unwrap();
    tf
}

/// Run `ferro <args>`, feeding `stdin` if given, and return the raw output.
fn run_ferro(args: &[&str], stdin: Option<&str>) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(args)
        .stdin(if stdin.is_some() {
            Stdio::piped()
        } else {
            Stdio::null()
        })
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn ferro");
    if let Some(input) = stdin {
        child
            .stdin
            .take()
            .unwrap()
            .write_all(input.as_bytes())
            .unwrap();
    }
    child.wait_with_output().expect("run ferro")
}

/// Run `ferro <args>` and return stdout. Panics with stderr if the command fails.
fn ferro(args: &[&str], stdin: Option<&str>) -> String {
    let out = run_ferro(args, stdin);
    assert!(
        out.status.success(),
        "ferro {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

/// `ferro vcf-to-hgvs -i <input> <flags>`, feeding `stdin` if given.
fn vcf_to_hgvs(input: &str, stdin: Option<&str>, flags: &[&str]) -> String {
    let mut args = vec!["vcf-to-hgvs", "-i", input];
    args.extend_from_slice(flags);
    ferro(&args, stdin)
}

#[test]
fn vcf_to_hgvs_stdin_honours_grch37() {
    assert_eq!(
        vcf_to_hgvs(
            "-",
            Some(&format!("{CHR1_RECORD}\n")),
            &["--build", "GRCh37"]
        ),
        "chr1:100 A/G -> NC_000001.10:g.100A>G\n"
    );
}

#[test]
fn vcf_to_hgvs_file_honours_grch37() {
    let vcf = write_vcf(CHR1_RECORD);
    assert_eq!(
        vcf_to_hgvs(vcf.path().to_str().unwrap(), None, &["--build", "GRCh37"]),
        "chr1:100 A/G -> NC_000001.10:g.100A>G\n"
    );
}

/// The `hg19` alias reaches the same build, and the JSON format carries it too.
#[test]
fn vcf_to_hgvs_file_honours_hg19_alias_in_json() {
    let vcf = write_vcf(CHR1_RECORD);
    assert_eq!(
        vcf_to_hgvs(
            vcf.path().to_str().unwrap(),
            None,
            &["--build", "hg19", "-f", "json"]
        ),
        "{\"chrom\": \"chr1\", \"pos\": 100, \"ref\": \"A\", \"alt\": \"G\", \
         \"hgvs\": \"NC_000001.10:g.100A>G\"}\n"
    );
}

/// Build names are case-insensitive: rejecting unknown spellings must not start
/// rejecting a known one written in lower case.
#[test]
fn vcf_to_hgvs_build_names_are_case_insensitive() {
    let stdin = format!("{CHR1_RECORD}\n");
    assert_eq!(
        vcf_to_hgvs("-", Some(&stdin), &["--build", "grch37"]),
        "chr1:100 A/G -> NC_000001.10:g.100A>G\n"
    );
    assert_eq!(
        vcf_to_hgvs("-", Some(&stdin), &["--build", "HG38"]),
        "chr1:100 A/G -> NC_000001.11:g.100A>G\n"
    );
}

/// Discriminating case: without `--build` (default GRCh38) both input paths
/// still emit the GRCh38 accession.
#[test]
fn vcf_to_hgvs_default_build_is_grch38_on_both_inputs() {
    let expected = "chr1:100 A/G -> NC_000001.11:g.100A>G\n";
    assert_eq!(
        vcf_to_hgvs("-", Some(&format!("{CHR1_RECORD}\n")), &[]),
        expected
    );
    let vcf = write_vcf(CHR1_RECORD);
    assert_eq!(
        vcf_to_hgvs(vcf.path().to_str().unwrap(), None, &[]),
        expected
    );
}

/// Assert that `ferro <args>` is rejected at argument parsing, naming `flag` and
/// `value`, and writes nothing to stdout.
fn assert_rejects_build(args: &[&str], flag: &str, value: &str) {
    let out = run_ferro(args, None);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(
        out.status.code(),
        Some(2),
        "ferro {args:?} did not exit with clap's usage-error status:\n{stderr}"
    );
    assert!(
        stderr.contains(&format!("invalid value '{value}' for '{flag} ")),
        "ferro {args:?} stderr does not name {flag} and {value}:\n{stderr}"
    );
    assert!(
        stderr.contains(UNKNOWN_BUILD_MSG),
        "ferro {args:?} stderr does not list the accepted builds:\n{stderr}"
    );
    assert!(out.stdout.is_empty(), "ferro {args:?} wrote to stdout");
}

/// An unrecognised `--build` used to run as GRCh38 and exit 0, which is the
/// #2294 symptom again for any spelling outside the four known ones.
#[test]
fn every_build_flag_rejects_an_unrecognised_build() {
    assert_rejects_build(
        &["vcf-to-hgvs", "-i", "-", "--build", "b37"],
        "--build",
        "b37",
    );
    assert_rejects_build(
        &["annotate-vcf", "-i", "-", "--build", "GRCh37.p13"],
        "--build",
        "GRCh37.p13",
    );
    assert_rejects_build(
        &["convert-gff", "--gff", MICRO_GFF, "--build", "37"],
        "--build",
        "37",
    );
    // `--chain` is required; a missing file is never opened because argument
    // parsing fails first.
    assert_rejects_build(
        &[
            "liftover",
            "chr1:100",
            "--chain",
            "absent.chain",
            "--from",
            "b37",
        ],
        "--from",
        "b37",
    );
    assert_rejects_build(
        &[
            "liftover",
            "chr1:100",
            "--chain",
            "absent.chain",
            "--to",
            "hg20",
        ],
        "--to",
        "hg20",
    );
}

/// A stdin line `vcf-to-hgvs` cannot parse used to be dropped with no diagnostic
/// and exit 0. It is now reported on stderr with its line number, the lines
/// around it are still converted, and the run fails, as `hgvs-to-vcf` does for a
/// record it declines (#1811).
#[test]
fn vcf_to_hgvs_stdin_reports_an_unparsable_line_and_keeps_going() {
    let stdin = "chr1\t100\t.\tA\tG\nchr1\tX\t.\tA\tG\nchr1\t200\t.\tC\tT\n";
    // `--build` is given so the defaulted-build warning (#2302) stays out of
    // the stderr this test pins.
    let out = run_ferro(
        &["vcf-to-hgvs", "-i", "-", "--build", "GRCh38"],
        Some(stdin),
    );
    assert!(!out.status.success(), "a skipped line must fail the run");
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        "chr1:100 A/G -> NC_000001.11:g.100A>G\nchr1:200 C/T -> NC_000001.11:g.200C>T\n"
    );
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert_eq!(
        stderr.lines().collect::<Vec<_>>(),
        [
            "ERROR (line 2): chr1\tX\t.\tA\tG - Parse error at position 0: \
             Invalid position 'X': not a valid integer",
            "Error: \"1 VCF line(s) failed to parse\"",
        ]
    );
}

/// Under `--format json` each per-line diagnostic is a JSON object. The run then
/// ends with the same plain-text failure summary that `hgvs-to-vcf`, `normalize`,
/// `parse` and `project` print under `--format json`, so every stderr line but
/// the last is JSON and the last is that summary.
#[test]
fn vcf_to_hgvs_stdin_reports_an_unparsable_line_as_json() {
    let out = run_ferro(
        &["vcf-to-hgvs", "-i", "-", "-f", "json"],
        Some("bad\nchr1\t100\t.\tA\tG\n"),
    );
    assert!(!out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        "{\"chrom\": \"chr1\", \"pos\": 100, \"ref\": \"A\", \"alt\": \"G\", \
         \"hgvs\": \"NC_000001.11:g.100A>G\"}\n"
    );
    let stderr = String::from_utf8(out.stderr).unwrap();
    let lines: Vec<_> = stderr.lines().collect();
    assert_eq!(lines.len(), 3, "{stderr}");
    let error: serde_json::Value = serde_json::from_str(lines[0]).unwrap();
    assert_eq!(
        error,
        serde_json::json!({
            "input": "bad", "error": "Parse error at position 0: Invalid VCF line: expected at least 5 fields, got 1",
            "line": 1, "status": "error"
        })
    );
    let warning: serde_json::Value = serde_json::from_str(lines[1]).unwrap();
    assert_eq!(
        warning,
        serde_json::json!({
            "input": "chr1", "status": "warning",
            "warning": "--build was not given, so contig 'chr1' was named by its GRCh38 accession NC_000001.11; pass --build GRCh37 for GRCh37 data, or --build GRCh38 to confirm (this warning is printed once)"
        })
    );
    assert_eq!(lines[2], "Error: \"1 VCF line(s) failed to parse\"");
}

fn annotate_vcf(input: &str, stdin: Option<&str>, build: &str) -> String {
    ferro(
        &[
            "annotate-vcf",
            "-i",
            input,
            "--gff",
            MICRO_GFF,
            "--build",
            build,
            "-o",
            "-",
        ],
        stdin,
    )
}

/// The annotated form of `CHR21_RECORD`: the record's INFO (`.`) replaced by the
/// transcript-level annotation.
///
/// `NR_027228.1` is on the minus strand, so the `n.` edit carries the reverse
/// complement of the record's plus-strand REF and ALT (#2290).
fn chr21_annotated() -> String {
    let fields: Vec<&str> = CHR21_RECORD.split('\t').collect();
    let (reference, alternate) = (reverse_complement(fields[3]), reverse_complement(fields[4]));
    let leading = fields[..7].join("\t");
    format!(
        "{leading}\tCONSEQUENCE=non_coding_transcript_variant;\
         HGVS_C=NR_027228.1:n.269{reference}>{alternate};TRANSCRIPT=NR_027228.1"
    )
}

/// `annotate-vcf --build GRCh37` does not disturb annotation, from stdin or from
/// a file.
///
/// The input is deliberately build-mismatched: `NC_000021.9` is the GRCh38 chr21
/// accession, and the micro GFF is GRCh38. It is used only because it is the
/// contig the GFF annotates (`chr21`/`21` do not resolve against it), so the test
/// can show that changing `--build` leaves a full annotation unchanged. It pins
/// nothing about whether a mismatched build should be accepted; a future
/// accession/build consistency check may rightly change it.
///
/// It is not a #2294 regression guard: it also passes on the pre-fix code,
/// because no output of `annotate-vcf` depends on the record's build. The
/// record is exonic; an intronic one would be written on the genomic reference
/// of the transcript's contig (#2302), which here is the `NC_000021.9` seqid
/// itself on either build. The `vcf_to_hgvs_*` tests above are the ones that
/// fail without the fix.
#[test]
fn annotate_vcf_build_flag_leaves_annotation_unchanged_on_mismatched_contig() {
    let stdin = format!("{CHR21_RECORD}\n");
    let grch37 = annotate_vcf("-", Some(&stdin), "GRCh37");
    assert_eq!(
        grch37.lines().last(),
        Some(chr21_annotated().as_str()),
        "stdin annotation:\n{grch37}"
    );
    assert_eq!(grch37, annotate_vcf("-", Some(&stdin), "GRCh38"));

    let vcf = write_vcf(CHR21_RECORD);
    let path = vcf.path().to_str().unwrap();
    let grch37 = annotate_vcf(path, None, "GRCh37");
    assert_eq!(
        grch37.lines().last(),
        Some(chr21_annotated().as_str()),
        "file annotation:\n{grch37}"
    );
    assert_eq!(grch37, annotate_vcf(path, None, "GRCh38"));
}

/// A stdin line `annotate-vcf` cannot parse is still passed through verbatim, so
/// the output keeps every input line and the run succeeds, but it is now named on
/// stderr instead of looking like a record with no overlapping transcript.
#[test]
fn annotate_vcf_stdin_warns_about_a_line_it_passes_through() {
    let out = run_ferro(
        &["annotate-vcf", "-i", "-", "--gff", MICRO_GFF, "-o", "-"],
        Some(&format!("{CHR21_RECORD}\nbad\tline\n")),
    );
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "annotate-vcf failed:\n{stderr}");
    let stdout = String::from_utf8(out.stdout).unwrap();
    let body: Vec<&str> = stdout.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(body, [chr21_annotated().as_str(), "bad\tline"]);
    assert_eq!(
        stderr.lines().collect::<Vec<_>>(),
        [
            "WARNING (line 2): passed through unannotated: bad\tline - Parse error at \
          position 0: Invalid VCF line: expected at least 5 fields, got 2"
        ]
    );
}
