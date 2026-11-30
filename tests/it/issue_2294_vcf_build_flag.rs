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
//! emits only transcript-level HGVS, and the record's build is read only when a
//! genomic accession is built, so there is no observable effect to pin there; its
//! tests pin that `--build GRCh37` annotates exactly as GRCh38 does on both input
//! paths. The record-level build tagging that both subcommands now rely on is
//! covered by the `parse_vcf_line_with_build` doctest and
//! `vcf::parser::tests::test_genome_build_propagation`.
//!
//! All tests run without a reference, so they need no external data.

use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use tempfile::NamedTempFile;

/// A single chr1 SNV, as a VCF data line.
const CHR1_RECORD: &str = "chr1\t100\t.\tA\tG\t.\t.\t.";

/// A record inside an exon of `NR_027228.1` in the micro chr21 GFF.
const CHR21_RECORD: &str = "NC_000021.9\t5016910\tv1\tA\tG\t.\tPASS\t.";

const MICRO_GFF: &str = "tests/fixtures/annotation/refseq_chr21_micro.gff3";

/// Write a minimal VCF holding `record` and return it (kept alive by the caller).
fn write_vcf(record: &str) -> NamedTempFile {
    let mut tf = tempfile::Builder::new().suffix(".vcf").tempfile().unwrap();
    writeln!(tf, "##fileformat=VCFv4.2").unwrap();
    writeln!(tf, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    writeln!(tf, "{record}").unwrap();
    tf.flush().unwrap();
    tf
}

/// Run `ferro <args>`, feeding `stdin` if given, and return stdout. Panics with
/// stderr if the command fails.
fn ferro(args: &[&str], stdin: Option<&str>) -> String {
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
    let out = child.wait_with_output().expect("run ferro");
    assert!(
        out.status.success(),
        "ferro {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn vcf_to_hgvs_stdin(build: Option<&str>) -> String {
    let mut args = vec!["vcf-to-hgvs", "-i", "-"];
    if let Some(b) = build {
        args.extend(["--build", b]);
    }
    ferro(&args, Some(&format!("{CHR1_RECORD}\n")))
}

fn vcf_to_hgvs_file(vcf: &Path, build: Option<&str>) -> String {
    let path = vcf.to_str().unwrap();
    let mut args = vec!["vcf-to-hgvs", "-i", path];
    if let Some(b) = build {
        args.extend(["--build", b]);
    }
    ferro(&args, None)
}

#[test]
fn vcf_to_hgvs_stdin_honours_grch37() {
    assert_eq!(
        vcf_to_hgvs_stdin(Some("GRCh37")),
        "chr1:100 A/G -> NC_000001.10:g.100A>G\n"
    );
}

#[test]
fn vcf_to_hgvs_file_honours_grch37() {
    let vcf = write_vcf(CHR1_RECORD);
    assert_eq!(
        vcf_to_hgvs_file(vcf.path(), Some("GRCh37")),
        "chr1:100 A/G -> NC_000001.10:g.100A>G\n"
    );
}

/// The `hg19` alias reaches the same build, and the JSON format carries it too.
#[test]
fn vcf_to_hgvs_file_honours_hg19_alias_in_json() {
    let vcf = write_vcf(CHR1_RECORD);
    let path = vcf.path().to_str().unwrap();
    assert_eq!(
        ferro(
            &["vcf-to-hgvs", "-i", path, "--build", "hg19", "-f", "json"],
            None
        ),
        "{\"chrom\": \"chr1\", \"pos\": 100, \"ref\": \"A\", \"alt\": \"G\", \
         \"hgvs\": \"NC_000001.10:g.100A>G\"}\n"
    );
}

/// Discriminating case: without `--build` (default GRCh38) both input paths
/// still emit the GRCh38 accession.
#[test]
fn vcf_to_hgvs_default_build_is_grch38_on_both_inputs() {
    let expected = "chr1:100 A/G -> NC_000001.11:g.100A>G\n";
    assert_eq!(vcf_to_hgvs_stdin(None), expected);
    let vcf = write_vcf(CHR1_RECORD);
    assert_eq!(vcf_to_hgvs_file(vcf.path(), None), expected);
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
const CHR21_ANNOTATED: &str = "NC_000021.9\t5016910\tv1\tA\tG\t.\tPASS\t\
     CONSEQUENCE=non_coding_transcript_variant;HGVS_C=NR_027228.1:n.269A>G;\
     TRANSCRIPT=NR_027228.1";

/// `annotate-vcf --build GRCh37` annotates exactly as GRCh38 does, from stdin
/// and from a file: the build reaches the records without disturbing the
/// transcript-level annotation, which is all this subcommand emits.
///
/// This is a non-regression guard, not the #2294 guard: it also passes on the
/// pre-fix code, because no output of `annotate-vcf` depends on the record's
/// build. The `vcf_to_hgvs_*` tests above are the ones that fail without the fix.
#[test]
fn annotate_vcf_grch37_annotates_like_grch38_on_both_inputs() {
    let stdin = format!("{CHR21_RECORD}\n");
    let grch37 = annotate_vcf("-", Some(&stdin), "GRCh37");
    assert_eq!(
        grch37.lines().last(),
        Some(CHR21_ANNOTATED),
        "stdin annotation:\n{grch37}"
    );
    assert_eq!(grch37, annotate_vcf("-", Some(&stdin), "GRCh38"));

    let vcf = write_vcf(CHR21_RECORD);
    let path = vcf.path().to_str().unwrap();
    let grch37 = annotate_vcf(path, None, "GRCh37");
    assert_eq!(
        grch37.lines().last(),
        Some(CHR21_ANNOTATED),
        "file annotation:\n{grch37}"
    );
    assert_eq!(grch37, annotate_vcf(path, None, "GRCh38"));
}
