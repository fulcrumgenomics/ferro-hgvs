//! `ferro annotate-vcf` and `ferro vcf-to-hgvs --gff` annotate each ALT
//! independently (#2292).
//!
//! One unconvertible ALT — a spanning-deletion `*`, `<NON_REF>`, a symbolic
//! `<DEL>` — used to fail the whole record for every transcript, so the valid
//! ALT beside it lost its annotation and nothing said why: `annotate-vcf` wrote
//! INFO `.` and `vcf-to-hgvs` printed no transcript line for either ALT. Now the
//! valid ALT is annotated exactly as it is alone, and the declined ALT is named
//! on stderr.
//!
//! Spawned-binary tests because the contract is the command's: what reaches
//! stdout, what reaches stderr, and the exit status. Uses the committed micro
//! chr21 GFF (one transcript, `NR_027228.1`) so no external data is needed.
//! Every pinned string was measured from a run of the fixed binary.

use std::io::Write;
use std::process::{Command, Stdio};

use tempfile::NamedTempFile;

const GFF: &str = "tests/fixtures/annotation/refseq_chr21_micro.gff3";

const HEADER: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

/// The same position, first with the valid ALT alone, then beside each of the
/// three unconvertible ALTs the issue names (`<DEL>` placed first, so the
/// failure is not always the last ALT), then an all-convertible pair.
const RECORDS: &str = "NC_000021.9\t5016910\ta\tA\tG\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\tb\tA\tG,*\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\tc\tA\tG,<NON_REF>\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\td\tA\t<DEL>,G\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\te\tA\tG,C\t.\tPASS\t.\n";

/// INFO written for `G` alone — and, after the fix, for every record above
/// that carries `G` beside an unconvertible ALT.
const G_INFO: &str =
    "CONSEQUENCE=non_coding_transcript_variant;HGVS_C=NR_027228.1:n.269A>G;TRANSCRIPT=NR_027228.1";

/// INFO for the all-convertible `G,C` record.
const GC_INFO: &str = "CONSEQUENCE=non_coding_transcript_variant;\
                       HGVS_C=NR_027228.1:n.269A>G,NR_027228.1:n.269A>C;TRANSCRIPT=NR_027228.1";

/// One stderr warning per declined ALT, in input order.
const WARNINGS: [&str; 3] = [
    "WARNING: NC_000021.9:5016910 ALT 2 (*) not annotated on NR_027228.1: \
     Coordinate conversion error: Invalid alternate base: *",
    "WARNING: NC_000021.9:5016910 ALT 2 (<NON_REF>) not annotated on NR_027228.1: \
     Coordinate conversion error: Invalid sequence: <NON_REF>",
    "WARNING: NC_000021.9:5016910 ALT 1 (<DEL>) not annotated on NR_027228.1: \
     Coordinate conversion error: Invalid sequence: <DEL>",
];

fn ferro() -> Command {
    Command::new(env!("CARGO_BIN_EXE_ferro"))
}

fn vcf_file(records: &str) -> NamedTempFile {
    let mut f = tempfile::Builder::new()
        .suffix(".vcf")
        .tempfile()
        .expect("create temp vcf");
    f.write_all(HEADER.as_bytes()).expect("write header");
    f.write_all(records.as_bytes()).expect("write records");
    f.flush().expect("flush temp vcf");
    f
}

/// `(stdout, stderr, success)` of a finished child.
fn outcome(out: std::process::Output) -> (String, String, bool) {
    (
        String::from_utf8_lossy(&out.stdout).into_owned(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
        out.status.success(),
    )
}

fn annotate_file(records: &str, workers: usize) -> (String, String, bool) {
    let vcf = vcf_file(records);
    let out = ferro()
        .args(["annotate-vcf", "-i"])
        .arg(vcf.path())
        .args(["--gff", GFF, "--build", "GRCh38", "-o", "-"])
        .args(["-j", &workers.to_string()])
        .output()
        .expect("spawn ferro annotate-vcf");
    outcome(out)
}

/// `(ID, INFO)` of every data row, so a dropped, duplicated or reordered row
/// fails as surely as a wrong INFO value.
fn id_and_info(stdout: &str) -> Vec<(String, String)> {
    stdout
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            (cols[2].to_string(), cols[7].to_string())
        })
        .collect()
}

fn expected_rows() -> Vec<(String, String)> {
    [
        ("a", G_INFO),
        ("b", G_INFO),
        ("c", G_INFO),
        ("d", G_INFO),
        ("e", GC_INFO),
    ]
    .iter()
    .map(|(id, info)| (id.to_string(), info.to_string()))
    .collect()
}

/// The issue's reproducer: `G,*` (and `G,<NON_REF>`, `<DEL>,G`) used to write
/// INFO `.`. Each now carries exactly the INFO of `G` alone, the declined ALT
/// is named on stderr, and the run still succeeds.
#[test]
fn annotate_vcf_keeps_the_valid_alt_and_warns_about_the_declined_one() {
    let (stdout, stderr, ok) = annotate_file(RECORDS, 1);
    assert!(ok, "annotate-vcf failed: {stderr}");
    assert_eq!(id_and_info(&stdout), expected_rows());
    assert_eq!(stderr.lines().collect::<Vec<_>>(), WARNINGS);
}

/// The parallel driver carries each record's failures with its output line, so
/// both stdout and the stderr warnings stay in input order and match `-j1`.
#[test]
fn annotate_vcf_parallel_matches_serial_including_warnings() {
    let serial = annotate_file(RECORDS, 1);
    let parallel = annotate_file(RECORDS, 4);
    assert_eq!(parallel, serial);
}

/// The stdin path is a separate copy of the loop.
#[test]
fn annotate_vcf_stdin_path_annotates_per_alt_too() {
    let mut child = ferro()
        .args(["annotate-vcf", "-i", "-", "--gff", GFF, "--build", "GRCh38"])
        .args(["-o", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn ferro annotate-vcf");
    {
        let mut stdin = child.stdin.take().expect("child stdin");
        stdin.write_all(HEADER.as_bytes()).unwrap();
        stdin.write_all(RECORDS.as_bytes()).unwrap();
    }
    let (stdout, stderr, ok) = outcome(child.wait_with_output().expect("wait"));
    assert!(ok, "annotate-vcf failed: {stderr}");
    assert_eq!(id_and_info(&stdout), expected_rows());
    assert_eq!(stderr.lines().collect::<Vec<_>>(), WARNINGS);
}

/// The discriminating case: a run in which every ALT converts writes nothing
/// to stderr, so the warning is not noise emitted for every record.
#[test]
fn annotate_vcf_all_convertible_run_has_a_quiet_stderr() {
    let records = "NC_000021.9\t5016910\ta\tA\tG\t.\tPASS\t.\n\
                   NC_000021.9\t5016910\te\tA\tG,C\t.\tPASS\t.\n";
    let (stdout, stderr, ok) = annotate_file(records, 1);
    assert!(ok, "annotate-vcf failed: {stderr}");
    assert_eq!(
        id_and_info(&stdout),
        vec![
            ("a".to_string(), G_INFO.to_string()),
            ("e".to_string(), GC_INFO.to_string()),
        ]
    );
    assert_eq!(stderr, "");
}

/// `vcf-to-hgvs --gff` printed the g. line for `G` but no transcript line for
/// either ALT of `G,*`. The transcript line for `G` is back, and the declined
/// ALT's transcript failure goes to stderr (the existing per-ALT g. `ERROR:`
/// line on stdout is unchanged).
#[test]
fn vcf_to_hgvs_prints_the_transcript_line_for_the_valid_alt() {
    let vcf = vcf_file("NC_000021.9\t5016910\tb\tA\tG,*\t.\tPASS\t.\n");
    let out = ferro()
        .args(["vcf-to-hgvs", "-i"])
        .arg(vcf.path())
        .args(["--gff", GFF, "--build", "GRCh38"])
        .output()
        .expect("spawn ferro vcf-to-hgvs");
    let (stdout, stderr, ok) = outcome(out);
    assert!(ok, "vcf-to-hgvs failed: {stderr}");
    assert_eq!(
        stdout.lines().collect::<Vec<_>>(),
        vec![
            "NC_000021.9:5016910 A/G -> NC_000021.9:g.5016910A>G",
            "ERROR: NC_000021.9:5016910 - Coordinate conversion error: Invalid alternate base: *",
            "  NR_027228.1 () -> NR_027228.1:n.269A>G",
        ]
    );
    assert_eq!(stderr.lines().collect::<Vec<_>>(), vec![WARNINGS[0]]);
}
