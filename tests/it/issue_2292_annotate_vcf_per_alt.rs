//! `ferro annotate-vcf` and `ferro vcf-to-hgvs --gff` annotate each ALT
//! independently (#2292).
//!
//! One unconvertible ALT — a spanning-deletion `*`, `<NON_REF>`, a symbolic
//! `<DEL>` — used to fail the whole record for every transcript, so the valid
//! ALT beside it lost its annotation and nothing said why: `annotate-vcf` wrote
//! INFO `.` and `vcf-to-hgvs` printed no transcript line for either ALT. Now the
//! valid ALT is annotated exactly as it is alone. Reserved ALTs (`*`, symbolic
//! `<...>`, breakends) are skipped and only counted in an end-of-run summary;
//! a literal ALT that really fails to convert is also named on stderr.
//!
//! Spawned-binary tests because the contract is the command's: what reaches
//! stdout, what reaches stderr, and the exit status. Uses the committed micro
//! chr21 GFF (one transcript, `NR_027228.1`) so no external data is needed.
//!
//! The INFO assertions compare records with each other instead of pinning HGVS
//! strings: the fixture transcript is on the minus strand, and its `n.` strings
//! are affected by the open strand bug #2290, so pinning them would bless a
//! known-wrong value.

use std::io::Write;
use std::process::{Command, Stdio};

use tempfile::NamedTempFile;

const GFF: &str = "tests/fixtures/annotation/refseq_chr21_micro.gff3";

const HEADER: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

/// The same position: the valid ALT alone (`a`); beside each reserved ALT the
/// issue names, `<DEL>` placed first so the skipped ALT is not always last
/// (`b`-`d`); an all-convertible pair (`e`); beside a literal ALT that really
/// fails to convert (`f`); reserved ALTs alone (`g`, `h`); and a monomorphic
/// site with a missing ALT (`m`).
const RECORDS: &str = "NC_000021.9\t5016910\ta\tA\tG\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\tb\tA\tG,*\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\tc\tA\tG,<NON_REF>\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\td\tA\t<DEL>,G\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\te\tA\tG,C\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\tf\tA\tG,X\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\tg\tA\t*\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\th\tA\t<NON_REF>\t.\tPASS\t.\n\
                       NC_000021.9\t5016910\tm\tA\t.\t.\tPASS\t.\n";

/// The only warning: the literal `X` of record `f`. Reserved ALTs are skipped
/// without one.
const X_WARNING: &str = "WARNING: NC_000021.9:5016910 ALT 2 ('X') not annotated on NR_027228.1: \
                         Coordinate conversion error: Invalid alternate base: X; \
                         the record's other ALTs are annotated independently";

/// `vcf-to-hgvs`'s line for the literal `X`, which its genomic conversion
/// rejects too.
const X_GENOMIC_ERROR: &str =
    "ERROR: NC_000021.9:5016910 - Coordinate conversion error: Invalid alternate base: X";

/// Five reserved ALTs (`b`, `c`, `d`, `g`, `h`; the missing `.` of `m` is not
/// an allele) and one failed literal (`f`).
const SUMMARY: &str = "Alleles not annotated: 6 (5 reserved ALTs skipped, 1 failed to convert)";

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

/// The `HGVS_C` values of an INFO column.
fn hgvs_c(info: &str) -> Vec<&str> {
    info.split(';')
        .find_map(|kv| kv.strip_prefix("HGVS_C="))
        .map(|v| v.split(',').collect())
        .unwrap_or_default()
}

/// The per-ALT property, checked by comparison rather than against pinned
/// HGVS strings: every record carrying `G` beside a skipped or failed ALT has
/// exactly the INFO of `G` alone, which is a real annotation; the
/// all-convertible `G,C` annotates both ALTs; and reserved-only and
/// monomorphic records stay unannotated.
fn assert_per_alt_rows(stdout: &str) {
    let rows = id_and_info(stdout);
    let ids: Vec<&str> = rows.iter().map(|(id, _)| id.as_str()).collect();
    assert_eq!(ids, ["a", "b", "c", "d", "e", "f", "g", "h", "m"]);
    let info = |id: &str| rows.iter().find(|(i, _)| i == id).unwrap().1.as_str();

    let g_alone = info("a");
    assert_eq!(hgvs_c(g_alone).len(), 1, "G alone: {g_alone}");
    for id in ["b", "c", "d", "f"] {
        assert_eq!(info(id), g_alone, "record {id}");
    }

    let gc = hgvs_c(info("e"));
    assert_eq!(gc.len(), 2, "G,C: {}", info("e"));
    assert_ne!(gc[0], gc[1]);
    assert!(gc.contains(&hgvs_c(g_alone)[0]));

    for id in ["g", "h", "m"] {
        assert_eq!(info(id), ".", "record {id}");
    }
}

/// The issue's reproducer: `G,*` (and `G,<NON_REF>`, `<DEL>,G`) used to write
/// INFO `.`. Each now carries exactly the INFO of `G` alone. Reserved ALTs are
/// skipped without a per-record warning; the literal `X` that really fails is
/// named on stderr; one summary line counts both; the run still succeeds.
#[test]
fn annotate_vcf_keeps_the_valid_alt_and_warns_only_about_real_failures() {
    let (stdout, stderr, ok) = annotate_file(RECORDS, 1);
    assert!(ok, "annotate-vcf failed: {stderr}");
    assert_per_alt_rows(&stdout);
    assert_eq!(stderr.lines().collect::<Vec<_>>(), [X_WARNING, SUMMARY]);
}

/// A monomorphic record round-trips with ALT `.`, not an empty column.
#[test]
fn annotate_vcf_writes_a_missing_alt_as_dot() {
    let (stdout, stderr, ok) = annotate_file(RECORDS, 1);
    assert!(ok, "annotate-vcf failed: {stderr}");
    let m = stdout
        .lines()
        .find(|l| l.split('\t').nth(2) == Some("m"))
        .expect("record m");
    assert_eq!(m.split('\t').nth(4), Some("."), "{m}");
}

/// The parallel driver carries each record's failures with its output line, so
/// both stdout and the stderr warnings stay in input order and match `-j1`.
#[test]
fn annotate_vcf_parallel_matches_serial_including_warnings() {
    let serial = annotate_file(RECORDS, 1);
    let parallel = annotate_file(RECORDS, 4);
    assert_eq!(parallel, serial);
}

/// The stdin path is a separate copy of the loop, and parses a missing ALT `.`
/// as a literal `.` where the file path parses it as no ALT. Both must give the
/// same rows and the same stderr: `.` is skipped, not warned about or counted.
#[test]
fn annotate_vcf_stdin_path_matches_the_file_path() {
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
    assert_per_alt_rows(&stdout);

    let (file_stdout, file_stderr, _) = annotate_file(RECORDS, 1);
    assert_eq!(id_and_info(&stdout), id_and_info(&file_stdout));
    assert_eq!(stderr, file_stderr);
}

/// The discriminating case: a run in which every ALT converts writes nothing
/// to stderr — no warning and no summary line.
#[test]
fn annotate_vcf_all_convertible_run_has_a_quiet_stderr() {
    let records = "NC_000021.9\t5016910\ta\tA\tG\t.\tPASS\t.\n\
                   NC_000021.9\t5016910\te\tA\tG,C\t.\tPASS\t.\n";
    let (stdout, stderr, ok) = annotate_file(records, 1);
    assert!(ok, "annotate-vcf failed: {stderr}");
    assert_eq!(id_and_info(&stdout).len(), 2);
    assert_eq!(stderr, "");
}

/// Without `--gff` nothing is annotated, so there is no per-allele report:
/// no warning and no summary line.
#[test]
fn annotate_vcf_without_a_gff_reports_nothing_per_allele() {
    let vcf = vcf_file(RECORDS);
    let out = ferro()
        .args(["annotate-vcf", "-i"])
        .arg(vcf.path())
        .args(["--build", "GRCh38", "-o", "-"])
        .output()
        .expect("spawn ferro annotate-vcf");
    let (stdout, stderr, ok) = outcome(out);
    assert!(ok, "annotate-vcf failed: {stderr}");
    assert_eq!(id_and_info(&stdout).len(), 9);
    assert_eq!(stderr, "");
}

/// Reserved ALTs alone: INFO stays `.`, no `WARNING:` line, and the summary
/// counts them.
#[test]
fn annotate_vcf_reserved_only_records_are_counted_not_warned() {
    let records = "NC_000021.9\t5016910\tg\tA\t*\t.\tPASS\t.\n\
                   NC_000021.9\t5016910\th\tA\t<NON_REF>\t.\tPASS\t.\n";
    let (stdout, stderr, ok) = annotate_file(records, 1);
    assert!(ok, "annotate-vcf failed: {stderr}");
    assert_eq!(
        id_and_info(&stdout),
        [("g", "."), ("h", ".")]
            .iter()
            .map(|(i, v)| (i.to_string(), v.to_string()))
            .collect::<Vec<_>>()
    );
    assert_eq!(
        stderr.lines().collect::<Vec<_>>(),
        ["Alleles not annotated: 2 (2 reserved ALTs skipped, 0 failed to convert)"]
    );
}

/// A failing allele is reported once per (ALT, error), naming every
/// transcript it failed on. Uses a two-transcript GFF generated from the micro
/// fixture: its mRNA and exon lines copied under a second transcript ID.
#[test]
fn annotate_vcf_groups_a_failure_across_transcripts() {
    let micro = std::fs::read_to_string(GFF).expect("read micro GFF");
    let copies: String = micro
        .lines()
        .filter(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            cols.len() > 2 && (cols[2] == "mRNA" || cols[2] == "exon")
        })
        .map(|l| l.replace("NR_027228.1", "NR_999999.1") + "\n")
        .collect();
    assert_eq!(copies.lines().count(), 3, "expected one mRNA and two exons");
    let mut gff = tempfile::Builder::new()
        .suffix(".gff3")
        .tempfile()
        .expect("create temp gff");
    gff.write_all(micro.as_bytes()).unwrap();
    gff.write_all(copies.as_bytes()).unwrap();
    gff.flush().unwrap();

    // Two literal ALTs that fail for different reasons beside a valid `G`.
    let vcf = vcf_file("NC_000021.9\t5016910\tf\tA\tG,X,GZ\t.\tPASS\t.\n");
    let out = ferro()
        .args(["annotate-vcf", "-i"])
        .arg(vcf.path())
        .arg("--gff")
        .arg(gff.path())
        .args(["--build", "GRCh38", "-o", "-"])
        .output()
        .expect("spawn ferro annotate-vcf");
    let (stdout, stderr, ok) = outcome(out);
    assert!(ok, "annotate-vcf failed: {stderr}");

    let info = &id_and_info(&stdout)[0].1;
    assert_eq!(hgvs_c(info).len(), 2, "G on both transcripts: {info}");

    assert_eq!(
        stderr.lines().collect::<Vec<_>>(),
        [
            "WARNING: NC_000021.9:5016910 ALT 2 ('X') not annotated on NR_027228.1,NR_999999.1: \
             Coordinate conversion error: Invalid alternate base: X; \
             the record's other ALTs are annotated independently",
            "WARNING: NC_000021.9:5016910 ALT 3 ('GZ') not annotated on NR_027228.1,NR_999999.1: \
             Coordinate conversion error: Invalid sequence: GZ; \
             the record's other ALTs are annotated independently",
            "Alleles not annotated: 2 (0 reserved ALTs skipped, 2 failed to convert)",
        ]
    );
}

/// `vcf-to-hgvs`'s transcript lines for the record's ALTs. Lines that are
/// not transcript lines (the g. lines) start in column 0.
fn vcf_to_hgvs(records: &str) -> (Vec<String>, String) {
    let vcf = vcf_file(records);
    let out = ferro()
        .args(["vcf-to-hgvs", "-i"])
        .arg(vcf.path())
        .args(["--gff", GFF, "--build", "GRCh38"])
        .output()
        .expect("spawn ferro vcf-to-hgvs");
    let (stdout, stderr, ok) = outcome(out);
    assert!(ok, "vcf-to-hgvs failed: {stderr}");
    let transcript_lines = stdout
        .lines()
        .filter(|l| l.starts_with("  "))
        .map(str::to_string)
        .collect();
    (transcript_lines, stderr)
}

/// `vcf-to-hgvs --gff` printed the g. line for `G` but no transcript line for
/// either ALT of `G,*`. The transcript line for `G` is back, identical to the
/// `G`-only run's; the reserved `*` is counted in the summary, and a failing
/// literal is warned about.
#[test]
fn vcf_to_hgvs_prints_the_transcript_line_for_the_valid_alt() {
    let (alone, alone_err) = vcf_to_hgvs("NC_000021.9\t5016910\ta\tA\tG\t.\tPASS\t.\n");
    assert_eq!(alone.len(), 1, "{alone:?}");
    assert_eq!(alone_err, "");

    let (star, star_err) = vcf_to_hgvs("NC_000021.9\t5016910\tb\tA\tG,*\t.\tPASS\t.\n");
    assert_eq!(star, alone);
    assert_eq!(
        star_err.lines().collect::<Vec<_>>(),
        ["Alleles not annotated: 1 (1 reserved ALTs skipped, 0 failed to convert)"]
    );

    let (x, x_err) = vcf_to_hgvs("NC_000021.9\t5016910\tf\tA\tG,X\t.\tPASS\t.\n");
    assert_eq!(x, alone);
    assert_eq!(
        x_err.lines().collect::<Vec<_>>(),
        [
            X_GENOMIC_ERROR,
            X_WARNING,
            "Alleles not annotated: 1 (0 reserved ALTs skipped, 1 failed to convert)"
        ]
    );
}

/// The genomic conversion skips a reserved ALT too, with or without a GFF:
/// `G,*` prints exactly what `G` alone prints (no `ERROR:` line for `*`, which
/// would also break `--format json`), and the `*` is counted in the summary.
#[test]
fn vcf_to_hgvs_skips_reserved_alts_in_the_genomic_conversion() {
    let run = |records: &str, extra: &[&str]| -> (String, String) {
        let vcf = vcf_file(records);
        let out = ferro()
            .args(["vcf-to-hgvs", "-i"])
            .arg(vcf.path())
            .args(["--build", "GRCh38"])
            .args(extra)
            .output()
            .expect("spawn ferro vcf-to-hgvs");
        let (stdout, stderr, ok) = outcome(out);
        assert!(ok, "vcf-to-hgvs failed: {stderr}");
        (stdout, stderr)
    };
    for extra in [&[][..], &["--gff", GFF], &["--format", "json"]] {
        let (alone, alone_err) = run("NC_000021.9\t5016910\ta\tA\tG\t.\tPASS\t.\n", extra);
        assert!(!alone.is_empty(), "{extra:?}");
        assert_eq!(alone_err, "", "{extra:?}");

        let (star, star_err) = run("NC_000021.9\t5016910\tb\tA\tG,*\t.\tPASS\t.\n", extra);
        assert_eq!(star, alone, "{extra:?}");
        assert_eq!(
            star_err.lines().collect::<Vec<_>>(),
            ["Alleles not annotated: 1 (1 reserved ALTs skipped, 0 failed to convert)"],
            "{extra:?}"
        );
    }
}

/// A literal ALT the genomic conversion rejects goes to stderr, not stdout,
/// and is counted in the summary with or without a GFF: `G,X` prints on stdout
/// exactly what `G` alone prints, so `--format json` stays parseable.
#[test]
fn vcf_to_hgvs_reports_genomic_failures_on_stderr() {
    let run = |records: &str, extra: &[&str]| -> (String, String) {
        let vcf = vcf_file(records);
        let out = ferro()
            .args(["vcf-to-hgvs", "-i"])
            .arg(vcf.path())
            .args(["--build", "GRCh38"])
            .args(extra)
            .output()
            .expect("spawn ferro vcf-to-hgvs");
        let (stdout, stderr, ok) = outcome(out);
        assert!(ok, "vcf-to-hgvs failed: {stderr}");
        (stdout, stderr)
    };
    for extra in [&[][..], &["--format", "json"]] {
        let (alone, alone_err) = run("NC_000021.9\t5016910\ta\tA\tG\t.\tPASS\t.\n", extra);
        assert!(!alone.is_empty(), "{extra:?}");
        assert_eq!(alone_err, "", "{extra:?}");

        let (x, x_err) = run("NC_000021.9\t5016910\tf\tA\tG,X\t.\tPASS\t.\n", extra);
        assert_eq!(x, alone, "{extra:?}");
        assert_eq!(
            x_err.lines().collect::<Vec<_>>(),
            [
                X_GENOMIC_ERROR,
                "Alleles not annotated: 1 (0 reserved ALTs skipped, 1 failed to convert)",
            ],
            "{extra:?}"
        );
    }
}

/// An allele that fails on one transcript but is annotated on another is still
/// in the output: it is warned about for the transcript it failed on, but not
/// counted as not annotated. The second transcript is a short one-exon copy
/// inside the fixture's first exon, so a deletion with both ends outside it
/// cannot be placed on it in `n.` coordinates, while `NR_027228.1` holds both.
#[test]
fn annotate_vcf_does_not_count_an_allele_annotated_on_another_transcript() {
    let mut gff = tempfile::Builder::new()
        .suffix(".gff3")
        .tempfile()
        .expect("create temp gff");
    gff.write_all(std::fs::read(GFF).expect("read micro GFF").as_slice())
        .unwrap();
    gff.write_all(
        b"NC_000021.9\tRefSeq\tmRNA\t5016950\t5017000\t.\t-\t.\t\
          ID=NR_999998.1;Parent=gene-MIR99AHG;transcript_id=NR_999998.1\n\
          NC_000021.9\tRefSeq\texon\t5016950\t5017000\t.\t-\t.\t\
          ID=exon-NR_999998.1-1;Parent=NR_999998.1\n",
    )
    .unwrap();
    gff.flush().unwrap();

    let deletion = format!(
        "NC_000021.9\t5016940\tp\t{}\tA\t.\tPASS\t.\n",
        "A".repeat(80)
    );
    let vcf = vcf_file(&deletion);
    let out = ferro()
        .args(["annotate-vcf", "-i"])
        .arg(vcf.path())
        .arg("--gff")
        .arg(gff.path())
        .args(["--build", "GRCh38", "-o", "-"])
        .output()
        .expect("spawn ferro annotate-vcf");
    let (stdout, stderr, ok) = outcome(out);
    assert!(ok, "annotate-vcf failed: {stderr}");

    let info = &id_and_info(&stdout)[0].1;
    let annotated = hgvs_c(info);
    assert_eq!(annotated.len(), 1, "{info}");
    assert!(annotated[0].starts_with("NR_027228.1:"), "{info}");

    assert_eq!(
        stderr.lines().collect::<Vec<_>>(),
        [
            "WARNING: NC_000021.9:5016940 ALT 1 ('A') not annotated on NR_999998.1: \
          Coordinate conversion error: Cannot map position g.5016941_5017019 to transcript \
          coordinates of transcript NR_999998.1: the range spans the whole transcript"
        ]
    );
}

/// Per-ALT conversion composes with `--build` (#2294): every converted ALT of
/// a multi-ALT record carries the requested build's accession on both input
/// paths, and on stdin an unparsable line is reported in input order among the
/// per-allele `ERROR:` lines, ahead of the summary, and fails the run.
#[test]
fn vcf_to_hgvs_multi_alt_honours_build_on_both_input_paths() {
    const RECORD: &str = "chr1\t100\t.\tA\tG,*,C,X\t.\t.\t.\n";
    const EXPECTED: &str = "chr1:100 A/G -> NC_000001.10:g.100A>G\n\
                            chr1:100 A/C -> NC_000001.10:g.100A>C\n";
    const X_ERROR: &str =
        "ERROR: chr1:100 - Coordinate conversion error: Invalid alternate base: X";

    let vcf = vcf_file(RECORD);
    let out = ferro()
        .args(["vcf-to-hgvs", "-i"])
        .arg(vcf.path())
        .args(["--build", "GRCh37"])
        .output()
        .expect("spawn ferro vcf-to-hgvs");
    let (stdout, stderr, ok) = outcome(out);
    assert!(ok, "vcf-to-hgvs failed: {stderr}");
    assert_eq!(stdout, EXPECTED);
    assert_eq!(
        stderr.lines().collect::<Vec<_>>(),
        [
            X_ERROR,
            "Alleles not annotated: 2 (1 reserved ALTs skipped, 1 failed to convert)"
        ]
    );

    let mut child = ferro()
        .args(["vcf-to-hgvs", "-i", "-", "--build", "GRCh37"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn ferro vcf-to-hgvs");
    child
        .stdin
        .take()
        .unwrap()
        .write_all(format!("{RECORD}not a vcf line\n").as_bytes())
        .unwrap();
    let (stdout, stderr, ok) = outcome(child.wait_with_output().expect("run ferro"));
    assert!(!ok, "an unparsable stdin line must fail the run");
    assert_eq!(stdout, EXPECTED);
    let lines: Vec<&str> = stderr.lines().collect();
    assert_eq!(lines[0], X_ERROR, "{stderr}");
    assert!(
        lines[1].starts_with("ERROR (line 2): not a vcf line"),
        "{stderr}"
    );
    assert_eq!(
        lines[2],
        "Alleles not annotated: 2 (1 reserved ALTs skipped, 1 failed to convert)"
    );
}
