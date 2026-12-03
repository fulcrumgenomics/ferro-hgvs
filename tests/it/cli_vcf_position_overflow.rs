//! #2296: `ferro annotate-vcf` and `ferro vcf-to-hgvs` must not panic on a VCF
//! POS whose reference allele has no representable end — a multi-base REF at
//! `u64::MAX`, or an empty REF at POS 0.
//!
//! `annotate-vcf` reached `VcfRecord::end_pos`, whose unchecked `pos + len - 1`
//! panicked on arithmetic overflow. `vcf-to-hgvs` never calls `end_pos`; it
//! converts through `vcf_to_genomic_hgvs` (`src/vcf/to_hgvs.rs`), whose
//! overflow #2288 fixed. The library's `VcfToHgvsConverter` overflowed in its
//! own unchecked `convert_single_allele` until #2305 routed it through the
//! shared checked edit builder; the test at the bottom of this file pins that
//! it now refuses the record with an error instead of panicking.
//!
//! The test binaries are built with overflow checks on, so a regression shows
//! up here as exit status 101 (the Rust panic status). Each case is run on both
//! input paths, because they parse POS differently: stdin through
//! `parse_vcf_line`, a file through noodles. They also differ in what they
//! accept: the file reader rejects a POS-0 record ("Missing position in VCF
//! record", since noodles reads POS 0 as no start), while stdin passes the
//! record on.

use std::io::Write;
use std::process::{Command, Output, Stdio};

use ferro_hgvs::reference::transcript::{Exon, ManeStatus, Strand, Transcript};
use ferro_hgvs::vcf::{vcf_to_genomic_hgvs, VcfRecord, VcfToHgvsConverter};

const GFF: &str = "tests/fixtures/annotation/refseq_chr21_micro.gff3";
const HEADER: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
const PANIC_STATUS: i32 = 101;

/// A multi-base REF at `u64::MAX`: its end is past the largest position.
const AT_U64_MAX: &str = "NC_000021.9\t18446744073709551615\t.\tAT\tA\t.\t.\t.\n";
/// A 2-base REF at `u64::MAX - 1`: its end is exactly `u64::MAX`, so it is
/// representable, but `vcf_to_genomic_hgvs` still computes it as
/// `start + len - 1` and overflows on the `+ len`.
const AT_U64_MAX_MINUS_1: &str = "NC_000021.9\t18446744073709551614\t.\tAT\tA\t.\t.\t.\n";
/// An empty REF at POS 0: its end is one before 0.
const EMPTY_REF_AT_ZERO: &str = "NC_000021.9\t0\t.\t\tA\t.\t.\t.\n";

fn run_stdin(command: &str, record: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args([command, "-i", "-", "--gff", GFF])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap_or_else(|e| panic!("spawn ferro {command}: {e}"));
    child
        .stdin
        .take()
        .unwrap()
        .write_all(format!("{HEADER}{record}").as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

fn run_file(command: &str, record: &str) -> Output {
    let mut vcf = tempfile::Builder::new().suffix(".vcf").tempfile().unwrap();
    write!(vcf, "{HEADER}{record}").unwrap();
    vcf.flush().unwrap();
    Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args([command, "-i", vcf.path().to_str().unwrap(), "--gff", GFF])
        .output()
        .unwrap_or_else(|e| panic!("run ferro {command}: {e}"))
}

fn assert_no_panic(out: &Output, what: &str) {
    assert_ne!(
        out.status.code(),
        Some(PANIC_STATUS),
        "{what} panicked:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(
        !String::from_utf8_lossy(&out.stderr).contains("panicked"),
        "{what} panicked:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

fn assert_both_inputs_do_not_panic(command: &str, record: &str, label: &str) {
    assert_no_panic(
        &run_stdin(command, record),
        &format!("{command} (stdin, {label})"),
    );
    assert_no_panic(
        &run_file(command, record),
        &format!("{command} (file, {label})"),
    );
}

/// Assert `annotate-vcf` succeeded and wrote `record` back unannotated.
fn assert_passed_through(out: &Output, record: &str, what: &str) {
    assert_no_panic(out, what);
    assert!(
        out.status.success(),
        "{what}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    let line = stdout
        .lines()
        .find(|l| !l.starts_with('#'))
        .unwrap_or_else(|| panic!("{what}: record not passed through:\n{stdout}"));
    let fields: Vec<&str> = line.split('\t').collect();
    let expected: Vec<&str> = record.trim_end_matches('\n').split('\t').collect();
    // CHROM..ALT unchanged. QUAL and FILTER are not compared: the stdin path
    // drops QUAL, FILTER, INFO, FORMAT and the sample columns (#2300), and both
    // paths write a `.` FILTER back as `PASS`.
    assert_eq!(fields[..5], expected[..5], "{what}: {line}");
    // INFO carries no annotation.
    assert_eq!(fields[7], ".", "{what}: {line}");
}

/// Assert the file path rejected the record at parse time, as the file reader
/// does for POS 0, rather than panicking or passing it through.
fn assert_rejected_by_parser(out: &Output, what: &str) {
    assert_no_panic(out, what);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(1), "{what}: {stderr}");
    assert!(
        stderr.contains("Missing position in VCF record"),
        "{what}: {stderr}"
    );
}

#[test]
fn annotate_vcf_does_not_panic_on_pos_u64_max() {
    assert_both_inputs_do_not_panic("annotate-vcf", AT_U64_MAX, "POS u64::MAX");
}

/// stdin accepts an empty REF and passes the record through unannotated; the
/// file path's VCF reader rejects it before annotation.
#[test]
fn annotate_vcf_handles_empty_ref_at_pos_zero() {
    assert_passed_through(
        &run_stdin("annotate-vcf", EMPTY_REF_AT_ZERO),
        EMPTY_REF_AT_ZERO,
        "annotate-vcf (stdin, empty REF at POS 0)",
    );
    assert_rejected_by_parser(
        &run_file("annotate-vcf", EMPTY_REF_AT_ZERO),
        "annotate-vcf (file, empty REF at POS 0)",
    );
}

/// A multi-base REF at `u64::MAX` is a well-formed VCF line, so both input
/// paths accept it and pass it through: the run succeeds and the record is
/// written back unannotated, not dropped.
#[test]
fn annotate_vcf_passes_an_out_of_range_record_through() {
    assert_passed_through(
        &run_stdin("annotate-vcf", AT_U64_MAX),
        AT_U64_MAX,
        "annotate-vcf (stdin, POS u64::MAX)",
    );
    assert_passed_through(
        &run_file("annotate-vcf", AT_U64_MAX),
        AT_U64_MAX,
        "annotate-vcf (file, POS u64::MAX)",
    );
}

/// stdin accepts the record and reports the empty REF as a per-record error
/// (`vcf_to_genomic_hgvs` refuses it), without aborting the run; the file
/// path's VCF reader rejects it.
#[test]
fn vcf_to_hgvs_handles_empty_ref_at_pos_zero() {
    let what = "vcf-to-hgvs (stdin, empty REF at POS 0)";
    let out = run_stdin("vcf-to-hgvs", EMPTY_REF_AT_ZERO);
    assert_no_panic(&out, what);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{what}: {stderr}");
    assert!(
        stderr
            .lines()
            .any(|l| l.starts_with("ERROR: NC_000021.9:0 ")
                && l.contains("Empty REF at NC_000021.9:0")),
        "{what}: empty REF not reported:\n{stderr}"
    );
    assert_rejected_by_parser(
        &run_file("vcf-to-hgvs", EMPTY_REF_AT_ZERO),
        "vcf-to-hgvs (file, empty REF at POS 0)",
    );
}

/// `vcf-to-hgvs` converts the record with `vcf_to_genomic_hgvs`, whose
/// `vcf.pos + prefix_len` and `start + len - 1` arithmetic overflowed at POS
/// `u64::MAX`, and at `u64::MAX - 1` for a 2-base REF, until #2288.
#[test]
fn vcf_to_hgvs_does_not_panic_near_pos_u64_max() {
    // Run every case before asserting, so each panic site is reported.
    let mut panicked = Vec::new();
    for (record, label) in [
        (AT_U64_MAX, "POS u64::MAX"),
        (AT_U64_MAX_MINUS_1, "POS u64::MAX - 1"),
    ] {
        for (input, out) in [
            ("stdin", run_stdin("vcf-to-hgvs", record)),
            ("file", run_file("vcf-to-hgvs", record)),
        ] {
            let stderr = String::from_utf8_lossy(&out.stderr);
            if out.status.code() == Some(PANIC_STATUS) || stderr.contains("panicked") {
                panicked.push(format!("vcf-to-hgvs ({input}, {label}):\n{stderr}"));
            }
        }
    }
    assert!(panicked.is_empty(), "{}", panicked.join("\n"));
}

/// A plus-strand transcript with genomic coordinates on chr1.
fn plus_strand_transcript() -> Transcript {
    Transcript::new(
        "NM_TEST.1".to_string(),
        Some("TEST".to_string()),
        Strand::Plus,
        "ACGT".repeat(25),
        Some(11),
        Some(90),
        vec![Exon::with_genomic(1, 1, 100, 1001, 1100)],
        Some("chr1".to_string()),
        Some(1001),
        Some(1100),
        Default::default(),
        ManeStatus::None,
        None,
        None,
    )
}

/// Run each `(what, f)` and fail the test naming every one that panicked. An
/// `Err` result is an acceptable outcome; only a panic is not.
type Call<'a> = Box<dyn FnOnce() + std::panic::UnwindSafe + 'a>;

fn assert_calls_do_not_panic(calls: Vec<(String, Call<'_>)>) {
    let panicked: Vec<String> = calls
        .into_iter()
        .filter_map(|(what, f)| std::panic::catch_unwind(f).is_err().then_some(what))
        .collect();
    assert!(panicked.is_empty(), "panicked: {panicked:?}");
}

/// `VcfToHgvsConverter::convert` added the trimmed offsets to POS unchecked in
/// `convert_single_allele` (`src/vcf/to_hgvs.rs`) until #2305. It now refuses
/// a 2-base REF at POS `u64::MAX` with a position-overflow error.
#[test]
fn vcf_to_hgvs_converter_does_not_panic_at_pos_u64_max() {
    let tx = plus_strand_transcript();
    let converter = VcfToHgvsConverter::new(&tx);
    let vcf = VcfRecord::deletion("chr1", u64::MAX, "AT");
    let result = std::panic::catch_unwind(|| converter.convert(&vcf))
        .expect("VcfToHgvsConverter::convert panicked at POS u64::MAX");
    let err = result.expect_err("a REF with no representable end must be refused");
    assert!(
        err.to_string().contains("overflow"),
        "unexpected error: {err}"
    );
}

/// `vcf_to_genomic_hgvs` computed `vcf.pos + prefix_len` and then
/// `start + len - 1` unchecked until #2288.
#[test]
fn vcf_to_genomic_hgvs_does_not_panic_near_pos_u64_max() {
    assert_calls_do_not_panic(
        [u64::MAX, u64::MAX - 1]
            .into_iter()
            .map(|pos| {
                let vcf = VcfRecord::deletion("chr1", pos, "AT");
                let call: Call<'static> = Box::new(move || {
                    let _ = vcf_to_genomic_hgvs(&vcf, 0);
                });
                (format!("vcf_to_genomic_hgvs at POS {pos}"), call)
            })
            .collect(),
    );
}
