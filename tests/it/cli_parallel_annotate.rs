//! Integration test for parallel batch `ferro annotate-vcf` (`-j/--workers`).
//!
//! Invariance property: the annotated output for any worker count must be
//! byte-identical to the serial (`-j1`) output, including record ordering across
//! chunk boundaries — and the same for the stderr warnings about ALTs that fail
//! to convert (#2292). Uses the committed micro chr21 GFF fixture (one transcript,
//! `NR_027228.1`, two exons) so the test needs no external data.

use std::io::Write;
use std::process::Command;
use tempfile::NamedTempFile;

// Exon ranges of NR_027228.1 in the micro GFF.
const EXONS: &[(u64, u64)] = &[(5_016_902, 5_017_178), (5_011_799, 5_012_256)];
const BASES: [&str; 4] = ["A", "C", "G", "T"];

/// Every `FAILING_EVERY`-th record carries a second, literal ALT `X` that fails
/// to convert, so each such record writes one stderr warning (#2292) and the
/// warnings are spread across chunk boundaries.
const FAILING_EVERY: usize = 997;

/// Write a VCF with `n` distinct records placed inside the transcript's exons
/// (so every record annotates). `n` exceeds the driver's 4096-record chunk size
/// so ordering is exercised across multiple chunks. Each record has a unique ID
/// so any reordering changes the output byte stream. Returns the number of
/// records given a failing ALT (see [`FAILING_EVERY`]).
fn write_vcf(n: usize) -> (NamedTempFile, std::path::PathBuf, usize) {
    let mut tf = tempfile::Builder::new().suffix(".vcf").tempfile().unwrap();
    writeln!(tf, "##fileformat=VCFv4.2").unwrap();
    writeln!(tf, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    // Walk positions across both exons, cycling as needed to reach `n`, but give
    // every record a unique ID so duplicate positions stay distinguishable.
    let mut written = 0usize;
    let mut id = 0usize;
    let mut failing = 0usize;
    while written < n {
        for &(start, end) in EXONS {
            for pos in start..=end {
                if written >= n {
                    break;
                }
                let r = BASES[(pos % 4) as usize];
                let a = BASES[((pos + 1) % 4) as usize];
                let alt = if id.is_multiple_of(FAILING_EVERY) {
                    failing += 1;
                    format!("{a},X")
                } else {
                    a.to_string()
                };
                writeln!(tf, "NC_000021.9\t{pos}\tv{id}\t{r}\t{alt}\t.\tPASS\t.").unwrap();
                written += 1;
                id += 1;
            }
        }
    }
    tf.flush().unwrap();
    let path = tf.path().to_path_buf();
    (tf, path, failing)
}

/// `(stdout, stderr)` of `annotate-vcf -j<workers>`.
fn annotate(vcf: &std::path::Path, workers: usize) -> (Vec<u8>, String) {
    let bin = env!("CARGO_BIN_EXE_ferro");
    let out = Command::new(bin)
        .args([
            "annotate-vcf",
            "-i",
            vcf.to_str().unwrap(),
            "--gff",
            "tests/fixtures/annotation/refseq_chr21_micro.gff3",
            "--build",
            "GRCh38",
            "-j",
            &workers.to_string(),
            "-o",
            "-",
        ])
        .output()
        .expect("run ferro annotate-vcf");
    assert!(
        out.status.success(),
        "annotate-vcf -j{workers} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    (
        out.stdout,
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

#[test]
fn parallel_annotate_output_is_byte_identical_to_serial() {
    let (_keep, vcf, failing) = write_vcf(10_000); // > 2 chunks
    let (serial, serial_err) = annotate(&vcf, 1);
    // Sanity: the output actually contains annotations, not just pass-through.
    assert!(
        String::from_utf8_lossy(&serial).contains("HGVS_C="),
        "expected annotated records"
    );
    // One warning per record with a failing ALT, in input order, plus the
    // end-of-run summary.
    assert!(failing > 2, "failing ALTs should span chunks");
    let warnings: Vec<&str> = serial_err
        .lines()
        .filter(|l| l.starts_with("WARNING: "))
        .collect();
    assert_eq!(warnings.len(), failing, "{serial_err}");
    assert!(warnings.iter().all(|l| l.contains("('X')")), "{serial_err}");
    assert_eq!(
        serial_err.lines().last(),
        Some(
            format!("Alleles not annotated: {failing} (0 reserved ALTs skipped, {failing} failed to convert)")
                .as_str()
        )
    );
    for workers in [2usize, 4, 8] {
        let (out, err) = annotate(&vcf, workers);
        assert_eq!(
            serial, out,
            "annotate-vcf -j{workers} output differs from serial (-j1)"
        );
        assert_eq!(
            serial_err, err,
            "annotate-vcf -j{workers} stderr differs from serial (-j1)"
        );
    }
}

#[test]
fn parallel_annotate_is_deterministic() {
    let (_keep, vcf, _) = write_vcf(8_000);
    assert_eq!(annotate(&vcf, 8), annotate(&vcf, 8));
}
