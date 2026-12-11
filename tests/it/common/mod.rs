//! Shared test infrastructure for ferro-hgvs integration tests.
//!
//! Exposed sub-modules:
//! - `bulk_fixtures`: the one place that decides what an ABSENT bulk corpus
//!   means. Those four fixtures are release assets rather than git objects, and
//!   every suite reading them skips green without them, so
//!   `FERRO_REQUIRE_BULK_FIXTURES` promotes the skip to a failure in CI.
//! - `cis_apply_oracle`: the SPDI-based apply oracle the sibling-crossing
//!   cis-allele tests use to check that normalization did not change the
//!   sequence a description denotes, plus `sweep_sequences`, the deterministic
//!   corpus their exhaustive sweeps enumerate over and pin counts against.
//! - `synthetic`: builders for synthetic `MockProvider` fixtures across
//!   coordinate systems, used by the ins/del/dup shift coverage matrices.
//! - `failure_expectations`: per-input expectations framework for the
//!   bulk parser fixtures (cmrg, paraphase, clinvar 500K + unique). See
//!   `failure_expectations.rs` for the snapshot shape and contract;
//!   tracking issue: #174.
//! - `minimal_alignment`: enumerates every minimal alignment of a
//!   `(reference, alternate)` block and intersects them, so
//!   `rulings[unchanged-is-read-over-every-minimal-alignment]`'s "unchanged
//!   iff matched in every minimal alignment" can be computed rather than
//!   argued. The cost model is an explicit parameter because the record does
//!   not state one.
//! - `manifest`: the sibling of `bulk_fixtures` for the other input that can
//!   go missing without anything going red — a ferro-prepared reference. Every
//!   reference-aware guard skips green without one, so
//!   `FERRO_REQUIRE_MANIFEST` promotes that skip to a failure in the one job
//!   that prepares a manifest.
//! - `fixture_gen`: the shared on-demand regeneration flow (locking,
//!   subprocess, atomic rename) that `spec_fixture` and `spec_enumeration`
//!   both wrap.
//! - `hg38_window`: a verbatim GRCh38 slice, so the adjacency and copy-range
//!   suites edit real bases at real coordinates without needing a prepared
//!   reference (which CI does not have, and whose absence would make those
//!   suites skip green).
//! - `ruleset_page`: reads the normalization rules page's rule names, for
//!   the guards that check a document links to the rules instead of copying them.
//! - `rulings`: reads the adjudication ledger's `rulings` section into typed
//!   records, so the citation-currency scan and the clause index share one
//!   definition of what a record is.
//! - `cli`: `run_ferro`, which runs the `ferro` binary with arguments and
//!   optional stdin and returns its output.
//! - `spec_fixture`: regenerates the gitignored HGVS spec-normalization
//!   fixture on demand so tests that read it work on a fresh checkout.
//! - `spec_enumeration`: same, for the gitignored exhaustive spec test
//!   enumeration (`hgvs_spec_enumeration.json`).
//! - `vcf_gff`: writes a GFF3 transcript database from compact rows and reads
//!   back the INFO values `VcfAnnotator` writes for one record against it.
//!
//! `#![allow(dead_code)]`: each integration test binary that does
//! `mod common;` compiles the full common tree into its binary and the
//! compiler reports unused items as dead. Different binaries use
//! different subsets, so the warnings are per-binary noise rather than
//! a real signal.
#![allow(dead_code)]

pub mod bulk_fixtures;
pub mod cis_apply_oracle;
pub mod cli;
pub mod failure_expectations;
pub mod fixture_gen;
pub mod hg38_window;
pub mod manifest;
pub mod minimal_alignment;
pub mod ruleset_page;
pub mod rulings;
pub mod spec_enumeration;
pub mod spec_fixture;
pub mod synthetic;
pub mod vcf_gff;

/// Write generated test input to a temporary file with the requested suffix.
pub fn write_with_suffix(suffix: &str, content: &str) -> tempfile::NamedTempFile {
    use std::io::Write;

    let mut file = tempfile::Builder::new().suffix(suffix).tempfile().unwrap();
    file.write_all(content.as_bytes()).unwrap();
    file.flush().unwrap();
    file
}

/// Run the ferro CLI with piped input and capture both output streams.
/// Nonzero status is returned so callers can test command failures too.
pub fn run_ferro_stdin<S: AsRef<std::ffi::OsStr>>(args: &[S], input: &str) -> std::process::Output {
    use std::io::Write;
    use std::process::{Command, Stdio};

    let mut child = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn ferro");
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    child.wait_with_output().expect("run ferro")
}
