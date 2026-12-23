//! Regression tests for issue #573: intronic shuffle window must be sized to
//! cover the enclosing intron.
//!
//! When the huge-intron cap in `intronic_window_bounds` fires (intron span
//! exceeds `MAX_INTRONIC_SHUFFLE_WINDOW = 64 KiB`), the fallback window is the
//! variant-only window, which may not include both intron edges. Before the fix
//! the caller silently used `saturating_sub` to compute `intron_rel_start`,
//! clamping to 1 when the near intron edge lay outside the fetched window.
//! That 1-valued boundary passed the `flip_intronic_for_strand` in-window guard
//! on minus-strand transcripts, producing incorrect normalization. After the
//! fix both callers (`normalize_intronic_cds` and `normalize_intronic_tx`)
//! explicitly checked that both intron edges lay within the resolved window and
//! returned a `ConversionError` when they did not.
//!
//! #2356 replaced that refusal: an intron edge outside the window is replaced
//! by the window's own (artificial) edge, and the window grows until the
//! shuffle rests clear of it, so a variant in an intron longer than the cap
//! normalizes instead of failing. The #573 defect, a clamped boundary silently
//! treated as real, cannot recur: a result near an artificial edge is not
//! returned. `issue_2356_intronic_shuffle_window_growth.rs` covers the growth
//! and the cap.
//!
//! #682 interaction: the two `c.` fixtures here use a *bare* `NM_` transcript
//! (no `NG_(…)`/`NC_(…)` context), which is itself a spec-invalid intronic form
//! (W4007 / EINTRONIC). In warn-only (default) mode that form-level invalidity
//! is the actionable signal, so `normalize()` surfaces W4007. Until #2356 it
//! also echoed the input in place of the internal shuffle-window
//! `ConversionError`; since #2356 the shuffle succeeds, and the output equals
//! the input because the deleted base has unlike neighbours and does not
//! move. The `n.`-on-`NM_` case (not classified as intronic-on-bare-transcript)
//! returned the `ConversionError` until #2356 and now normalizes.
//!
//! Fixture geometry (minus strand, `c.`/`n.` notation):
//!
//! ```text
//! genomic:  1001  1021                           69980  70000
//!                 |<——————— intron (~68960 bp) ————————>|
//!           [exon2: 1001..1020]                         [exon1: 69981..70000]
//!           tx 21-40 (3'-end, small genomic)            tx 1-20 (5'-end, large genomic)
//! ```
//!
//! The intron (genomic 1021..69980) is 68960 bases — above the 64 KiB cap.
//! Two variants are tested, each hitting one of the two out-of-window cases:
//!
//! - `c.20+3`: near the 5'-donor end (large genomic coords); after the cap
//!   fires, `intron_g_start` (1021) < `seq_start` (~69878). Before #573
//!   this silently clamped `intron_rel_start` to 1.
//!
//! - `c.21-3`: near the 3'-acceptor end (small genomic coords); after the cap
//!   fires, `intron_g_end + 1` (69981) > `seq_end` (~1123). Before #573
//!   this silently clamped `intron_rel_end` to `seq_len`.

use ferro_hgvs::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
use ferro_hgvs::{parse_hgvs, MockProvider, Normalizer};

/// Build a mock provider with:
/// - A minus-strand transcript `NM_573TEST.1` whose single intron is
///   ~68960 bp (above the 64 KiB `MAX_INTRONIC_SHUFFLE_WINDOW` cap).
/// - A genomic sequence long enough to cover any variant-sized fetch window
///   used by the normalizer.
fn make_huge_intron_fixture() -> MockProvider {
    // Genomic sequence: 70 100 arbitrary bases (enough to cover up to position
    // 70099 inclusive; the largest fetch window in these tests ends at ~70078).
    let genomic_seq = "ACGT".repeat(17525); // 17525 * 4 = 70100 bytes
    assert_eq!(genomic_seq.len(), 70100);

    // Transcript sequence: 40 bases (two 20-bp exons).
    let tx_seq = "ACGT".repeat(10); // 40 bytes

    // Exons in transcript order.  On a minus-strand transcript the first exon
    // has the largest genomic coordinates.
    //   Exon 1: tx 1-20, genomic 69981-70000
    //   Exon 2: tx 21-40, genomic 1001-1020
    //
    // Computed intron (by `compute_introns`):
    //   intron.genomic_start = downstream.genomic_end + 1 = 1020 + 1 = 1021
    //   intron.genomic_end   = upstream.genomic_start - 1 = 69981 - 1 = 69980
    //   size = 69980 - 1021 + 1 = 68960  (> 65536 cap)
    let transcript = Transcript::new(
        "NM_573TEST.1".to_string(),
        Some("HUGEGENE".to_string()),
        Strand::Minus,
        tx_seq,
        Some(1),
        Some(40),
        vec![
            Exon::with_genomic(1, 1, 20, 69981, 70000),
            Exon::with_genomic(2, 21, 40, 1001, 1020),
        ],
        Some("chr_huge".to_string()),
        Some(1001),
        Some(70000),
        GenomeBuild::GRCh38,
        ManeStatus::None,
        None,
        None,
    );

    let mut provider = MockProvider::new();
    provider.add_genomic_sequence("chr_huge", genomic_seq);
    provider.add_transcript(transcript);
    provider
}

/// Assert warn-only (default) mode returns a bare intronic form unchanged and
/// surfaces W4007 (#682). Until #2356 the #573 guard fired internally and the
/// input was echoed in place of its `ConversionError`; since #2356 the shuffle
/// runs, so "unchanged" holds only for a fixture variant that does not move.
fn expect_w4007_warn_echo(provider: MockProvider, input: &str) {
    let normalizer = Normalizer::new(provider);
    let variant = parse_hgvs(input).expect("parse should succeed");
    let out = normalizer.normalize(&variant).unwrap_or_else(|e| {
        panic!("bare-NM intronic form must warn, not error (#682) for {input:?}, got {e:?}")
    });
    assert_eq!(
        out.to_string(),
        input,
        "warn-only mode must echo the bare intronic form unchanged"
    );
    let diag = normalizer
        .normalize_with_diagnostics(&variant)
        .expect("diagnostics should succeed in warn-only mode");
    assert!(
        diag.warnings
            .iter()
            .any(|w| w.code() == "INTRONIC_ON_BARE_TRANSCRIPT"),
        "expected INTRONIC_ON_BARE_TRANSCRIPT (W4007) for {input:?}, got {:?}",
        diag.warnings
    );
}

/// **Regression — near 5'-donor (`c.20+3`): `intron_g_start` outside the cap
/// fallback window.**
///
/// Variant: `c.20+3del` — 3 bases into the intron from the upstream exon.
/// On minus strand, this is at genomic position 69981 - 3 = 69978.
///
/// After the cap fires: `seq_start ≈ 69878`, `seq_end ≈ 70078`, so
/// `intron_g_start = 1021 < seq_start`. Before #573 minus-strand normalization
/// silently proceeded with a wrong `boundaries.left`; from #573 to #2356 the
/// #573 guard refused it internally and, because this is a *bare* `NM_`
/// intronic form, warn-only mode surfaced W4007 and echoed the input (#682).
/// Since #2356 the near edge is artificial and the window grows; the deleted
/// base does not move, so the output is the input, still with W4007.
#[test]
fn near_donor_huge_intron_cds_warns_w4007() {
    let provider = make_huge_intron_fixture();
    expect_w4007_warn_echo(provider, "NM_573TEST.1:c.20+3del");
}

/// **Regression — near 3'-acceptor (`c.21-3`): `intron_g_end + 1` outside the
/// cap fallback window.**
///
/// Variant: `c.21-3del` — 3 bases into the intron from the downstream exon.
/// On minus strand, this is at genomic position 1020 + 3 = 1023.
///
/// After the cap fires: `seq_start ≈ 923`, `seq_end ≈ 1123`, so
/// `intron_g_end + 1 = 69981 > seq_end`.
///
/// Before #573: `69980.saturating_sub(923)` = 69057, a relative boundary far
/// past the fetched window, which `flip_intronic_for_strand` would have caught;
/// the #573 guard refused it earlier with a clearer diagnostic, and warn-only
/// mode surfaced W4007 and echoed the bare form (#682). Since #2356 the far
/// edge is artificial and the window grows; as with the donor case the deleted
/// base does not move, so the output is the input, still with W4007.
#[test]
fn near_acceptor_huge_intron_cds_warns_w4007() {
    let provider = make_huge_intron_fixture();
    expect_w4007_warn_echo(provider, "NM_573TEST.1:c.21-3del");
}

/// **`n.` parity — near 5'-donor via `normalize_intronic_tx`.**
///
/// Mirrors `near_donor_huge_intron_cds_warns_w4007` but uses `n.` notation,
/// which routes through `normalize_intronic_tx` instead of
/// `normalize_intronic_cds`. Until #2356 this returned the #573
/// `ConversionError`; the window now grows past the near edge instead. The
/// deleted base has unlike neighbours, so it does not move, and the result is a
/// fixed point.
#[test]
fn near_donor_huge_intron_tx_normalizes() {
    let normalizer = Normalizer::new(make_huge_intron_fixture());
    let input = "NM_573TEST.1:n.20+3del";
    let once = normalizer
        .normalize(&parse_hgvs(input).expect("parse should succeed"))
        .expect("an intronic n. variant in a 64 KiB+ intron normalizes")
        .to_string();
    assert_eq!(once, input);
    let twice = normalizer
        .normalize(&parse_hgvs(&once).expect("output parses"))
        .expect("the output re-normalizes")
        .to_string();
    assert_eq!(twice, once);
}
