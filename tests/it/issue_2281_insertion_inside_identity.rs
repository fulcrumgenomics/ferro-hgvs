//! An insertion that 3'-shifts into an identity member's span leaves an allele
//! that denotes no sequence (#2281).
//!
//! ```text
//! local 370..390  GGCCCT CCGCGG TGCCCCTGA      376_381 = CCGCGG, its own reverse complement
//!
//! g.[375_376insCA;376_381inv;385_386del]
//!   before  g.[376_377insAC;376_381=;384_387C[2]]
//!   after   g.[376_377insAC;384_387C[2]]
//! ```
//!
//! The palindromic `inv` normalizes to `376_381=`. The insertion at its 5' edge
//! 3'-shifts (`T|CA|CC` == `TC|AC|C`) to junction 376|377, which is inside the
//! identity's span. The applier then has no resulting sequence for the allele,
//! and `FERRO_ASSERT_SEQUENCE` fires on it. The input applies cleanly.
//!
//! `merge::drop_identity_members_covered_by_siblings` already dropped an
//! identity that a shift-blocking sibling overlaps (#1297, #1321, #1416). It
//! now also drops one with an insertion's junction strictly inside it. An
//! insertion at either edge still leaves the identity alone, and the tests
//! below pin both sides of that line.
//!
//! These cases use the GRCh38 window `adjacency_confluence_proptest` edits, so
//! they are the shape that property generated. That property cannot catch this
//! without `FERRO_ASSERT_SEQUENCE`: its soundness half compares sequences only
//! when the output applies, and an output that denotes nothing does not.

use ferro_hgvs::error_handling::ErrorMode;
use ferro_hgvs::{parse_hgvs, NormalizeConfig, Normalizer, ShuffleDirection};

use crate::common::cis_apply_oracle::apply_with;
use crate::common::hg38_window::{local_desc, provider, HG38_WINDOW};

/// Normalize `body` against the window in strict mode and return the output.
///
/// Also asserts that the output denotes the same sequence as the input under
/// the independent applier, that `normalize_with_diagnostics()` agrees with
/// `normalize()`, and that the output is a fixed point of normalization.
fn normalized_preserving(body: &str, direction: ShuffleDirection) -> String {
    let input = local_desc(body);
    let variant = parse_hgvs(&input).expect("input parses");
    let normalizer = Normalizer::with_config(
        provider(),
        NormalizeConfig::default()
            .with_error_mode(ErrorMode::Strict)
            .with_direction(direction),
    );
    let output = normalizer
        .normalize(&variant)
        .unwrap_or_else(|e| panic!("{input} was refused: {e}"))
        .to_string();
    let with_diagnostics = normalizer
        .normalize_with_diagnostics(&variant)
        .unwrap_or_else(|e| panic!("{input} was refused with diagnostics: {e}"))
        .result
        .to_string();
    assert_eq!(
        with_diagnostics, output,
        "{input}: `normalize()` and `normalize_with_diagnostics()` disagree"
    );
    let again = normalizer
        .normalize(&parse_hgvs(&output).expect("output parses"))
        .unwrap_or_else(|e| panic!("{output} was refused: {e}"))
        .to_string();
    assert_eq!(again, output, "{input}: {output} is not a fixed point");
    let p = provider();
    let before = apply_with(&p, HG38_WINDOW, &input);
    assert!(before.is_some(), "the input {input} must denote a sequence");
    assert_eq!(
        before,
        apply_with(&p, HG38_WINDOW, &output),
        "{input} normalized to {output}, which does not denote the input's sequence"
    );
    output
}

/// The allele from #2281, in both member orders, keeps the insertion and the
/// repeat and drops the identity the insertion shifted into.
#[test]
fn the_reported_allele_drops_the_identity_the_insertion_lands_in() {
    for body in [
        "[375_376insCA;376_381inv;385_386del]",
        "[385_386del;376_381inv;375_376insCA]",
    ] {
        assert_eq!(
            normalized_preserving(body, ShuffleDirection::ThreePrime),
            "NC_TESTWIN.1:g.[376_377insAC;384_387C[2]]",
            "{body}"
        );
    }
}

/// Without the deletion, the reported shape reduces to the insertion alone.
#[test]
fn a_palindromic_inversion_beside_an_insertion() {
    assert_eq!(
        normalized_preserving("[375_376insCA;376_381inv]", ShuffleDirection::ThreePrime),
        "NC_TESTWIN.1:g.376_377insAC"
    );
}

/// Under the 5' rule the insertion has no room to shift (`T|CA|C`), so it
/// stays at 375|376, the identity's 5' edge, and the identity is kept.
#[test]
fn under_the_five_prime_rule_the_insertion_stays_at_the_edge() {
    assert_eq!(
        normalized_preserving("[375_376insCA;376_381inv]", ShuffleDirection::FivePrime),
        "NC_TESTWIN.1:g.[375_376insCA;376_381=]"
    );
}

/// An insertion that cannot shift in either direction (`G|T|C`), authored
/// strictly inside the identity, drops it under both rules. This is the 5'
/// path's coverage of the drop itself, which the shifted cases above reach only
/// under the 3' rule.
#[test]
fn an_unshiftable_insertion_inside_the_identity_drops_it_in_both_directions() {
    for direction in [ShuffleDirection::ThreePrime, ShuffleDirection::FivePrime] {
        assert_eq!(
            normalize_strict("[376_381=;378_379insT]", direction),
            "NC_TESTWIN.1:g.378_379insT",
            "{direction:?}"
        );
    }
}

/// The identity need not come from an `inv`: an authored `=` takes the same
/// path, and so does the broken output itself, which used to be a fixed point.
#[test]
fn an_authored_identity_with_an_insertion_shifting_into_it() {
    for body in ["[375_376insCA;376_381=]", "[376_377insAC;376_381=]"] {
        let output = normalize_strict(body, ShuffleDirection::ThreePrime);
        assert_eq!(output, "NC_TESTWIN.1:g.376_377insAC", "{body}");
    }
    assert_eq!(
        normalized_preserving("[375_376insCA;376_381=]", ShuffleDirection::ThreePrime),
        "NC_TESTWIN.1:g.376_377insAC"
    );
}

/// A sibling outside the identity does not stop the drop, and is kept.
#[test]
fn only_the_identity_with_the_insertion_inside_it_is_dropped() {
    assert_eq!(
        normalized_preserving(
            "[375_376insCA;376_381=;390_391insT]",
            ShuffleDirection::ThreePrime
        ),
        "NC_TESTWIN.1:g.[376_377insAC;390_391insT]"
    );
}

/// The discriminating side: an insertion at an identity's **edge** is outside
/// the bases it names, so the identity stays. A rule that dropped any identity
/// an insertion touches would pass every test above and fail these.
#[test]
fn an_insertion_at_an_identitys_edge_leaves_it_alone() {
    // 3' edge, the insertion having shifted there from the 5' side.
    assert_eq!(
        normalized_preserving("[375_376insCA;376=]", ShuffleDirection::ThreePrime),
        "NC_TESTWIN.1:g.[376=;376_377insAC]"
    );
    // 3' edge of a multi-base identity, authored there.
    assert_eq!(
        normalized_preserving("[376_381=;381_382insA]", ShuffleDirection::ThreePrime),
        "NC_TESTWIN.1:g.[376_381=;381_382insA]"
    );
    // And an identity with no insertion near it is kept, as before.
    assert_eq!(
        normalized_preserving("[376_381inv;390del]", ShuffleDirection::ThreePrime),
        "NC_TESTWIN.1:g.[376_381=;390del]"
    );
}

/// Plain strict-mode normalization, for inputs that themselves denote no
/// sequence and so cannot go through [`normalized_preserving`].
fn normalize_strict(body: &str, direction: ShuffleDirection) -> String {
    let variant = parse_hgvs(&local_desc(body)).expect("input parses");
    Normalizer::with_config(
        provider(),
        NormalizeConfig::default()
            .with_error_mode(ErrorMode::Strict)
            .with_direction(direction),
    )
    .normalize(&variant)
    .unwrap_or_else(|e| panic!("{body} was refused: {e}"))
    .to_string()
}
