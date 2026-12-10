//! Issue #2340 — strict parsing refused `LRG_<N>t<k>:c.` intronic positions
//! (`W4007`) that the spec lists as correct.
//!
//! Source: <https://github.com/fulcrumgenomics/ferro-hgvs/issues/2340>.
//!
//! `background/refseq.md:48`–`:49` sorts the forms explicitly:
//!
//! > **not correct:** `NM_004006.2:c.357+1G>A`, `LRG_199:c.357+1G>A`.
//! > **correct:** `NC_000023.10(NM_004006.2):c.357+1G>A`,
//! > `NG_012232.1(NM_004006.2):c.357+1G>A`, `LRG_199t1:c.357+1G>A`.
//!
//! An LRG transcript is defined on its own LRG genomic record, so it carries the
//! intron context the `checklist.md:20` condition asks for without an
//! `NG_`/`NC_` wrapper. #834 read the clause as covering every transcript
//! reference and so refused it; `rulings[lrg-transcript-intronic-position]`
//! records the narrower reading.
//!
//! The parse-stage cases are pinned on both the `c.` and the `n.` axis, because
//! the predicate has one arm per axis and #834 widened both; so are the
//! normalize-stage cases below. The three groups are the discriminating set: the
//! LRG transcript is accepted, while the LRG genomic record used with `c.`/`n.`
//! and a bare RefSeq transcript are still refused, so neither "LRG is exempt"
//! nor "intronic positions are fine" passes them.
//!
//! Every test here runs on a [`MockProvider`], so they all run on PR CI. The
//! reference-backed cases in `normalize_tests.rs` (`lrg_intronic_normalization`)
//! are `#[ignore]`d and do not; the contract is carried here.

use ferro_hgvs::error_handling::{ErrorConfig, ErrorMode, ErrorType};
use ferro_hgvs::hgvs::parser::parse_hgvs_with_config;
use ferro_hgvs::reference::transcript::{Exon, Strand, Transcript};
use ferro_hgvs::{
    parse_hgvs, FerroError, MockProvider, NormalizeConfig, Normalizer, ReferenceProvider,
    ShuffleDirection,
};

use crate::defect_371_transcript_exit::{
    exons_with_run_at_exon1_end, intron_leading_with, junction_provider_named, CONTIG,
};

/// Strict parse refusal message, or `None` when strict accepts.
fn strict_refusal(input: &str) -> Option<String> {
    match parse_hgvs_with_config(input, ErrorConfig::strict()) {
        Ok(parsed) => {
            assert_eq!(
                parsed.result.to_string(),
                input,
                "an accepted input renders as authored"
            );
            None
        }
        Err(e) => Some(e.to_string()),
    }
}

/// Whether a lenient parse of `input` carries a `W4007` warning.
fn lenient_warns_w4007(input: &str) -> bool {
    parse_hgvs_with_config(input, ErrorConfig::lenient())
        .expect("lenient mode accepts every input in this file")
        .warnings
        .iter()
        .any(|w| w.error_type == ErrorType::IntronicOnBareTranscript)
}

#[test]
fn an_lrg_transcript_intronic_position_is_accepted_in_strict_mode() {
    for input in [
        // refseq.md:49's own "correct" example.
        "LRG_199t1:c.357+1G>A",
        "LRG_199t1:c.94-2A>G",
        // An allele member, because the description-wide walk reaches members.
        "LRG_199t1:c.[357+1G>A;360G>A]",
        // The n. arm of the same predicate.
        "LRG_199t1:n.357+1G>A",
        "LRG_163t1:n.20-6del",
    ] {
        assert_eq!(
            strict_refusal(input),
            None,
            "refseq.md:49 lists `LRG_199t1:c.357+1G>A` as correct, so strict must accept {input}"
        );
        assert!(
            !lenient_warns_w4007(input),
            "an LRG transcript intronic position is conformant, so lenient must not warn W4007 \
             on {input}"
        );
    }
}

#[test]
fn the_lrg_genomic_record_used_with_a_transcript_axis_is_still_refused() {
    // refseq.md:48 names `LRG_199:c.357+1G>A` as "not correct": the genomic
    // record used with `c.`. The exemption is for the transcript only.
    for input in ["LRG_199:c.357+1G>A", "LRG_199:n.357+1G>A"] {
        let refusal = strict_refusal(input)
            .unwrap_or_else(|| panic!("strict must still refuse {input} (refseq.md:48)"));
        assert!(
            refusal.contains("W4007"),
            "the refusal of {input} must still be checklist.md:20's W4007; got: {refusal}"
        );
        assert!(
            refusal.contains("LRG_<N>t<k>"),
            "the refusal of {input} names the LRG transcript, refseq.md:49's correct form, as \
             the repair; got: {refusal}"
        );
        assert!(
            lenient_warns_w4007(input),
            "lenient must still warn W4007 on {input}"
        );
    }
}

#[test]
fn a_bare_refseq_transcript_intronic_position_is_still_refused() {
    // refseq.md:48's other "not correct" example, and its n. counterpart.
    for input in ["NM_004006.2:c.357+1G>A", "NR_004006.2:n.357+1G>A"] {
        let refusal = strict_refusal(input)
            .unwrap_or_else(|| panic!("strict must still refuse {input} (refseq.md:48)"));
        assert!(
            refusal.contains("W4007"),
            "the refusal of {input} must still be checklist.md:20's W4007; got: {refusal}"
        );
        assert!(
            lenient_warns_w4007(input),
            "lenient must still warn W4007 on {input}"
        );
    }
}

// ---------------------------------------------------------------------------
// The normalize stage. The predicate has three callers (strict parse, strict
// normalize, and the `#1704` re-parenting of an offset ferro manufactured), so
// the exemption reaches all three. These pin the other two on the
// `defect_371_transcript_exit` junction fixture, served under an LRG name.
// ---------------------------------------------------------------------------

/// An LRG transcript or the LRG genomic record, hosted on [`CONTIG`], with a
/// four-base `A` run flush against exon 1's 3' end and an intron leading `AA`,
/// so a 3' shuffle of `c.7del` (`n.17del`) crosses into the intron and lands on
/// `c.10+2del` (`n.20+2del`). `coding` picks the axis the record serves.
fn lrg_provider(accession: &str, strand: Strand, coding: bool) -> MockProvider {
    let intron = intron_leading_with("AA");
    let exons = exons_with_run_at_exon1_end('A');
    let blocks = [exons[0].as_str(), exons[1].as_str(), exons[2].as_str()];
    junction_provider_named(strand, blocks, &intron, coding, Some(CONTIG), accession)
}

/// The SPEC-FORM refusal: `checklist.md:20`'s EINTRONIC error.
///
/// `detail: Some(_)` is what separates it from every capability-failure
/// `IntronicVariant`, all of which carry `detail: None` (the comment at the
/// strict ladder in `src/normalize/mod.rs` says so). Matching the structured
/// variant rather than its message keeps a rewording from hiding the refusal.
fn is_eintronic_refusal(err: &FerroError) -> bool {
    matches!(
        err,
        FerroError::IntronicVariant {
            detail: Some(_),
            ..
        }
    )
}

/// Normalize `input` and return the rendered result and its warning codes.
fn normalize_with_codes(
    provider: &MockProvider,
    input: &str,
    mode: ErrorMode,
) -> Result<(String, Vec<&'static str>), FerroError> {
    let parsed = parse_hgvs(input)?;
    let normalizer = Normalizer::with_config(
        provider.clone(),
        NormalizeConfig::default()
            .with_direction(ShuffleDirection::ThreePrime)
            .with_error_mode(mode),
    );
    let diagnosed = normalizer.normalize_with_diagnostics(&parsed);
    let plain = normalizer.normalize(&parsed);
    match (&diagnosed, &plain) {
        (Ok(outcome), Ok(result)) => assert_eq!(outcome.result, *result),
        (Err(diagnostic_error), Err(plain_error)) => assert_eq!(
            std::mem::discriminant(diagnostic_error),
            std::mem::discriminant(plain_error),
            "both public exits must refuse for the same reason"
        ),
        _ => panic!("normalization exits disagree: {diagnosed:?} versus {plain:?}"),
    }
    let outcome = diagnosed?;
    Ok((
        outcome.result.to_string(),
        outcome.warnings.iter().map(|w| w.code()).collect(),
    ))
}

/// Normalize `input` and return the rendered result alone.
fn normalize(provider: &MockProvider, input: &str, mode: ErrorMode) -> Result<String, FerroError> {
    normalize_with_codes(provider, input, mode).map(|(rendered, _)| rendered)
}

#[test]
fn strict_normalize_accepts_an_authored_lrg_transcript_intronic_position() {
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, transcript_input, record_input) in [
            (true, "LRG_5t1:c.10+2del", "LRG_5:c.10+2del"),
            (false, "LRG_5t1:n.20+2del", "LRG_5:n.20+2del"),
        ] {
            let transcript = lrg_provider("LRG_5t1", strand, coding);
            assert_eq!(
                normalize_with_codes(&transcript, transcript_input, ErrorMode::Strict),
                Ok((transcript_input.to_string(), vec![])),
                "the strict normalize rung shares the predicate, so it accepts the LRG \
                 transcript form too, with no warning ({strand:?})"
            );

            // The control: the LRG genomic record used with `c.`/`n.` is still
            // refused at the strict normalize rung, as refseq.md:48 lists it as
            // not correct.
            let record = lrg_provider("LRG_5", strand, coding);
            let refusal = normalize(&record, record_input, ErrorMode::Strict)
                .expect_err("strict must still refuse the LRG genomic record on a transcript axis");
            assert!(
                is_eintronic_refusal(&refusal),
                "the refusal of {record_input} must be checklist.md:20's EINTRONIC form error \
                 ({strand:?}); got: {refusal:?}"
            );
            assert!(
                refusal.to_string().contains("LRG_<N>t<k>"),
                "the strict normalize refusal names the LRG transcript as the repair, like \
                 the parse refusal ({strand:?}); got: {refusal}"
            );
        }
    }
}

#[test]
fn a_manufactured_lrg_transcript_intronic_offset_stays_on_the_lrg_transcript() {
    // `#1704` wraps an intronic offset ferro's own shuffle manufactured on a bare
    // transcript, because a bare RefSeq transcript cannot carry it. An LRG
    // transcript can (refseq.md:49), so wrapping it in the contig would add a
    // reference the spec's own correct form does not use. Both gates that
    // re-parent (`normalize_cds` and `normalize_tx`) are pinned.
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, axis, input_pos, landed) in
            [(true, "c", "7", "10+2"), (false, "n", "17", "20+2")]
        {
            let transcript = lrg_provider("LRG_5t1", strand, coding);
            assert_eq!(
                normalize(
                    &transcript,
                    &format!("LRG_5t1:{axis}.{input_pos}del"),
                    ErrorMode::Lenient
                ),
                Ok(format!("LRG_5t1:{axis}.{landed}del")),
                "a manufactured offset on an LRG transcript is rendered on the LRG \
                 transcript, not as {CONTIG}(LRG_5t1) ({axis}., {strand:?})"
            );

            // The control: the LRG genomic record hosted on a contig is still
            // wrapped, so the result above is the transcript exemption and not
            // LRG at large.
            let record = lrg_provider("LRG_5", strand, coding);
            assert_eq!(
                normalize(
                    &record,
                    &format!("LRG_5:{axis}.{input_pos}del"),
                    ErrorMode::Lenient
                ),
                Ok(format!("{CONTIG}(LRG_5):{axis}.{landed}del")),
                "the LRG genomic record still takes the wrapper ({axis}., {strand:?})"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// An LRG transcript whose intron ferro cannot place on a genome.
//
// Before #2340 an LRG transcript intronic description that could not be
// resolved rode the `#682` W4007 echo in lenient mode. That recovery exists for
// the bare-transcript form error, which an LRG transcript no longer is. What it
// also covered is the real limit: the intronic shuffle runs on genomic bases, so
// without a genomic placement for the transcript (cdot has no alignment, an exon
// has no genomic coordinates, or the provider does not serve the contig) there
// is nothing to shuffle on. That is a capability gap, not a defect in the input,
// so it takes the reduced-capability contract the no-genome provider already
// uses: lenient and silent echo the input with `REDUCED_CAPABILITY_NO_GENOME`,
// and strict refuses with `ReducedReferenceCapability` rather than hand back a
// knowingly-unnormalized result.
// ---------------------------------------------------------------------------

/// The shapes an LRG transcript's intron can lack a genomic placement in. The
/// provider serves a genome in every one (`has_genomic_data()` is true), so the
/// whole-provider no-genome degrade is not what is under test.
#[derive(Debug, Clone, Copy)]
enum Unplaced {
    /// The transcript names no chromosome: cdot has no genomic alignment for it.
    NoChromosome,
    /// The transcript names a chromosome the provider does not serve.
    UnservedChromosome,
    /// The exons carry no genomic coordinates.
    ExonsWithoutGenomicCoordinates,
}

const UNPLACED: [Unplaced; 3] = [
    Unplaced::NoChromosome,
    Unplaced::UnservedChromosome,
    Unplaced::ExonsWithoutGenomicCoordinates,
];

/// [`lrg_provider`] with the transcript's genomic placement removed as `shape`
/// says. The contig stays served so the provider still has genomic data.
fn unplaced_provider(
    accession: &str,
    strand: Strand,
    coding: bool,
    shape: Unplaced,
) -> MockProvider {
    let mut provider = lrg_provider(accession, strand, coding);
    let placed = provider
        .get_transcript(accession)
        .expect("the fixture serves the transcript");
    let (chromosome, exons) = match shape {
        Unplaced::NoChromosome => (None, placed.exons.clone()),
        Unplaced::UnservedChromosome => (Some("NC_UNSERVED.1".to_string()), placed.exons.clone()),
        Unplaced::ExonsWithoutGenomicCoordinates => (
            placed.chromosome.clone(),
            placed
                .exons
                .iter()
                .map(|e| Exon::new(e.number, e.start, e.end))
                .collect(),
        ),
    };
    provider.add_transcript(Transcript::new(
        placed.id.clone(),
        placed.gene_symbol.clone(),
        placed.strand,
        placed.sequence.clone(),
        placed.cds_start,
        placed.cds_end,
        exons,
        chromosome,
        placed.genomic_start,
        placed.genomic_end,
        placed.genome_build,
        placed.mane_status,
        None,
        None,
    ));
    assert!(provider.has_genomic_data());
    provider
}

#[test]
fn an_unplaced_lrg_transcript_intron_degrades_in_lenient_and_refuses_in_strict() {
    for strand in [Strand::Plus, Strand::Minus] {
        for shape in UNPLACED {
            for (coding, inputs) in [
                (true, ["LRG_5t1:c.10+2del", "LRG_5t1:c.10+2_12del"]),
                (false, ["LRG_5t1:n.20+2del", "LRG_5t1:n.20+2_22del"]),
            ] {
                let provider = unplaced_provider("LRG_5t1", strand, coding, shape);
                for input in inputs {
                    for mode in [ErrorMode::Lenient, ErrorMode::Silent] {
                        assert_eq!(
                            normalize_with_codes(&provider, input, mode),
                            Ok((input.to_string(), vec!["REDUCED_CAPABILITY_NO_GENOME"])),
                            "{mode:?}: an LRG transcript intron with no genomic placement echoes \
                             the input as degraded, with no W4007 ({shape:?}, {strand:?})"
                        );
                    }
                    let refusal = normalize(&provider, input, ErrorMode::Strict)
                        .expect_err("strict must not hand back a knowingly-unnormalized result");
                    assert!(
                        matches!(refusal, FerroError::ReducedReferenceCapability { .. }),
                        "strict refuses {input} as a capability gap, not as the checklist.md:20 \
                         form error ({shape:?}, {strand:?}); got: {refusal:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn an_unplaced_lrg_transcript_member_does_not_take_its_exonic_sibling_down() {
    // The degrade is per member: `normalize_allele` recurses through
    // `normalize_core`, so the exonic member still shifts to the end of
    // exon 2's C run (c.30) under the 3' rule (general.md:44).
    for strand in [Strand::Plus, Strand::Minus] {
        for shape in UNPLACED {
            let provider = unplaced_provider("LRG_5t1", strand, true, shape);
            for mode in [ErrorMode::Lenient, ErrorMode::Silent] {
                assert_eq!(
                    normalize_with_codes(&provider, "LRG_5t1:c.[10+2del;12delC]", mode),
                    Ok((
                        "LRG_5t1:c.[10+2del;30del]".to_string(),
                        vec!["REDUCED_CAPABILITY_NO_GENOME"]
                    )),
                    "{mode:?} ({shape:?}, {strand:?})"
                );
            }
            assert!(matches!(
                normalize(&provider, "LRG_5t1:c.[10+2del;12delC]", ErrorMode::Strict),
                Err(FerroError::ReducedReferenceCapability { .. })
            ));
        }
    }
}

#[test]
fn a_transcript_only_lrg_provider_keeps_the_existing_canonical_degrade() {
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, input, expected) in [
            (true, "LRG_5t1:c.10+2delA", "LRG_5t1:c.10+2del"),
            (false, "LRG_5t1:n.20+2delA", "LRG_5t1:n.20+2del"),
        ] {
            let unplaced = unplaced_provider("LRG_5t1", strand, coding, Unplaced::NoChromosome);
            let mut provider = MockProvider::new();
            provider.add_transcript((*unplaced.get_transcript("LRG_5t1").unwrap()).clone());
            assert!(!provider.has_genomic_data());
            for mode in [ErrorMode::Lenient, ErrorMode::Silent] {
                assert_eq!(
                    normalize_with_codes(&provider, input, mode),
                    Ok((expected.to_string(), vec!["REDUCED_CAPABILITY_NO_GENOME"])),
                    "{mode:?}, {strand:?}: keep the existing no-genome canonicalization"
                );
            }
        }
    }
}

#[test]
fn an_lrg_intron_does_not_turn_other_conversion_failures_into_capability_gaps() {
    for strand in [Strand::Plus, Strand::Minus] {
        let noncoding = lrg_provider("LRG_5t1", strand, false);
        let placed = lrg_provider("LRG_5t1", strand, true);
        for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
            for (provider, input) in [
                (&noncoding, "LRG_5t1:c.10+2del"),
                (&placed, "LRG_5t1:c.9+2del"),
                (&placed, "LRG_5t1:n.19+2del"),
            ] {
                let error = normalize(provider, input, mode)
                    .expect_err("an undefined CDS or non-boundary anchor is not missing placement");
                assert!(
                    matches!(error, FerroError::ConversionError { .. }),
                    "{mode:?}, {strand:?}, {input}: preserve the original failure, got {error:?}"
                );
            }
        }
        for shape in UNPLACED {
            let unplaced = unplaced_provider("LRG_5t1", strand, true, shape);
            for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                for input in ["LRG_5t1:c.9+2del", "LRG_5t1:n.19+2del"] {
                    assert!(matches!(
                        normalize(&unplaced, input, mode),
                        Err(FerroError::ConversionError { .. })
                    ), "{mode:?}, {strand:?}, {shape:?}, {input}: a missing placement does not repair an invalid anchor");
                }
            }
        }
    }
}

#[test]
fn an_unplaced_bare_transcript_intron_still_takes_the_w4007_recovery() {
    // The controls: the forms `checklist.md:20` still covers keep the `#682`
    // echo-with-W4007 in lenient and the EINTRONIC refusal in strict, on the
    // same unplaced geometry.
    for strand in [Strand::Plus, Strand::Minus] {
        for shape in UNPLACED {
            for (accession, coding, input) in [
                ("NM_TEST.1", true, "NM_TEST.1:c.10+2del"),
                ("LRG_5", true, "LRG_5:c.10+2del"),
                ("NR_TEST.1", false, "NR_TEST.1:n.20+2del"),
                ("LRG_5", false, "LRG_5:n.20+2del"),
            ] {
                let provider = unplaced_provider(accession, strand, coding, shape);
                assert_eq!(
                    normalize_with_codes(&provider, input, ErrorMode::Lenient),
                    Ok((input.to_string(), vec!["INTRONIC_ON_BARE_TRANSCRIPT"])),
                    "({shape:?}, {strand:?})"
                );
                let refusal = normalize(&provider, input, ErrorMode::Strict)
                    .expect_err("strict refuses the bare form");
                assert!(
                    is_eintronic_refusal(&refusal),
                    "({shape:?}, {strand:?}): got {refusal:?}"
                );
            }
        }
    }
}
