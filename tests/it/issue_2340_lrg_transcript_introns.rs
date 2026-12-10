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
use ferro_hgvs::reference::provider::{AlignmentGap, GenomicPlacement};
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
            diagnostic_error, plain_error,
            "both public exits must refuse with the same error"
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

/// Add a whole-contig LRG placement in transcript orientation. A chromosome-only
/// base after parent 180 is the first intronic base after exon 1 on either strand.
fn with_lrg_gaps(
    mut provider: MockProvider,
    strand: Strand,
    gaps: Vec<AlignmentGap>,
) -> MockProvider {
    let length = provider.get_sequence_length(CONTIG).unwrap();
    let chromosome = "NC_000001.11";
    provider.add_genomic_sequence(
        chromosome,
        provider.get_genomic_sequence(CONTIG, 0, length).unwrap(),
    );
    let mut transcript = (*provider.get_transcript("LRG_5t1").unwrap()).clone();
    if transcript.chromosome.as_deref() == Some(CONTIG) {
        transcript.chromosome = Some(chromosome.to_string());
        provider.add_transcript(transcript);
    }
    let placement = GenomicPlacement {
        nc: parse_hgvs(&format!("{chromosome}:g.1del"))
            .unwrap()
            .accession()
            .unwrap()
            .clone(),
        parent_start: 1,
        nc_start: 1,
        nc_end: length,
        strand,
        gaps,
    };
    assert!(placement.gaps_are_consistent());
    // An assembly +2 offset after the exon is only +1 on the LRG record.
    if placement
        .gaps
        .first()
        .is_some_and(|gap| gap.parent_at == 180)
    {
        let anchor = placement.parent_to_nc(180).unwrap();
        let assembly_second = if strand == Strand::Plus {
            anchor + 2
        } else {
            anchor - 2
        };
        assert_eq!(placement.nc_to_parent(assembly_second), Some(181));
    }
    provider.add_genomic_placement("LRG_5", placement);
    provider
}

fn revcomp(sequence: &str) -> String {
    sequence
        .chars()
        .rev()
        .map(|base| match base {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            other => other,
        })
        .collect()
}

/// Where a gapped `LRG_5` alignment puts a bare `LRG_5t1`.
struct GappedLrg<'a> {
    strand: Strand,
    coding: bool,
    /// `(last aligned record base, length)` of each chromosome-only gap.
    chromosome_only: &'a [(u64, u64)],
    /// `(first record-only base, length)` of each record-only gap.
    record_only: &'a [(u64, u64)],
    /// The chromosome-only base, in record (transcript) direction.
    inserted: char,
    chromosome: &'a str,
    /// Whether the provider serves the `LRG_5` record's own bases.
    record: bool,
}

/// A bare `LRG_5t1` whose exons are on `chromosome`, as an assembly provider
/// has them, and whose record aligns to that chromosome with gaps.
///
/// The `LRG_5` record is the junction fixture in transcript direction (exon 1
/// ends `AAAA`, intron 1 starts `AA`, so on the record `c.7del` is `c.10+2del`).
/// The chromosome is derived from the record through the placement: each
/// aligned base copied (complemented on the minus strand), each chromosome-only
/// base `inserted`, each record-only base dropped. The transcript's exons are
/// mapped onto the chromosome the same way, so both frames are consistent and
/// differ only by the gaps.
fn gapped_lrg_provider(layout: &GappedLrg) -> MockProvider {
    let exons = exons_with_run_at_exon1_end('A');
    let intron = intron_leading_with("AA");
    let on_record = junction_provider_named(
        Strand::Plus,
        [&exons[0], &exons[1], &exons[2]],
        &intron,
        layout.coding,
        Some("LRG_5"),
        "LRG_5t1",
    );
    let record_length = on_record.get_sequence_length("LRG_5").unwrap();
    let record = on_record
        .get_genomic_sequence("LRG_5", 0, record_length)
        .unwrap();
    let mut gaps: Vec<AlignmentGap> = layout
        .chromosome_only
        .iter()
        .map(|&(at, len)| AlignmentGap::chromosome_only(at, len))
        .chain(
            layout
                .record_only
                .iter()
                .map(|&(at, len)| AlignmentGap::parent_only(at, len)),
        )
        .collect();
    gaps.sort_by_key(|gap| gap.parent_at);
    let extra: u64 = layout.chromosome_only.iter().map(|&(_, len)| len).sum();
    let missing: u64 = layout.record_only.iter().map(|&(_, len)| len).sum();
    let nc_length = record_length + extra - missing;
    let placement = GenomicPlacement {
        nc: parse_hgvs(&format!("{}:g.1del", layout.chromosome))
            .unwrap()
            .accession()
            .unwrap()
            .clone(),
        parent_start: 1,
        nc_start: 1,
        nc_end: nc_length,
        strand: layout.strand,
        gaps,
    };
    assert!(placement.gaps_are_consistent());
    let minus = layout.strand == Strand::Minus;
    let oriented = |base: char| {
        if minus {
            revcomp(&base.to_string()).chars().next().unwrap()
        } else {
            base
        }
    };
    let chromosome: String = (1..=nc_length)
        .map(|nc| match placement.nc_to_parent(nc) {
            Some(parent) => oriented(record.as_bytes()[parent as usize - 1] as char),
            None => oriented(layout.inserted),
        })
        .collect();
    let mut transcript = (*on_record.get_transcript("LRG_5t1").unwrap()).clone();
    let to_chromosome = |lo: u64, hi: u64| {
        let a = placement.parent_to_nc(lo).unwrap();
        let b = placement.parent_to_nc(hi).unwrap();
        (a.min(b), a.max(b))
    };
    for exon in &mut transcript.exons {
        let (lo, hi) = to_chromosome(exon.genomic_start.unwrap(), exon.genomic_end.unwrap());
        // Every aligned exon base reads the same on both frames.
        for nc in lo..=hi {
            let parent = placement.nc_to_parent(nc).unwrap();
            assert_eq!(
                chromosome.as_bytes()[nc as usize - 1] as char,
                oriented(record.as_bytes()[parent as usize - 1] as char)
            );
        }
        exon.genomic_start = Some(lo);
        exon.genomic_end = Some(hi);
    }
    let (lo, hi) = to_chromosome(
        transcript.genomic_start.unwrap(),
        transcript.genomic_end.unwrap(),
    );
    transcript.genomic_start = Some(lo);
    transcript.genomic_end = Some(hi);
    transcript.strand = layout.strand;
    transcript.chromosome = Some(layout.chromosome.to_string());
    let mut provider = if layout.record {
        on_record
    } else {
        MockProvider::new()
    };
    provider.add_transcript(transcript);
    provider.add_genomic_sequence(layout.chromosome, chromosome);
    provider.add_genomic_placement("LRG_5", placement);
    assert!(provider.has_genomic_data());
    provider
}

/// Gap sets around the exon 1 / intron 1 junction (record base 180 is exon 1's
/// last base, 181..=182 the intron's `AA`). The first three change what the
/// chromosome reads across the junction; the rest lie outside the shuffled
/// region and only translate the frame.
/// `(start, length)` of each gap of one kind.
type Gaps = &'static [(u64, u64)];

const GAP_SETS: [(Gaps, Gaps); 7] = [
    // An extra `A` after the exon: the chromosome reads `c.10+3del`.
    (&[(180, 1)], &[]),
    // The record's first intronic `A` is missing: the chromosome reads `c.10+1del`.
    (&[], &[(181, 1)]),
    // The net length cancels, but the interior is still not one aligned block.
    (&[(180, 1)], &[(190, 1)]),
    (&[(100, 1)], &[]),
    (&[(280, 1)], &[]),
    (&[(281, 1)], &[]),
    (&[], &[(5, 1)]),
];

#[test]
fn a_gapped_lrg_placement_normalizes_on_the_lrg_record() {
    let mut failures = Vec::new();
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, axis, input_pos, output_pos) in
            [(true, "c", "7", "10+2"), (false, "n", "17", "20+2")]
        {
            for (chromosome_only, record_only) in GAP_SETS {
                let provider = gapped_lrg_provider(&GappedLrg {
                    strand,
                    coding,
                    chromosome_only,
                    record_only,
                    inserted: 'A',
                    chromosome: "NC_000001.11",
                    record: true,
                });
                let expected = format!("LRG_5t1:{axis}.{output_pos}del");
                for input in [format!("LRG_5t1:{axis}.{input_pos}del"), expected.clone()] {
                    for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                        if normalize_with_codes(&provider, &input, mode)
                            != Ok((expected.clone(), vec![]))
                        {
                            failures.push(format!(
                                "{strand:?}/{chromosome_only:?}/{record_only:?}/{mode:?}: {input} -> {:?}",
                                normalize_with_codes(&provider, &input, mode)
                            ));
                        }
                    }
                    // The frame does not depend on how far the fetch reaches, and
                    // the result is a fixed point on both public exits.
                    // A window larger than the record is clamped to it.
                    for window in [0, 10, NormalizeConfig::default().window_size, 100_000] {
                        let mut config =
                            NormalizeConfig::default().with_direction(ShuffleDirection::ThreePrime);
                        config.window_size = window;
                        let normalizer = Normalizer::with_config(provider.clone(), config);
                        let parsed = parse_hgvs(&input).unwrap();
                        for diagnosed in [false, true] {
                            let once = |variant: &ferro_hgvs::HgvsVariant| {
                                if diagnosed {
                                    normalizer
                                        .normalize_with_diagnostics(variant)
                                        .map(|outcome| outcome.result)
                                } else {
                                    normalizer.normalize(variant)
                                }
                            };
                            let first = once(&parsed);
                            let second = first.as_ref().ok().map(once);
                            let ok = matches!(&first, Ok(v) if v.to_string() == expected)
                                && matches!(&second, Some(Ok(v)) if v.to_string() == expected);
                            if !ok {
                                failures.push(format!(
                                    "{strand:?}/{chromosome_only:?}/{record_only:?}/window{window}/diagnosed{diagnosed}: {input} -> {first:?} -> {second:?}"
                                ));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn a_gapped_lrg_placement_chooses_the_alignment_onto_the_consumed_chromosome() {
    // An `Unknown`-build transcript on NC_000001.10, with a gap-free alignment
    // to NC_000001.11 registered first. Reading the .11 alignment would keep
    // the chromosome frame and give `c.10+3del`.
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, input, expected) in [
            (true, "LRG_5t1:c.7del", "LRG_5t1:c.10+2del"),
            (false, "LRG_5t1:n.17del", "LRG_5t1:n.20+2del"),
        ] {
            let mut provider = MockProvider::new();
            let length = {
                let gapped = gapped_lrg_provider(&GappedLrg {
                    strand,
                    coding,
                    chromosome_only: &[(180, 1)],
                    record_only: &[],
                    inserted: 'A',
                    chromosome: "NC_000001.10",
                    record: true,
                });
                let mut transcript = (*gapped.get_transcript("LRG_5t1").unwrap()).clone();
                transcript.genome_build = ferro_hgvs::reference::transcript::GenomeBuild::Unknown;
                let placement = gapped
                    .genomic_placement(parse_hgvs("LRG_5:g.1del").unwrap().accession().unwrap())
                    .unwrap();
                let mut gap_free = placement.clone();
                gap_free.nc = parse_hgvs("NC_000001.11:g.1del")
                    .unwrap()
                    .accession()
                    .unwrap()
                    .clone();
                gap_free.gaps = Vec::new();
                gap_free.nc_end -= 1;
                provider.add_genomic_placement("LRG_5", gap_free);
                provider.add_genomic_placement("LRG_5", placement);
                for contig in ["LRG_5", "NC_000001.10"] {
                    let len = gapped.get_sequence_length(contig).unwrap();
                    provider.add_genomic_sequence(
                        contig,
                        gapped.get_genomic_sequence(contig, 0, len).unwrap(),
                    );
                }
                provider.add_transcript(transcript);
                gapped.get_sequence_length("NC_000001.10").unwrap()
            };
            assert!(length > 0);
            for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                assert_eq!(
                    normalize_with_codes(&provider, input, mode),
                    Ok((expected.to_string(), vec![])),
                    "{strand:?} {mode:?}"
                );
            }
        }
    }
}

#[test]
fn a_gapped_lrg_placement_without_its_record_degrades_instead_of_reading_the_chromosome() {
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, authored, manufactured, exon_edge) in [
            (
                true,
                "LRG_5t1:c.10+2del",
                "LRG_5t1:c.7del",
                "LRG_5t1:c.10del",
            ),
            (
                false,
                "LRG_5t1:n.20+2del",
                "LRG_5t1:n.17del",
                "LRG_5t1:n.20del",
            ),
        ] {
            let layout = |chromosome_only: &'static [(u64, u64)]| GappedLrg {
                strand,
                coding,
                chromosome_only,
                record_only: &[],
                inserted: 'A',
                chromosome: "NC_000001.11",
                record: false,
            };
            let gapped = gapped_lrg_provider(&layout(&[(180, 1)]));
            for (input, kept) in [(authored, authored), (manufactured, exon_edge)] {
                for mode in [ErrorMode::Lenient, ErrorMode::Silent] {
                    assert_eq!(
                        normalize_with_codes(&gapped, input, mode),
                        Ok((kept.to_string(), vec!["REDUCED_CAPABILITY_NO_GENOME"])),
                        "{strand:?} {mode:?}: {input}"
                    );
                }
                assert!(
                    matches!(
                        normalize(&gapped, input, ErrorMode::Strict),
                        Err(FerroError::ReducedReferenceCapability { .. })
                    ),
                    "{strand:?}: {input}"
                );
            }
            // A gap-free alignment differs only by a translation, so the
            // chromosome is read as before, with or without the record.
            let affine = gapped_lrg_provider(&layout(&[]));
            for input in [authored, manufactured] {
                for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                    assert_eq!(
                        normalize_with_codes(&affine, input, mode),
                        Ok((authored.to_string(), vec![])),
                        "{strand:?} {mode:?}: {input}"
                    );
                }
            }
        }
    }
}

/// A gap-free placement can still differ from the record by a substitution,
/// which the alignment does not record. With the record's bases loaded, a bare
/// LRG transcript is shuffled on the record: here the chromosome reads the
/// record's second intronic `A` as `C`, so its frame would give `c.10+1del`.
#[test]
fn a_gap_free_lrg_placement_reads_the_record_when_it_is_loaded() {
    let mut failures = Vec::new();
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, input, expected) in [
            (true, "LRG_5t1:c.7del", "LRG_5t1:c.10+2del"),
            (true, "LRG_5t1:c.10+2del", "LRG_5t1:c.10+2del"),
            (false, "LRG_5t1:n.17del", "LRG_5t1:n.20+2del"),
            (false, "LRG_5t1:n.20+2del", "LRG_5t1:n.20+2del"),
        ] {
            let mut provider = gapped_lrg_provider(&GappedLrg {
                strand,
                coding,
                chromosome_only: &[],
                record_only: &[],
                inserted: 'A',
                chromosome: "NC_000001.11",
                record: true,
            });
            let placement = provider
                .genomic_placement(parse_hgvs("LRG_5:g.1del").unwrap().accession().unwrap())
                .unwrap();
            assert!(placement.gaps.is_empty());
            let length = provider.get_sequence_length("NC_000001.11").unwrap();
            let mut chromosome = provider
                .get_genomic_sequence("NC_000001.11", 0, length)
                .unwrap()
                .into_bytes();
            let nc = placement.parent_to_nc(182).unwrap() as usize;
            let substituted = if strand == Strand::Plus { b'C' } else { b'G' };
            assert_ne!(chromosome[nc - 1], substituted);
            chromosome[nc - 1] = substituted;
            provider.add_genomic_sequence("NC_000001.11", String::from_utf8(chromosome).unwrap());
            for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                let got = normalize_with_codes(&provider, input, mode);
                if got != Ok((expected.to_string(), vec![])) {
                    failures.push(format!("{strand:?} {mode:?}: {input} -> {got:?}"));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The intron-end bound of a bare LRG transcript's offset is the record's
/// intron: a record-only gap that shortens the chromosome's intron to three
/// bases does not make the record's `+5` past the end.
#[test]
fn an_lrg_intronic_offset_is_bounded_by_the_record_intron() {
    let mut failures = Vec::new();
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, input) in [(true, "LRG_5t1:c.10+5del"), (false, "LRG_5t1:n.20+5del")] {
            let provider = gapped_lrg_provider(&GappedLrg {
                strand,
                coding,
                chromosome_only: &[],
                record_only: &[(184, 27)],
                inserted: 'A',
                chromosome: "NC_000001.11",
                record: true,
            });
            for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                let got = normalize_with_codes(&provider, input, mode);
                if got != Ok((input.to_string(), vec![])) {
                    failures.push(format!("{strand:?} {mode:?}: {input} -> {got:?}"));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Without the record's bases, an offset longer than the chromosome's intron is
/// still a valid record position: its bound is unknown, so the provider reports
/// reduced capability rather than a conversion failure.
#[test]
fn an_lrg_offset_past_the_chromosome_intron_is_reduced_capability_without_the_record() {
    let mut failures = Vec::new();
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, input) in [(true, "LRG_5t1:c.10+5del"), (false, "LRG_5t1:n.20+5del")] {
            // The record's intron 1 is 30 bases; 27 of them are record-only, so
            // the chromosome's intron is 3 bases.
            let provider = gapped_lrg_provider(&GappedLrg {
                strand,
                coding,
                chromosome_only: &[],
                record_only: &[(184, 27)],
                inserted: 'A',
                chromosome: "NC_000001.11",
                record: false,
            });
            for mode in [ErrorMode::Lenient, ErrorMode::Silent] {
                let got = normalize_with_codes(&provider, input, mode);
                if got != Ok((input.to_string(), vec!["REDUCED_CAPABILITY_NO_GENOME"])) {
                    failures.push(format!("{strand:?} {mode:?}: {input} -> {got:?}"));
                }
            }
            let strict = normalize(&provider, input, ErrorMode::Strict);
            if !matches!(strict, Err(FerroError::ReducedReferenceCapability { .. })) {
                failures.push(format!("{strand:?} Strict: {input} -> {strict:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A boundary-spanning variant whose shuffle extent ends at the record's last
/// base reads up to that base: the record end is not padded past.
#[test]
fn a_boundary_spanning_window_can_end_at_the_last_lrg_record_base() {
    for (coding, input) in [
        (true, "LRG_5t1:c.30+2_32del"),
        (false, "LRG_5t1:n.40+2_42del"),
    ] {
        let exons = exons_with_run_at_exon1_end('A');
        let intron = intron_leading_with("AA");
        let padded = junction_provider_named(
            Strand::Plus,
            [&exons[0], &exons[1], &exons[2]],
            &intron,
            coding,
            Some("LRG_5"),
            "LRG_5t1",
        );
        // Drop the bases after exon 3, so the record ends at the transcript's
        // last base.
        let last_exon_end = padded
            .get_transcript("LRG_5t1")
            .unwrap()
            .exons
            .last()
            .and_then(|exon| exon.genomic_end)
            .unwrap();
        let record = padded
            .get_genomic_sequence("LRG_5", 0, last_exon_end)
            .unwrap();
        let mut trimmed = padded.clone();
        trimmed.add_genomic_sequence("LRG_5", record);
        for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
            let expected = normalize_with_codes(&padded, input, mode);
            assert!(expected.is_ok(), "{mode:?}: {input} -> {expected:?}");
            assert_eq!(
                normalize_with_codes(&trimmed, input, mode),
                expected,
                "{mode:?}: {input}"
            );
        }
    }
}

/// An anchor that is not an exon boundary is a conversion failure whether or
/// not the record's bases are loaded: the reduced-capability advisory is only
/// for a valid position the provider cannot read.
#[test]
fn an_invalid_lrg_anchor_is_refused_before_the_record_advisory() {
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, input) in [(true, "LRG_5t1:c.9+2del"), (false, "LRG_5t1:n.19+2del")] {
            let provider = gapped_lrg_provider(&GappedLrg {
                strand,
                coding,
                chromosome_only: &[(180, 1)],
                record_only: &[],
                inserted: 'A',
                chromosome: "NC_000001.11",
                record: false,
            });
            for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                let got = normalize(&provider, input, mode);
                assert!(
                    matches!(got, Err(FerroError::ConversionError { .. })),
                    "{strand:?} {mode:?}: {input} -> {got:?}"
                );
            }
        }
    }
}

#[test]
fn an_exonic_lrg_variant_without_a_following_intron_keeps_its_normalization() {
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, input) in [(true, "LRG_5t1:c.*8del"), (false, "LRG_5t1:n.60del")] {
            let provider = with_lrg_gaps(
                lrg_provider("LRG_5t1", strand, coding),
                strand,
                vec![AlignmentGap::chromosome_only(180, 1)],
            );
            for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                assert_eq!(
                    normalize_with_codes(&provider, input, mode),
                    Ok((input.to_string(), vec![]))
                );
            }
        }
    }
}

#[test]
fn gapped_lrg_placements_do_not_change_record_backed_or_wrapped_normalization() {
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, axis, pos) in [(true, "c", "10+2"), (false, "n", "20+2")] {
            let exons = exons_with_run_at_exon1_end('A');
            let intron = intron_leading_with("AA");
            let record = junction_provider_named(
                strand,
                [&exons[0], &exons[1], &exons[2]],
                &intron,
                coding,
                Some("LRG_5"),
                "LRG_5t1",
            );
            let record = with_lrg_gaps(record, strand, vec![AlignmentGap::chromosome_only(180, 1)]);
            let assembly = with_lrg_gaps(
                lrg_provider("LRG_5t1", strand, coding),
                strand,
                vec![AlignmentGap::chromosome_only(180, 1)],
            );
            let bare = format!("LRG_5t1:{axis}.{pos}del");
            let wrapped = format!("{CONTIG}(LRG_5t1):{axis}.{pos}del");
            for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                assert_eq!(
                    normalize_with_codes(&record, &bare, mode),
                    Ok((bare.clone(), vec![]))
                );
                assert_eq!(
                    normalize_with_codes(&assembly, &wrapped, mode),
                    Ok((wrapped.clone(), vec![]))
                );
            }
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
                (&noncoding, "LRG_5t1:c.10+2G>A"),
                (&noncoding, "LRG_5t1:c.10+2del"),
                (&noncoding, "LRG_5t1:c.1G>A"),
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

/// Without the record, an intronic position is checked only for an exon-edge
/// anchor. When the whole record intron is record-only, the chromosome's
/// exons abut and its intron has no bases; the anchor is still an exon edge,
/// so the position degrades instead of failing. A mid-exon anchor still fails.
#[test]
fn an_lrg_anchor_on_a_zero_base_chromosome_intron_degrades_without_the_record() {
    let mut failures = Vec::new();
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, valid, invalid) in [
            (
                true,
                ["LRG_5t1:c.10+2del", "LRG_5t1:c.11-2del"],
                "LRG_5t1:c.9+2del",
            ),
            (
                false,
                ["LRG_5t1:n.20+2del", "LRG_5t1:n.21-2del"],
                "LRG_5t1:n.19+2del",
            ),
        ] {
            // The record's intron 1 is bases 181..=210; all of them are
            // record-only, so the chromosome reads exon 2 right after exon 1.
            let provider = gapped_lrg_provider(&GappedLrg {
                strand,
                coding,
                chromosome_only: &[],
                record_only: &[(181, 30)],
                inserted: 'A',
                chromosome: "NC_000001.11",
                record: false,
            });
            for input in valid {
                for mode in [ErrorMode::Lenient, ErrorMode::Silent] {
                    let got = normalize_with_codes(&provider, input, mode);
                    if got != Ok((input.to_string(), vec!["REDUCED_CAPABILITY_NO_GENOME"])) {
                        failures.push(format!("{strand:?} {mode:?}: {input} -> {got:?}"));
                    }
                }
                let strict = normalize(&provider, input, ErrorMode::Strict);
                if !matches!(strict, Err(FerroError::ReducedReferenceCapability { .. })) {
                    failures.push(format!("{strand:?} Strict: {input} -> {strict:?}"));
                }
            }
            for mode in [ErrorMode::Strict, ErrorMode::Lenient, ErrorMode::Silent] {
                let got = normalize(&provider, invalid, mode);
                if !matches!(got, Err(FerroError::ConversionError { .. })) {
                    failures.push(format!("{strand:?} {mode:?}: {invalid} -> {got:?}"));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Without the record, an exonic endpoint of an intronic range is still checked
/// against the transcript's exons: a base past the transcript is a conversion
/// failure, not a capability gap. Strict and lenient modes keep their bounds
/// gate (a typed refusal, or the input with only the past-end warning); silent
/// mode skips that gate and must not return a reduced-capability success. An
/// exonic endpoint inside the transcript keeps the reduced-capability result.
#[test]
fn an_lrg_exonic_endpoint_outside_the_transcript_fails_without_the_record() {
    let mut failures = Vec::new();
    for strand in [Strand::Plus, Strand::Minus] {
        for (coding, outside, inside) in [
            (true, "LRG_5t1:c.10+2_500del", "LRG_5t1:c.10+2_11del"),
            (false, "LRG_5t1:n.20+2_61del", "LRG_5t1:n.20+2_21del"),
        ] {
            let provider = gapped_lrg_provider(&GappedLrg {
                strand,
                coding,
                chromosome_only: &[(180, 1)],
                record_only: &[],
                inserted: 'A',
                chromosome: "NC_000001.11",
                record: false,
            });
            let strict = normalize(&provider, outside, ErrorMode::Strict);
            if !matches!(strict, Err(FerroError::InvalidCoordinates { .. })) {
                failures.push(format!("{strand:?} Strict: {outside} -> {strict:?}"));
            }
            let lenient = normalize_with_codes(&provider, outside, ErrorMode::Lenient);
            if lenient != Ok((outside.to_string(), vec!["POSITION_PAST_END"])) {
                failures.push(format!("{strand:?} Lenient: {outside} -> {lenient:?}"));
            }
            let silent = normalize(&provider, outside, ErrorMode::Silent);
            if !matches!(silent, Err(FerroError::ConversionError { .. })) {
                failures.push(format!("{strand:?} Silent: {outside} -> {silent:?}"));
            }
            for mode in [ErrorMode::Lenient, ErrorMode::Silent] {
                let got = normalize_with_codes(&provider, inside, mode);
                if got != Ok((inside.to_string(), vec!["REDUCED_CAPABILITY_NO_GENOME"])) {
                    failures.push(format!("{strand:?} {mode:?}: {inside} -> {got:?}"));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
