//! Issue #2360: a `g.` or `m.` repeat was compared with the number of copies in
//! the first fetch, though its tract ran past the fetch. An equal count came
//! back unchanged. Near the tract's 3' end, a count one off became a one-unit
//! `del` or `dup`, which is a different variant. Those results rest away from the
//! fetch's edges, so the growth loop accepted them. Every other count was
//! expanded to the whole tract.

use ferro_hgvs::{parse_hgvs, JsonProvider, NormalizeConfig, Normalizer, ShuffleDirection};

const GENOMIC: &str = "NC_000099.1";
const MITOCHONDRIAL: &str = "NC_012920.1";
const AXES: [(&str, char); 2] = [(GENOMIC, 'g'), (MITOCHONDRIAL, 'm')];

/// `len` cyclic `ACGT` bases with each `unit` repeated over its 1-based,
/// inclusive `first..=last`.
fn sequence(len: usize, tracts: &[(&str, usize, usize)]) -> String {
    let mut bases: Vec<u8> = "ACGT".bytes().cycle().take(len).collect();
    for &(unit, first, last) in tracts {
        for (base, repeated) in bases[first - 1..last].iter_mut().zip(unit.bytes().cycle()) {
            *base = repeated;
        }
    }
    String::from_utf8(bases).unwrap()
}

fn normalizer(
    contig: &str,
    sequence: &str,
    window_size: u64,
    direction: ShuffleDirection,
) -> Normalizer<JsonProvider> {
    let mut provider = JsonProvider::new();
    provider.add_genomic_sequence(contig, sequence);
    let mut config = NormalizeConfig::default().with_direction(direction);
    config.window_size = window_size;
    Normalizer::with_config(provider, config)
}

fn normalize(normalizer: &Normalizer<JsonProvider>, input: &str) -> String {
    let once = normalizer.normalize(&parse_hgvs(input).unwrap()).unwrap();
    let twice = normalizer.normalize(&once).unwrap();
    assert_eq!(once.to_string(), twice.to_string(), "{input}");
    once.to_string()
}

/// The first fetch holds `2 * window` copies at g.2000. That count was the only
/// one of the three left at its anchor.
#[test]
fn a_count_equal_to_the_fetched_copies_is_expanded_to_the_tract() {
    let sequence = sequence(4000, &[("A", 1001, 3001)]);
    for (contig, axis) in AXES {
        let window = NormalizeConfig::default().window_size;
        let normalizer = normalizer(contig, &sequence, window, ShuffleDirection::ThreePrime);
        for count in 2 * window - 1..=2 * window + 1 {
            assert_eq!(
                normalize(&normalizer, &format!("{contig}:{axis}.2000A[{count}]")),
                format!("{contig}:{axis}.1001_3001A[{count}]"),
            );
        }
    }
}

/// Near the end of the tract the edit shifts to, the first fetch holds that end
/// but not the other. A count one off the copies it holds was typed as a change
/// of one copy (`g.3001del`, `g.3001dup`), where the tract has 2,001.
#[test]
fn a_count_beside_the_fetched_copies_is_not_a_one_copy_change() {
    let sequence = sequence(4000, &[("A", 1001, 3001)]);
    let window = NormalizeConfig::default().window_size;
    for (direction, anchor, fetched, end) in [
        // g.2891-3001: `window - 1` bases before the anchor, and 11 after it.
        (ShuffleDirection::ThreePrime, 2990, window + 11, 3001),
        // g.1001-1110: 9 bases before the anchor, and `window` after it.
        (ShuffleDirection::FivePrime, 1010, window + 10, 1001),
    ] {
        let normalizer = normalizer(GENOMIC, &sequence, window, direction);
        for count in fetched - 1..=fetched + 1 {
            assert_eq!(
                normalize(&normalizer, &format!("{GENOMIC}:g.{anchor}A[{count}]")),
                format!("{GENOMIC}:g.1001_3001A[{count}]"),
                "{direction:?}"
            );
        }
        // One copy off the tract's own count is still a one-copy change.
        for (count, edit) in [(2000, "del"), (2002, "dup")] {
            assert_eq!(
                normalize(&normalizer, &format!("{GENOMIC}:g.{anchor}A[{count}]")),
                format!("{GENOMIC}:g.{end}{edit}"),
                "{direction:?}"
            );
        }
    }
}

/// A tract too long for the largest fetch cannot be stated, so the repeat is
/// returned as written. It was typed as `g.75001del`.
#[test]
fn a_repeat_in_a_tract_past_the_growth_cap_is_returned_as_written() {
    let sequence = sequence(80_000, &[("A", 5001, 75_001)]);
    let window = NormalizeConfig::default().window_size;
    let normalizer = normalizer(GENOMIC, &sequence, window, ShuffleDirection::ThreePrime);
    for count in window + 10..=window + 12 {
        let input = format!("{GENOMIC}:g.74990A[{count}]");
        assert_eq!(normalize(&normalizer, &input), input);
    }
}

/// A contig's own ends are real, so a tract that touches one is complete there.
#[test]
fn a_tract_at_a_contig_end_is_stated_in_full() {
    for (tract, input, expected) in [
        (("A", 1, 601), "300A[300]", "1_601A[300]"),
        (("A", 1001, 1600), "1300A[300]", "1001_1600A[300]"),
        (("A", 1, 1600), "800A[300]", "1_1600A[300]"),
    ] {
        let sequence = sequence(1600, &[tract]);
        let window = NormalizeConfig::default().window_size;
        let normalizer = normalizer(GENOMIC, &sequence, window, ShuffleDirection::ThreePrime);
        assert_eq!(
            normalize(&normalizer, &format!("{GENOMIC}:g.{input}")),
            format!("{GENOMIC}:g.{expected}"),
        );
    }
}

/// A unit as long as the window: the copy before the anchor is outside the first
/// fetch, so the tract it ends was not seen. The unit's three copies are at
/// g.501-800, and a rotation of it starts at the anchor, g.801. The repeat was
/// typed against that rotation (`g.801_900dup` for `[2]`).
#[test]
fn a_tract_before_the_anchor_is_found_when_the_unit_is_as_long_as_the_window() {
    let unit = aperiodic_unit(100);
    // The rotation differs from the unit in its first and last bases, so the
    // unit's tract ends at g.800 and the rotation's starts at g.801.
    let rotated = format!("{}{}", &unit[2..], &unit[..2]);
    assert_ne!(rotated[..1], unit[..1]);
    assert_ne!(rotated[99..], unit[99..]);
    let sequence = sequence(1600, &[(&unit, 501, 800), (&rotated, 801, 900)]);
    let window = NormalizeConfig::default().window_size;
    let normalizer = normalizer(GENOMIC, &sequence, window, ShuffleDirection::ThreePrime);
    for (count, expected) in [(2, "701_800del"), (0, "501_800del")] {
        assert_eq!(
            normalize(&normalizer, &format!("{GENOMIC}:g.801{unit}[{count}]")),
            format!("{GENOMIC}:g.{expected}"),
        );
    }
}

/// The same at the fetch's 3' edge, from a random search. The fetch starts at the
/// contig's first base, so only its 3' edge is artificial, and it does not hold
/// a whole copy after the anchor. The repeat was typed as `g.1_8dup`.
#[test]
fn a_tract_after_the_anchor_is_found_when_the_unit_is_longer_than_the_window() {
    let sequence = "CAAAAACAAAAACACAAAAACACAAAAACACACAAAAGCCCGGAACTAG";
    for window in [3, 1000] {
        let normalizer = normalizer(GENOMIC, sequence, window, ShuffleDirection::ThreePrime);
        assert_eq!(
            normalize(&normalizer, "NC_000099.1:g.6ACAAAAAC[2]"),
            "NC_000099.1:g.25_32del",
            "window {window}"
        );
    }
}

/// `len` bases with no short period, from a fixed linear congruential generator.
fn aperiodic_unit(len: usize) -> String {
    let mut state = 12_345_u32;
    (0..len)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            char::from(b"ACGT"[(state >> 16) as usize % 4])
        })
        .collect()
}

/// `window_size` bounds the cost of a fetch, not the answer. Each repeat gives
/// what a fetch that already holds the contig gives, for every unit length,
/// anchor phase, spelling, shuffle direction and count around the copies
/// fetched. The anchors lie in the tract's middle, where the fetch holds neither
/// end, near each end, where it holds that end only, and just past its 3' end.
#[test]
fn a_repeat_input_does_not_depend_on_the_window_size() {
    const LEN: usize = 1600;
    for (contig, axis) in AXES {
        for unit in ["A", "AC", "AAC"] {
            for (first, last) in [(501, 1100), (1, 600), (1001, LEN)] {
                let sequence = sequence(LEN, &[(unit, first, last)]);
                for direction in [ShuffleDirection::ThreePrime, ShuffleDirection::FivePrime] {
                    let whole = normalizer(contig, &sequence, LEN as u64, direction);
                    for window in [1, 7, 100] {
                        let grown = normalizer(contig, &sequence, window as u64, direction);
                        for anchor in (first..first + 3)
                            .chain([first + 50])
                            .chain(first + 300..first + 303)
                            .chain([last - 50])
                            .chain(last - 2..=last + 3)
                            .filter(|&anchor| anchor <= LEN)
                        {
                            let fetched = (anchor - first).min(window - 1)
                                + last.saturating_sub(anchor).min(window)
                                + 1;
                            let copies = fetched / unit.len();
                            let range_end = anchor + 2 * unit.len() - 1;
                            let range =
                                (range_end <= last).then(|| format!("{anchor}_{range_end}"));
                            for position in [Some(anchor.to_string()), range].into_iter().flatten()
                            {
                                for count in (0..2).chain(copies.saturating_sub(2)..copies + 3) {
                                    let input =
                                        format!("{contig}:{axis}.{position}{unit}[{count}]");
                                    assert_eq!(
                                        normalize(&grown, &input),
                                        normalize(&whole, &input),
                                        "{input}, tract {first}_{last}, window {window}, \
                                         {direction:?}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}
