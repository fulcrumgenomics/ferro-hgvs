//! Issue #2361: a `g.` or `m.` insertion of a copy of the adjacent bases stayed
//! an `ins` when the copy was longer than the first fetch. The growth loop
//! accepted the insertion without looking for the original outside the fetch.
//! `DNA/duplication.md:18` requires a `dup`. An inverted copy likewise lost its
//! `ins<range>inv` form.

use ferro_hgvs::sequence::reverse_complement;
use ferro_hgvs::{
    parse_hgvs, FerroError, JsonProvider, NormalizeConfig, Normalizer, ReferenceProvider,
    ShuffleDirection,
};

const GENOMIC: &str = "NC_000099.1";
const AXES: [(&str, char); 2] = [(GENOMIC, 'g'), ("NC_012920.1", 'm')];

/// `len` bases with no long repeats, from a fixed linear congruential generator.
fn aperiodic(len: usize) -> String {
    let mut state = 12_345_u32;
    (0..len)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            char::from(b"ACGT"[(state >> 16) as usize % 4])
        })
        .collect()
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

/// [`aperiodic`] with the bases around g.2851-3000 changed so that they do not
/// extend a match to it, so an inserted copy names it in either direction.
fn isolated_original(len: usize) -> String {
    let mut sequence = aperiodic(len).into_bytes();
    let other = |base: u8| if base == b'A' { b'C' } else { b'A' };
    sequence[2849] = other(sequence[2999]);
    sequence[3000] = other(sequence[2850]);
    String::from_utf8(sequence).unwrap()
}

fn normalize<P: ReferenceProvider>(normalizer: &Normalizer<P>, input: &str) -> String {
    let once = normalizer.normalize(&parse_hgvs(input).unwrap()).unwrap();
    let twice = normalizer.normalize(&once).unwrap();
    assert_eq!(once.to_string(), twice.to_string(), "{input}");
    once.to_string()
}

/// Inserting the `copied` bases that end at `position` after it, or the ones
/// that start after `position` before them, gives the same `dup` for every
/// length around the default first fetch and well past it.
#[test]
fn an_inserted_copy_longer_than_the_first_fetch_is_a_duplication() {
    let sequence = aperiodic(6000);
    let bases = sequence.as_bytes();
    let window = NormalizeConfig::default().window_size;
    for (contig, axis) in AXES {
        for direction in [ShuffleDirection::ThreePrime, ShuffleDirection::FivePrime] {
            let default = normalizer(contig, &sequence, window, direction);
            let whole = normalizer(contig, &sequence, 6000, direction);
            for copied in [50, 98, 99, 100, 101, 102, 150, 199, 200, 201, 300, 600] {
                let original = &sequence[3000 - copied..3000];
                // The original, slid as far as the bases around it allow.
                let mut slid = 3000 - copied;
                if direction == ShuffleDirection::ThreePrime {
                    while bases[slid] == bases[slid + copied] {
                        slid += 1;
                    }
                } else {
                    while bases[slid - 1] == bases[slid - 1 + copied] {
                        slid -= 1;
                    }
                }
                let expected = format!("{contig}:{axis}.{}_{}dup", slid + 1, slid + copied);
                let next = &sequence[3000..3001];
                for (first, last, spelling) in [
                    (3000, 3001, format!("ins{original}")),
                    (3000 - copied, 3001 - copied, format!("ins{original}")),
                    (3001, 3001, format!("delins{original}{next}")),
                ] {
                    let range = if first == last {
                        first.to_string()
                    } else {
                        format!("{first}_{last}")
                    };
                    let input = format!("{contig}:{axis}.{range}{spelling}");
                    let result = normalize(&default, &input);
                    assert_eq!(result, expected, "{range}, {direction:?}");
                    assert_eq!(result, normalize(&whole, &input));
                }
            }
        }
    }
}

/// The copy's own position, for a length past the first fetch.
#[test]
fn a_duplication_longer_than_the_window_names_its_original() {
    let sequence = isolated_original(6000);
    let window = NormalizeConfig::default().window_size;
    for (contig, axis) in AXES {
        for direction in [ShuffleDirection::ThreePrime, ShuffleDirection::FivePrime] {
            let normalizer = normalizer(contig, &sequence, window, direction);
            let input = format!("{contig}:{axis}.3000_3001ins{}", &sequence[2850..3000]);
            assert_eq!(
                normalize(&normalizer, &input),
                format!("{contig}:{axis}.2851_3000dup"),
                "{direction:?}"
            );
        }
    }
}

/// Two copies of a unit longer than the window, inserted beside a third, are
/// found too: the unit is looked for, not the whole payload.
#[test]
fn two_inserted_copies_of_a_long_unit_match_the_whole_contig_answer() {
    let sequence = aperiodic(6000);
    let window = NormalizeConfig::default().window_size;
    let unit = &sequence[2850..3000];
    let input = format!("{GENOMIC}:g.3000_3001ins{unit}{unit}");
    for direction in [ShuffleDirection::ThreePrime, ShuffleDirection::FivePrime] {
        let result = normalize(&normalizer(GENOMIC, &sequence, window, direction), &input);
        assert!(result.ends_with("[3]"), "{result}");
        assert_eq!(
            result,
            normalize(&normalizer(GENOMIC, &sequence, 6000, direction), &input)
        );
    }
}

/// Inputs from a random search with 5' shifting. The first insertion rests before
/// the contig's first base, where it has no 5' flank (`g.1delinsAACA`). The
/// second inserts two copies of a unit the window holds only one of.
#[test]
fn a_five_prime_shifted_copy_is_found_at_any_window_size() {
    for (sequence, input, expected) in [
        (
            "AACAACAACAAACTACAACAACAGTGAACATCCTCG",
            "g.11delinsACAA",
            "g.1_3dup",
        ),
        (
            "TAAAGTCTTAACAAAACAAAACAAAACAAAAACAGTAAATTTGCATT",
            "g.22_23insAAAACAAAAACA",
            "g.23_34AAAACA[4]",
        ),
    ] {
        for window in [1, 4, 1000] {
            let normalizer = normalizer(GENOMIC, sequence, window, ShuffleDirection::FivePrime);
            assert_eq!(
                normalize(&normalizer, &format!("{GENOMIC}:{input}")),
                format!("{GENOMIC}:{expected}"),
                "window {window}"
            );
        }
    }
}

/// An inverted copy longer than the window is recognized on either side of its
/// original, as a short one already was. `DNA/inversion.md:69` writes it
/// `g.234_235ins123_234inv`. Only the `g.` axis has this form.
#[test]
fn a_long_inverted_copy_names_its_original() {
    let sequence = aperiodic(6000);
    let window = NormalizeConfig::default().window_size;
    for direction in [ShuffleDirection::ThreePrime, ShuffleDirection::FivePrime] {
        let default = normalizer(GENOMIC, &sequence, window, direction);
        let whole = normalizer(GENOMIC, &sequence, 6000, direction);
        for copied in [50, 99, 101, 150, 600] {
            for original in [3000 - copied..3000, 3000..3000 + copied] {
                let payload = reverse_complement(&sequence[original.clone()]);
                let input = format!("{GENOMIC}:g.3000_3001ins{payload}");
                let result = normalize(&default, &input);
                assert_eq!(result, normalize(&whole, &input), "{copied} {direction:?}");
                // With 5' shifting some of the ones 3' of their original move off it.
                if direction == ShuffleDirection::ThreePrime || original.start == 3000 {
                    let (first, last) = (original.start + 1, original.end);
                    assert_eq!(
                        result,
                        format!("{GENOMIC}:g.3000_3001ins{first}_{last}inv"),
                        "{direction:?}"
                    );
                }
            }
        }
    }
}

/// A known limit: a copy longer than the 65,536 bases a fetch may grow by is not
/// looked for, and stays an `ins` though `DNA/duplication.md:18` asks for a `dup`.
#[test]
fn a_copy_longer_than_the_largest_fetch_stays_an_insertion() {
    let sequence = aperiodic(140_000);
    let window = NormalizeConfig::default().window_size;
    let normalizer = normalizer(GENOMIC, &sequence, window, ShuffleDirection::ThreePrime);
    for (copied, kind) in [(65_536, "dup"), (65_537, "ins")] {
        let original = &sequence[70_000 - copied..70_000];
        let result = normalize(
            &normalizer,
            &format!("{GENOMIC}:g.70000_70001ins{original}"),
        );
        assert!(result.contains(kind), "{copied}: {:.60}", result);
    }
}

/// How [`LengthlessProvider`] answers a read past the contig's end.
#[derive(Clone, Copy, Debug)]
enum PastEnd {
    Truncate,
    Refuse,
}

/// A provider that cannot report a contig's length, as the
/// `ReferenceProvider::get_sequence_length` default does not.
struct LengthlessProvider {
    sequence: String,
    past_end: PastEnd,
}

impl ReferenceProvider for LengthlessProvider {
    fn get_transcript(
        &self,
        id: &str,
    ) -> Result<std::sync::Arc<ferro_hgvs::reference::Transcript>, FerroError> {
        Err(FerroError::ReferenceNotFound { id: id.to_string() })
    }

    fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
        let end = match self.past_end {
            PastEnd::Truncate => end.min(self.sequence.len() as u64),
            PastEnd::Refuse => end,
        };
        self.sequence
            .get(start as usize..end as usize)
            .map(str::to_string)
            .ok_or_else(|| FerroError::ReferenceNotFound { id: id.to_string() })
    }
}

/// Without the contig's length, growing the fetch for the copy can read past the
/// contig's end. When that read is refused, the insertion keeps the 3' shift it
/// had already settled on.
#[test]
fn a_failed_read_for_the_copy_keeps_the_settled_shift() {
    let sequence = isolated_original(3120);
    // The copy of g.2851-3000, written two bases 5' of where it settles.
    let payload = format!("{}{}", &sequence[2998..3000], &sequence[2850..2998]);
    let input = format!("{GENOMIC}:g.2998_2999ins{payload}");
    for (past_end, expected) in [
        (PastEnd::Truncate, "g.2851_3000dup".to_string()),
        (
            PastEnd::Refuse,
            format!("g.3000_3001ins{}", &sequence[2850..3000]),
        ),
    ] {
        let normalizer = Normalizer::new(LengthlessProvider {
            sequence: sequence.clone(),
            past_end,
        });
        assert!(normalizer.provider().get_sequence_length(GENOMIC).is_err());
        assert_eq!(
            normalize(&normalizer, &input),
            format!("{GENOMIC}:{expected}"),
            "{past_end:?}"
        );
    }
}

/// Two copies of a 150-base unit inserted at the end of a tract that runs past
/// the largest fetch. The tract's extent cannot be stated, so the insertion is
/// not a repeat, but it keeps its 3' shift however it was written.
#[test]
fn an_insertion_beside_a_tract_past_the_largest_fetch_keeps_its_shift() {
    let bases = aperiodic(1_150);
    let (unit, flank) = bases.split_at(150);
    let sequence = format!("{flank}{}G{flank}", unit.repeat(450));
    let end = flank.len() + 450 * 150;
    let window = NormalizeConfig::default().window_size;
    let normalizer = normalizer(GENOMIC, &sequence, window, ShuffleDirection::ThreePrime);
    let results: Vec<String> = [0, 2]
        .into_iter()
        .map(|back| {
            let at = end - back;
            let payload = format!("{}{unit}{}", &unit[150 - back..], &unit[..150 - back]);
            normalize(
                &normalizer,
                &format!("{GENOMIC}:g.{at}_{}ins{payload}", at + 1),
            )
        })
        .collect();
    assert_eq!(results[0], results[1]);
    assert!(
        results[0].contains(&format!("g.{end}_{}ins", end + 1)),
        "{:.60}",
        results[0]
    );
}

/// Normalizing a repeat of a 20 kb unit, which typing now returns, follows each
/// run of the unit once. Comparing every rotation at every position took minutes.
#[test]
fn a_repeat_of_a_long_unit_normalizes_quickly() {
    let sequence = aperiodic(60_000);
    let window = NormalizeConfig::default().window_size;
    let normalizer = normalizer(GENOMIC, &sequence, window, ShuffleDirection::ThreePrime);
    let unit = &sequence[10_000..30_000];
    let start = std::time::Instant::now();
    let result = normalize(
        &normalizer,
        &format!("{GENOMIC}:g.30000_30001ins{unit}{unit}"),
    );
    assert!(result.ends_with("[3]"), "{:.60}", result);
    let elapsed = start.elapsed();
    assert!(elapsed < std::time::Duration::from_secs(20), "{elapsed:?}");
}

/// An insertion that differs from the adjacent bases in one place is not a
/// duplication and keeps its shift, whatever its length.
#[test]
fn a_long_insertion_that_is_not_a_copy_is_unchanged() {
    let mut sequence = aperiodic(6000).into_bytes();
    sequence[2999..3003].copy_from_slice(b"CAAT");
    let sequence = String::from_utf8(sequence).unwrap();
    let window = NormalizeConfig::default().window_size;
    let normalizer = normalizer(GENOMIC, &sequence, window, ShuffleDirection::ThreePrime);

    let mut payload = sequence.as_bytes()[2850..3000].to_vec();
    payload[0] = b'A';
    payload[75] = if payload[75] == b'G' { b'C' } else { b'G' };
    for payload in [
        String::from_utf8(payload).unwrap(),
        format!("A{}G", aperiodic(70_000)),
    ] {
        // The payload's leading `A` matches g.3001, so the insertion shifts.
        let result = normalize(&normalizer, &format!("{GENOMIC}:g.3000_3001ins{payload}"));
        let shift = payload
            .bytes()
            .zip(sequence.bytes().skip(3000))
            .take_while(|(a, b)| a == b)
            .count();
        assert!(shift > 0);
        let rotated = format!("{}{}", &payload[shift..], &payload[..shift]);
        assert_eq!(
            result,
            format!("{GENOMIC}:g.{}_{}ins{rotated}", 3000 + shift, 3001 + shift)
        );
    }
}
