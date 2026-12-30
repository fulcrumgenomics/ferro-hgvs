//! Issue #2363: two or more inserted copies of a repeat unit were typed `dup`,
//! `ins` or repeat notation depending on where the insertion was written, and
//! the first two changed again on a second pass.

use crate::common::cis_apply_oracle::{apply_with, normalizers_for, provider};
use ferro_hgvs::{parse_hgvs, JsonProvider, Normalizer};

/// The contig name the shared helpers use.
const TEMPLATE: &str = "TEMPLATE";

fn normalize(normalizer: &Normalizer<JsonProvider>, input: &str) -> String {
    let variant = parse_hgvs(input).expect("parses");
    normalizer
        .normalize(&variant)
        .expect("normalizes")
        .to_string()
}

/// `sequence` with `payload` inserted after base `at`, and every way to write
/// that insertion, by the base it is written after.
fn spellings(sequence: &str, at: usize, payload: &str) -> (String, Vec<(usize, String)>) {
    let altered = format!("{}{payload}{}", &sequence[..at], &sequence[at..]);
    let spellings = (1..sequence.len())
        .filter_map(|p| {
            let inserted = &altered[p..p + payload.len()];
            (format!("{}{inserted}{}", &sequence[..p], &sequence[p..]) == altered)
                .then(|| (p, format!("{TEMPLATE}:g.{p}_{}ins{inserted}", p + 1)))
        })
        .collect();
    (altered, spellings)
}

/// The two contigs from the issue. The 3' answers are the ones a second pass
/// used to give.
#[test]
fn inserted_copies_are_a_repeat_wherever_they_are_written() {
    for (sequence, at, payload, three_prime, five_prime) in [
        (
            "AGACACCACACCACACCACACCACCACACACCACACCACACCACACCACACCAACTGCACCGTAC",
            33,
            "CACCAC",
            "g.34_39CAC[4]",
            "g.34_39CAC[4]",
        ),
        (
            "AGAAACAACACAACGGTTCATAGCA",
            9,
            "ACAACAACA",
            "g.12_14AAC[4]",
            "g.10_12ACA[4]",
        ),
    ] {
        let (_, spellings) = spellings(sequence, at, payload);
        assert!(spellings.len() > 1);
        for ((direction, normalizer), expected) in normalizers_for(sequence)
            .iter()
            .zip([three_prime, five_prime])
        {
            for (_, input) in &spellings {
                assert_eq!(
                    normalize(normalizer, input),
                    format!("{TEMPLATE}:{expected}"),
                    "{input} {direction:?}"
                );
            }
        }
    }
}

/// One to three copies inserted among imperfect repeats of short units, in both
/// directions: one change has one description, which normalizes to itself and
/// denotes the change. Two or more copies beside a copy in the reference are a
/// repeat.
#[test]
fn every_spelling_of_inserted_copies_has_one_stable_description() {
    let mut state = 2363_u32;
    let mut next = |n: usize| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 16) as usize % n
    };
    let (mut changes, mut repeats, mut failures) = (0, 0, Vec::new());
    for _ in 0..3_000 {
        let unit: String = (0..2 + next(4))
            .map(|_| char::from(b"AC"[next(2)]))
            .collect();
        let mut sequence: String = (0..3 + next(10))
            .map(|_| char::from(b"ACGT"[next(4)]))
            .collect();
        for _ in 0..1 + next(3) {
            sequence.push_str(&unit.repeat(next(5)));
            let cut = next(unit.len() + 1);
            sequence.push_str(&unit[cut..]);
            sequence.push_str(&unit[..cut]);
            if next(2) == 0 {
                sequence.push(char::from(b"ACGT"[next(4)]));
            }
        }
        sequence.extend((0..12).map(|_| char::from(b"ACGT"[next(4)])));
        let payload = unit.repeat(1 + next(3));
        let at = 1 + next(sequence.len() - 1);
        let (altered, spellings) = spellings(&sequence, at, &payload);
        // The insertion can be written over a whole copy exactly when one is
        // beside it. Stay off the ends, where not every spelling can be written.
        let period = (1..=payload.len())
            .find(|&n| payload[n..] == payload[..payload.len() - n])
            .filter(|n| payload.len().is_multiple_of(*n))
            .unwrap_or(payload.len());
        let (first, last) = (spellings[0].0, spellings[spellings.len() - 1].0);
        let is_repeat = payload.len() > period
            && last - first >= period
            && first > 1
            && last + 1 < sequence.len();
        let reference = provider(&sequence);
        for (direction, normalizer) in &normalizers_for(&sequence) {
            let mut answers: Vec<String> = spellings
                .iter()
                .map(|(_, input)| normalize(normalizer, input))
                .collect();
            answers.sort();
            answers.dedup();
            changes += 1;
            repeats += usize::from(is_repeat);
            let again = normalize(normalizer, &answers[0]);
            if answers.len() > 1
                || again != answers[0]
                || apply_with(&reference, &sequence, &answers[0]).as_ref() != Some(&altered)
                || (is_repeat && !answers[0].ends_with(']'))
            {
                failures.push(format!(
                    "{sequence} {at}ins{payload} {direction:?}: {answers:?} then {again}"
                ));
            }
        }
    }
    assert!(repeats > 500, "{repeats} of {changes} must be repeats");
    assert!(
        failures.is_empty(),
        "{} of {changes}, such as:\n{}",
        failures.len(),
        failures[..failures.len().min(12)].join("\n")
    );
}
