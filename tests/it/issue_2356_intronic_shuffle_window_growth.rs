//! Regression tests for #2356: a variant in an intron longer than
//! `MAX_INTRONIC_SHUFFLE_WINDOW` (64 KiB) normalizes, and its output
//! re-normalizes to itself.
//!
//! Before the fix the intronic paths refused every such variant ("intron span
//! … exceeds intronic shuffle window"), because the capped fetch could not hold
//! both intron edges. So the intronic output of a boundary-spanning
//! normalization (an exon-to-intron insertion that becomes an intronic `dup`)
//! normalized once and then failed when normalized again.
//!
//! Now an intron edge outside the fetch is replaced by the fetch's own,
//! artificial, edge, and the fetch grows until the shuffle rests clear of it;
//! a result near an artificial edge is not returned.
//!
//! The expected outputs apply existing rules, not a new adjudication: the 3'
//! rule (`assets/hgvs-nomenclature/docs/recommendations/general.md:40`), and a
//! duplication only "directly 3'" of its original copy
//! (`assets/hgvs-nomenclature/docs/recommendations/DNA/duplication.md:5`).
//! Where a case could be cut short by the fetch, the expected value is also
//! checked against a normalizer whose first fetch already covers the contig,
//! so no edge is artificial.
//!
//! Fixture geometry. The intron is genomic `1021..=69980` (68,960 bases) on
//! both strands:
//!
//! ```text
//! plus:  exon 1 (n.1-20)  g.1001-1020 | intron | exon 2 (n.21-40) g.69981-70000
//! minus: exon 1 (n.1-20)  g.69981-70000 | intron | exon 2 (n.21-40) g.1001-1020
//! ```
//!
//! The background is `ACGT` repeated, in which a one-base deletion does not
//! move. Each test paints tracts over it. The CDS is `c.1` = `n.1`, so `c.` and
//! `n.` positions coincide. Every growth test asserts that the travel it needs
//! exceeds `NormalizeConfig::default().window_size`, so the first fetch cannot
//! already hold the answer.

use ferro_hgvs::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
use ferro_hgvs::{
    parse_hgvs, FerroError, MockProvider, NormalizeConfig, Normalizer, ShuffleDirection,
};

const CONTIG: &str = "NC_000099.1";

/// The fixture, with each `(first, last, pattern)` tract painted over the
/// background (1-based, inclusive, genomic strand; `pattern` repeats from
/// `first`).
fn normalizer(strand: Strand, tracts: &[(usize, usize, &str)]) -> Normalizer<MockProvider> {
    Normalizer::new(provider(strand, tracts, 20))
}

/// The fixture's provider, with exon 2 `exon2_len` bases long. Exon 2 starts
/// at the intron's end and grows away from it: plus g.69981 onwards, minus
/// g.1020 downwards.
fn provider(strand: Strand, tracts: &[(usize, usize, &str)], exon2_len: u64) -> MockProvider {
    let mut genome = "ACGT".repeat(17_650).into_bytes();
    for &(first, last, pattern) in tracts {
        for (slot, base) in genome[first - 1..last]
            .iter_mut()
            .zip(pattern.bytes().cycle())
        {
            *slot = base;
        }
    }
    let tx_len = 20 + exon2_len;
    let exons = if strand == Strand::Plus {
        vec![
            Exon::with_genomic(1, 1, 20, 1001, 1020),
            Exon::with_genomic(2, 21, tx_len, 69_981, 69_980 + exon2_len),
        ]
    } else {
        vec![
            Exon::with_genomic(1, 1, 20, 69_981, 70_000),
            Exon::with_genomic(2, 21, tx_len, 1021 - exon2_len, 1020),
        ]
    };
    let (tx_g_start, tx_g_end) = if strand == Strand::Plus {
        (1001, 69_980 + exon2_len)
    } else {
        (1021 - exon2_len, 70_000)
    };
    let transcript = Transcript::new(
        "NM_2356.1".to_string(),
        Some("GENE".to_string()),
        strand,
        "ACGT".repeat(tx_len as usize / 4),
        Some(1),
        Some(tx_len),
        exons,
        Some(CONTIG.to_string()),
        Some(tx_g_start),
        Some(tx_g_end),
        GenomeBuild::GRCh38,
        ManeStatus::None,
        None,
        None,
    );
    let mut provider = MockProvider::new();
    provider.add_genomic_sequence(CONTIG, String::from_utf8(genome).unwrap());
    provider.add_transcript(transcript);
    provider
}

/// A normalizer on the same fixture whose first fetch covers the whole contig,
/// so the shuffle never meets an artificial edge: the reference answer for a
/// case the default window could cut short.
fn whole_contig_normalizer(
    strand: Strand,
    tracts: &[(usize, usize, &str)],
    exon2_len: u64,
    config: NormalizeConfig,
) -> Normalizer<MockProvider> {
    let mut config = config;
    config.window_size = 200_000;
    Normalizer::with_config(provider(strand, tracts, exon2_len), config)
}

/// Require that a case needs to travel `travel` bases past the first fetch,
/// so a test of growth does not pass on the first fetch.
fn assert_travel_exceeds_first_fetch(travel: u64) {
    let window = NormalizeConfig::default().window_size;
    assert!(
        travel > window,
        "travel {travel} must exceed the default window_size {window}"
    );
}

fn normalize(normalizer: &Normalizer<MockProvider>, input: &str) -> Result<String, FerroError> {
    normalizer
        .normalize(&parse_hgvs(input).expect("input parses"))
        .map(|out| out.to_string())
}

/// Normalize `input`, require `expected`, and require the output to normalize
/// to itself.
fn assert_fixed_point(normalizer: &Normalizer<MockProvider>, input: &str, expected: &str) {
    let once = normalize(normalizer, input).unwrap_or_else(|e| panic!("{input}: {e}"));
    assert_eq!(once, expected, "{input}");
    let twice = normalize(normalizer, &once).unwrap_or_else(|e| panic!("{once}: {e}"));
    assert_eq!(twice, once, "{input} is not a fixed point");
}

/// The issue's case. An `A` inserted between the last exon base and the first
/// intron base, inside an `A` tract that starts in the exon, is a duplication
/// of the tract's last `A`, which lies in the intron. So an exon-to-intron
/// input becomes an intronic output, normalized on the intronic path.
///
/// Plus strand: the tract is g.1015-1029, so its last base is g.1029 =
/// `c.20+9`. Minus strand: the transcript runs right to left, so the tract is
/// painted as `T` (transcript-view `A`) over g.69972-69986, and its 3' end is
/// g.69972 = `c.20+9`.
#[test]
fn exon_to_intron_insertion_output_renormalizes() {
    for (strand, tract) in [
        (Strand::Plus, (1015, 1029, "A")),
        (Strand::Minus, (69_972, 69_986, "T")),
    ] {
        let normalizer = normalizer(strand, &[tract]);
        for (input, expected) in [
            (
                "NC_000099.1(NM_2356.1):c.20_20+1insA",
                "NC_000099.1(NM_2356.1):c.20+9dup",
            ),
            ("NM_2356.1:n.20_20+1insA", "NM_2356.1:n.20+9dup"),
        ] {
            assert_fixed_point(&normalizer, input, expected);
        }
    }
}

/// A tract longer than the first fetch (the variant ± `window_size`) is
/// followed to its end, on the intronic and the boundary-spanning paths: the
/// fetch grows each time the shuffle reaches its artificial edge. A
/// single-base deletion moves to the tract's 3' end, and an inserted base
/// becomes a duplication of its last base.
///
/// Plus: `A` over g.1015-1499; `c.20+3` is g.1023 and the tract ends at g.1499
/// = `c.20+479` (g.1500 is a background `T`). Minus: `T` over g.69502-69986;
/// `c.20+3` is g.69978 and the tract's 3' end (genomic left) is g.69502 =
/// `c.20+479` (g.69501 is a background `A`).
#[test]
fn a_tract_longer_than_the_first_fetch_is_followed_to_its_end() {
    // c.20+3 to c.20+479.
    assert_travel_exceeds_first_fetch(476);
    for (strand, tract) in [
        (Strand::Plus, (1015, 1499, "A")),
        (Strand::Minus, (69_502, 69_986, "T")),
    ] {
        let normalizer = normalizer(strand, &[tract]);
        for (input, expected) in [
            (
                "NC_000099.1(NM_2356.1):c.20+3del",
                "NC_000099.1(NM_2356.1):c.20+479del",
            ),
            ("NM_2356.1:n.20+3del", "NM_2356.1:n.20+479del"),
            // Boundary-spanning: the inserted `A` duplicates the tract's last
            // base. Before #2356 this path clamped the intron edge into the
            // first fetch and stopped where the fetch ended.
            (
                "NC_000099.1(NM_2356.1):c.20_20+1insA",
                "NC_000099.1(NM_2356.1):c.20+479dup",
            ),
            ("NM_2356.1:n.20_20+1insA", "NM_2356.1:n.20+479dup"),
        ] {
            assert_fixed_point(&normalizer, input, expected);
        }
    }
}

/// Growth stops at a real intron edge: a tract that runs into the acceptor end
/// of the intron, 500 bases from the variant, stops at the intron's last base,
/// `c.21-1`, not at the exon beyond it.
///
/// Plus: `A` over g.69401-69990 (it continues 10 bases into exon 2); `c.21-500`
/// is g.69481 and the intron ends at g.69980 = `c.21-1`. Minus: `T` over
/// g.1011-1600; `c.21-500` is g.1520 and the intron's 3' end is g.1021 =
/// `c.21-1`.
#[test]
fn growth_stops_at_a_real_intron_edge() {
    // c.21-500 to c.21-1.
    assert_travel_exceeds_first_fetch(499);
    for (strand, tract) in [
        (Strand::Plus, (69_401, 69_990, "A")),
        (Strand::Minus, (1011, 1600, "T")),
    ] {
        let normalizer = normalizer(strand, &[tract]);
        for (input, expected) in [
            (
                "NC_000099.1(NM_2356.1):c.21-500del",
                "NC_000099.1(NM_2356.1):c.21-1del",
            ),
            ("NM_2356.1:n.21-500del", "NM_2356.1:n.21-1del"),
        ] {
            assert_fixed_point(&normalizer, input, expected);
        }
    }
}

/// A tract that fills the whole intron cannot be followed within the fetch cap:
/// the shuffle would travel about 69,000 bases. It is refused rather than
/// stopped at the last fetch's edge, which would not be a fixed point, on the
/// intronic and the boundary-spanning paths. Before #2356 the boundary-spanning
/// inputs returned the window-truncated `c.20+101dup`.
#[test]
fn a_tract_past_the_fetch_cap_is_refused() {
    for (strand, base) in [(Strand::Plus, "A"), (Strand::Minus, "T")] {
        let normalizer = normalizer(strand, &[(1021, 69_980, base)]);
        for input in [
            "NC_000099.1(NM_2356.1):c.20+3del",
            "NM_2356.1:n.20+3del",
            "NC_000099.1(NM_2356.1):c.20_20+1insA",
            "NM_2356.1:n.20_20+1insA",
        ] {
            match normalize(&normalizer, input) {
                Err(FerroError::ConversionError { msg }) => {
                    assert!(msg.contains("reached its cap"), "{strand:?} {input}: {msg}")
                }
                other => panic!("{strand:?} {input}: expected a refusal, got {other:?}"),
            }
        }
    }
}

/// Normalize on the default fixture's geometry with `exon2_len`, require
/// `expected`, require it to match the whole-contig normalizer, and require a
/// fixed point.
fn assert_grown_answer(
    strand: Strand,
    tracts: &[(usize, usize, &str)],
    exon2_len: u64,
    config: NormalizeConfig,
    input: &str,
    expected: &str,
) {
    let normalizer = Normalizer::with_config(provider(strand, tracts, exon2_len), config.clone());
    assert_fixed_point(&normalizer, input, expected);
    let reference = whole_contig_normalizer(strand, tracts, exon2_len, config);
    assert_eq!(
        normalize(&reference, input).as_deref(),
        Ok(expected),
        "{strand:?} {input}: differs from the whole-contig answer"
    );
}

/// The transcript-view bases of the background starting at `n.20+first`,
/// running 3', `len` long.
fn intron_bases(strand: Strand, first: u64, len: u64) -> String {
    (0..len)
        .map(|i| {
            let offset = first + i;
            let (g, complement) = if strand == Strand::Plus {
                (1020 + offset, false)
            } else {
                (69_981 - offset, true)
            };
            let base = b"ACGT"[((g - 1) % 4) as usize];
            let base = if complement {
                match base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                }
            } else {
                base
            };
            base as char
        })
        .collect()
}

/// A 150-base insertion that copies the next 149 intron bases and then
/// differs shuffles 149 bases 3', past the first fetch. On the minus strand it
/// came to rest after the window's last base and the flip back to genomic
/// coordinates underflowed (a debug-build panic) before the window could
/// grow. Now it is followed to its rest position, on the intronic and the
/// boundary-spanning paths.
#[test]
fn an_insertion_shuffled_past_the_first_fetch_is_followed() {
    assert_travel_exceeds_first_fetch(149);
    for strand in [Strand::Plus, Strand::Minus] {
        for (site, after) in [(10_000u64, "20+10000_20+10001"), (0, "20_20+1")] {
            let mut payload = intron_bases(strand, site + 1, 150).into_bytes();
            payload[149] = if payload[149] == b'A' { b'C' } else { b'A' };
            let payload = String::from_utf8(payload).unwrap();
            // The rest position: 149 bases 3', and the payload rotated by 149.
            let rotated = format!("{}{}", &payload[149..], &payload[..149]);
            let rest = site + 149;
            for (prefix, out_prefix) in [
                ("NM_2356.1:n.", "NM_2356.1:n."),
                ("NC_000099.1(NM_2356.1):c.", "NC_000099.1(NM_2356.1):c."),
            ] {
                let input = format!("{prefix}{after}ins{payload}");
                let expected = format!("{out_prefix}20+{rest}_20+{}ins{rotated}", rest + 1);
                assert_grown_answer(
                    strand,
                    &[],
                    20,
                    NormalizeConfig::default(),
                    &input,
                    &expected,
                );
            }
        }
    }
}

/// A duplication of 150 intron bases written as an insertion. Its original copy
/// lies 5' of the insertion and outside the first fetch (the variant ± 100), so
/// the window must grow until it holds `|payload|` bases of 5' flank before
/// the insertion can be recognized as a duplication.
#[test]
fn a_duplication_written_as_an_insertion_is_recognized_past_the_first_fetch() {
    assert_travel_exceeds_first_fetch(150);
    for strand in [Strand::Plus, Strand::Minus] {
        let copy = intron_bases(strand, 29_851, 150);
        assert_grown_answer(
            strand,
            &[],
            20,
            NormalizeConfig::default(),
            &format!("NM_2356.1:n.20+30000_20+30001ins{copy}"),
            "NM_2356.1:n.20+29851_20+30000dup",
        );
    }
}

/// A minted repeat counts its tract without regard to the intron bound, so an
/// `A` tract from `c.21-80` through `c.321` (80 intron bases and 301 bases of a
/// 500-base exon 2) is counted to `c.321`. The first fetch ends about 100 bases
/// past the variant, inside the exon; that edge lies past the real intron edge
/// but is still artificial for the repeat, so the window grows. Before, the
/// repeat was cut at the fetch edge (`c.21-80_117A[179]`) and re-normalized to
/// a different count.
#[test]
fn a_repeat_running_into_the_exon_is_counted_to_its_end() {
    // c.21-5 to c.321.
    assert_travel_exceeds_first_fetch(325);
    for (strand, tract) in [
        (Strand::Plus, (69_901, 70_281, "A")),
        (Strand::Minus, (720, 1100, "T")),
    ] {
        for (input, expected) in [
            (
                "NC_000099.1(NM_2356.1):c.21-5_21-4insAA",
                "NC_000099.1(NM_2356.1):c.21-80_321A[383]",
            ),
            ("NM_2356.1:n.21-5_21-4insAA", "NM_2356.1:n.21-80_321A[383]"),
            (
                "NC_000099.1(NM_2356.1):c.21-5_21-3del",
                "NC_000099.1(NM_2356.1):c.21-80_321A[378]",
            ),
            // A single-base deletion is not a repeat and respects the bound.
            (
                "NC_000099.1(NM_2356.1):c.21-5del",
                "NC_000099.1(NM_2356.1):c.21-1del",
            ),
        ] {
            assert_grown_answer(
                strand,
                &[tract],
                500,
                NormalizeConfig::default(),
                input,
                expected,
            );
        }
    }
}

/// A `CAG` tract over the intron's first 700 bases (transcript view). A
/// two-unit insertion mints a repeat counted in whole units, which can stop a
/// unit short of a fetch edge that falls mid-unit (#2036); the window grows
/// until the whole tract is inside it.
#[test]
fn a_trinucleotide_repeat_past_the_first_fetch_is_counted_to_its_end() {
    // n.20+3 to n.20+701.
    assert_travel_exceeds_first_fetch(698);
    for (strand, tract) in [
        (Strand::Plus, (1021, 1720, "CAG")),
        // Reads `CAG` 5' to 3' on the transcript, from g.69980 downwards.
        (Strand::Minus, (69_281, 69_980, "GCT")),
    ] {
        for (input, expected) in [
            (
                "NM_2356.1:n.20+3_20+4insCAGCAG",
                "NM_2356.1:n.20+3_20+701GCA[235]",
            ),
            (
                "NC_000099.1(NM_2356.1):c.20+3_20+4insCAGCAG",
                "NC_000099.1(NM_2356.1):c.20+3_20+701GCA[235]",
            ),
            ("NM_2356.1:n.20+3_20+5del", "NM_2356.1:n.20+699_20+701del"),
            (
                "NM_2356.1:n.20+3_20+4insCAG",
                "NM_2356.1:n.20+699_20+701dup",
            ),
        ] {
            assert_grown_answer(
                strand,
                &[tract],
                20,
                NormalizeConfig::default(),
                input,
                expected,
            );
        }
    }
}

/// In the 5' shuffle direction the walk stops one base inside the window's
/// left edge, so an artificial edge must be recognized one base further in.
/// A deletion in a 1,000-base tract 500 bases from its 5' end reaches the
/// tract's 5' end; before, each pass moved it about `window_size` bases.
#[test]
fn the_five_prime_direction_follows_a_tract_past_the_first_fetch() {
    assert_travel_exceeds_first_fetch(500);
    let five_prime = NormalizeConfig::default().with_direction(ShuffleDirection::FivePrime);
    for (strand, tract, input, expected) in [
        (
            Strand::Plus,
            (30_000, 30_999, "A"),
            "NM_2356.1:n.20+29480del",
            "NM_2356.1:n.20+28980del",
        ),
        (
            Strand::Minus,
            (30_000, 30_999, "T"),
            "NM_2356.1:n.20+39481del",
            "NM_2356.1:n.21-29980del",
        ),
    ] {
        assert_grown_answer(strand, &[tract], 20, five_prime.clone(), input, expected);
    }
}

/// The #670 continuation re-normalizes an exonic edge variant across the
/// boundary through the boundary-spanning path, which grows too: `c.20del` at
/// the start of a 485-base intronic tract moves to the tract's end.
#[test]
fn an_exonic_edge_variant_continues_past_the_first_fetch() {
    assert_travel_exceeds_first_fetch(479);
    for (strand, tract) in [
        (Strand::Plus, (1015, 1499, "A")),
        (Strand::Minus, (69_502, 69_986, "T")),
    ] {
        assert_grown_answer(
            strand,
            &[tract],
            20,
            NormalizeConfig::default(),
            "NC_000099.1(NM_2356.1):c.20del",
            "NC_000099.1(NM_2356.1):c.20+479del",
        );
    }
}

/// The same repeat beside a 980-base intron, which the first fetch holds
/// whole. The intron edge is real, but the fetch still ends inside the exon
/// tract, so the repeat was cut at the fetch edge on `main` too
/// (`c.21-80_117A[179]`, re-normalizing to `A[383]`). It is now counted to its
/// end.
#[test]
fn a_repeat_running_into_the_exon_beside_a_short_intron_is_counted_to_its_end() {
    assert_travel_exceeds_first_fetch(325);
    // Intron g.1021-2000 (plus) / g.1481-2480 (minus); exon 2 is 500 bases.
    for (strand, exons, (tx_g_start, tx_g_end), (first, last, base)) in [
        (
            Strand::Plus,
            vec![
                Exon::with_genomic(1, 1, 20, 1001, 1020),
                Exon::with_genomic(2, 21, 520, 2001, 2500),
            ],
            (1001, 2500),
            (1921, 2301, b'A'),
        ),
        (
            Strand::Minus,
            vec![
                Exon::with_genomic(1, 1, 20, 2481, 2500),
                Exon::with_genomic(2, 21, 520, 981, 1480),
            ],
            (981, 2500),
            (1180, 1560, b'T'),
        ),
    ] {
        let mut genome = "ACGT".repeat(1000).into_bytes();
        genome[first - 1..last].fill(base);
        let transcript = Transcript::new(
            "NM_2356.1".to_string(),
            Some("GENE".to_string()),
            strand,
            "ACGT".repeat(130),
            Some(1),
            Some(520),
            exons,
            Some(CONTIG.to_string()),
            Some(tx_g_start),
            Some(tx_g_end),
            GenomeBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        );
        let mut provider = MockProvider::new();
        provider.add_genomic_sequence(CONTIG, String::from_utf8(genome).unwrap());
        provider.add_transcript(transcript);
        let normalizer = Normalizer::new(provider);
        for (input, expected) in [
            (
                "NC_000099.1(NM_2356.1):c.21-5_21-4insAA",
                "NC_000099.1(NM_2356.1):c.21-80_321A[383]",
            ),
            ("NM_2356.1:n.21-5_21-4insAA", "NM_2356.1:n.21-80_321A[383]"),
            (
                "NC_000099.1(NM_2356.1):c.21-5_21-3del",
                "NC_000099.1(NM_2356.1):c.21-80_321A[378]",
            ),
        ] {
            assert_fixed_point(&normalizer, input, expected);
        }
    }
}
