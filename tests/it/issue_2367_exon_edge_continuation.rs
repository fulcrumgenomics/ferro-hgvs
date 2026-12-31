//! Regression tests for #2367: on `n.` and `r.`, an edit that adds copies to a
//! tract running from an exon's last bases into the intron gives the
//! description its `dup` or `del` gives, and that description normalizes to
//! itself.
//!
//! Three limits are pinned below: copies that a coding `r.` spells as an `ins`,
//! a tract that runs on into the next exon (#2211), and repeats longer than the
//! normalizer writes out.
//!
//! The junction continuation (#670, #704) ran only for an input written as a
//! `del` or `dup`. A `delins`, `ins` or repeat kept its exon-confined answer,
//! which on a coding `r.` was a `dup` that moved into the intron when
//! normalized again.
//!
//! The outputs apply existing rules: the 3' rule covers tandem repeats
//! (`assets/hgvs-nomenclature/docs/recommendations/general.md:41`), and its
//! exception for exon/exon junctions "does not apply" at an exon/intron one
//! (`assets/hgvs-nomenclature/docs/background/numbering.md:26`).

use ferro_hgvs::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
use ferro_hgvs::sequence::reverse_complement;
use ferro_hgvs::{
    parse_hgvs, FerroError, MockProvider, NormalizeConfig, Normalizer, ShuffleDirection,
};

const CONTIG: &str = "NC_000099.1";
const FLANK: &str = "GTCTGTCTGT";
const STRANDS: [Strand; 2] = [Strand::Plus, Strand::Minus];

/// Exon 1 (n.1-20) ends in `AA` at n.19_20, and intron 1 starts with nine more.
const TRACT: Fixture = Fixture {
    exon1: "ACGTACGTACGTACGTACAA",
    intron1: "AAAAAAAAAGTCTGTCTGTC",
    exon2: "CGTACGTACG",
    third: None,
    cds: None,
};

/// Exons around their introns, in transcript view, with `FLANK` on both sides.
#[derive(Clone, Copy)]
struct Fixture {
    exon1: &'static str,
    intron1: &'static str,
    exon2: &'static str,
    /// The second intron and the third exon.
    third: Option<(&'static str, &'static str)>,
    /// The CDS on the transcript, which gives `r.` its numbering and frame.
    cds: Option<(u64, u64)>,
}

impl Fixture {
    fn provider(&self, strand: Strand, with_genome: bool) -> MockProvider {
        let mut parts = vec![("", self.exon1), (self.intron1, self.exon2)];
        parts.extend(self.third);
        let (mut view, mut transcript) = (FLANK.to_string(), String::new());
        let mut placed = Vec::new();
        for (intron, exon) in parts {
            view.push_str(intron);
            let (tx_first, first) = (transcript.len() as u64 + 1, view.len() as u64 + 1);
            view.push_str(exon);
            transcript.push_str(exon);
            placed.push((tx_first, transcript.len() as u64, first, view.len() as u64));
        }
        view.push_str(FLANK);
        let len = view.len() as u64;
        let exons: Vec<Exon> = placed
            .into_iter()
            .zip(1..)
            .map(|((tx_first, tx_last, first, last), number)| match strand {
                Strand::Minus => {
                    Exon::with_genomic(number, tx_first, tx_last, len + 1 - last, len + 1 - first)
                }
                _ => Exon::with_genomic(number, tx_first, tx_last, first, last),
            })
            .collect();
        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript::new(
            "NM_2367.1".to_string(),
            Some("GENE".to_string()),
            strand,
            transcript,
            self.cds.map(|(start, _)| start),
            self.cds.map(|(_, end)| end),
            exons,
            Some(CONTIG.to_string()),
            Some(FLANK.len() as u64 + 1),
            Some(len - FLANK.len() as u64),
            GenomeBuild::GRCh38,
            ManeStatus::None,
            None,
            None,
        ));
        if with_genome {
            let genome = if strand == Strand::Minus {
                reverse_complement(&view)
            } else {
                view
            };
            provider.add_genomic_sequence(CONTIG, genome);
        }
        provider
    }

    fn normalizer(&self, strand: Strand) -> Normalizer<MockProvider> {
        Normalizer::new(self.provider(strand, true))
    }
}

/// `body` (such as `20delinsAAA`) on the `axis`: `r.` is written in lower case.
fn description(axis: char, body: &str) -> String {
    if axis == 'r' {
        let bases = body.replace('T', "u");
        format!("NM_2367.1:r.{}", bases.to_lowercase())
    } else {
        format!("NM_2367.1:{axis}.{body}")
    }
}

fn normalize(normalizer: &Normalizer<MockProvider>, input: &str) -> String {
    let variant = parse_hgvs(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    normalizer
        .normalize(&variant)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .to_string()
}

/// On both strands and on `n.` and `r.`, every body in `inputs` gives
/// `expected`, which normalizes to itself.
fn assert_converge(fixture: Fixture, inputs: &[&str], expected: &str) {
    assert_converge_on(&['n', 'r'], fixture, inputs, expected);
}

/// [`assert_converge`] on the given axes only.
fn assert_converge_on(axes: &[char], fixture: Fixture, inputs: &[&str], expected: &str) {
    for strand in STRANDS {
        let normalizer = fixture.normalizer(strand);
        for &axis in axes {
            let expected = description(axis, expected);
            for body in inputs {
                let input = description(axis, body);
                assert_eq!(
                    normalize(&normalizer, &input),
                    expected,
                    "{strand:?} {input}"
                );
            }
            assert_eq!(normalize(&normalizer, &expected), expected, "{strand:?}");
        }
    }
}

/// The issue's case: `AA` added to the 11-base tract, and the same with one
/// base added or removed, in every spelling. The `dup`/`del` comes first.
#[test]
fn every_spelling_continues_into_the_intron_as_the_dup_or_del_does() {
    for cds in [None, Some((1, 30))] {
        let fixture = Fixture { cds, ..TRACT };
        assert_converge(
            fixture,
            &[
                "19_20dup",
                "20delinsAAA",
                "19_20delinsAAAA",
                "18_20delinsCAAAA",
                "18_19insAA",
                "19_20insAA",
                "19_20A[4]",
                "20A[4]",
            ],
            "19_20+9A[13]",
        );
        assert_converge(
            fixture,
            &["20dup", "20delinsAA", "19_20insA", "19_20A[3]", "20A[3]"],
            "20+9dup",
        );
        assert_converge(
            fixture,
            &["20del", "19_20delinsA", "18_20delinsCA", "19_20A[1]"],
            "20+9del",
        );
    }
}

/// The same for a `T` tract, which `r.` writes as `u`.
#[test]
fn an_rna_u_tract_continues_into_the_intron() {
    let fixture = Fixture {
        exon1: "ACGTACGTACGTACGTACTT",
        intron1: "TTTGTCTGTCTGTC",
        exon2: "CGTACGTACG",
        third: None,
        cds: None,
    };
    assert_converge(
        fixture,
        &["19_20dup", "20delinsTTT", "19_20insTT", "19_20T[4]"],
        "19_20+3T[7]",
    );
}

/// A multi-base unit continues too, and stops at the last whole copy.
#[test]
fn a_dinucleotide_tract_continues_into_the_intron() {
    let fixture = Fixture {
        exon1: "ACGTACGTACGTACGTGCAC",
        intron1: "ACACGTCTGTCTGTC",
        exon2: "GGTACGTACG",
        third: None,
        cds: None,
    };
    assert_converge(
        fixture,
        &["19_20dup", "20delinsCAC", "19_20AC[2]"],
        "20+3_20+4dup",
    );
    assert_converge(fixture, &["20delinsCACAC", "19_20AC[3]"], "19_20+4AC[5]");
}

/// `r.` counts from the CDS start, in the CDS and in the 5'UTR.
#[test]
fn r_numbering_is_kept_when_the_cds_starts_inside_the_transcript() {
    let in_cds = Fixture {
        cds: Some((4, 27)),
        ..TRACT
    };
    assert_converge_on(&['r'], in_cds, &["16_17dup", "17delinsAAA"], "16_17+9A[13]");
    assert_converge_on(&['r'], in_cds, &["17dup", "17delinsAA"], "17+9dup");
    let in_utr = Fixture {
        cds: Some((22, 27)),
        ..TRACT
    };
    assert_converge_on(&['r'], in_utr, &["-3_-2dup", "-2delinsAAA"], "-3_-2+9A[13]");
    let at_cds_end = Fixture {
        cds: Some((3, 20)),
        ..TRACT
    };
    assert_converge_on(
        &['r'],
        at_cds_end,
        &["17_18dup", "18delinsAAA"],
        "17_18+9A[13]",
    );
}

/// An edit written in exon 2 whose result rests on exon 1's last base continues
/// from there.
#[test]
fn an_edit_written_in_the_next_exon_continues_from_its_result() {
    assert_converge(TRACT, &["20dup", "21delinsAC", "21_22delinsACG"], "20+9dup");
    assert_converge(TRACT, &["19_20dup", "21delinsAAC"], "19_20+9A[13]");
}

/// So does an edit written in exon 1 whose result rests on exon 2's last base.
#[test]
fn an_edit_written_in_the_previous_exon_continues_from_its_result() {
    let copy_of_exon_2 = Fixture {
        exon1: "ACGTACGTACGTACGTACCA",
        intron1: "GTAAGTCTGTCTGTC",
        exon2: "GATCCATCAG",
        third: Some(("GTAAGTCTGTCTGTC", "CGTACGTACG")),
        cds: None,
    };
    assert_converge(
        copy_of_exon_2,
        &["30del", "20_30delinsAGATCCATCA"],
        "30+1del",
    );
    assert_converge(
        copy_of_exon_2,
        &["21_30dup", "20_21insGATCCATCAG"],
        "22_30+1dup",
    );
}

/// On a coding `r.`, a `delins` in the CDS whose result rests on a CDS bound or
/// before the CDS is restored to its input (#1207). It is not continued from that
/// result when an intron lies between the two. The `dup` of the previous exon's
/// bases is another change, and continues.
#[test]
fn a_delins_restored_at_a_cds_bound_is_not_moved_to_another_exon() {
    let fixture = Fixture {
        exon1: "ACGTACGTACGTACGTACCA",
        intron1: "AAGTCTGTCTGTC",
        exon2: "GCGTACGTACG",
        third: None,
        cds: Some((21, 31)),
    };
    assert_converge_on(&['r', 'c'], fixture, &["1delinsAG"], "1delinsAG");
    assert_converge_on(&['r'], fixture, &["-1dup", "-1delinsAA"], "-1+2dup");
    let cds_starts_in_exon_1 = Fixture {
        cds: Some((20, 31)),
        ..fixture
    };
    assert_converge_on(&['r'], cds_starts_in_exon_1, &["2delinsAG"], "2delinsAG");
    assert_converge_on(
        &['r'],
        cds_starts_in_exon_1,
        &["1dup", "1delinsAA"],
        "1+2dup",
    );
    // The members leave one `G` of exon 2's two and change exon 1's `A`. Merged,
    // they read as the deletion of that `A`.
    let cds_starts_in_one_base = Fixture {
        exon1: "A",
        exon2: "GGTACGTACG",
        cds: Some((1, 11)),
        ..fixture
    };
    for body in ["1_3delinsGG", "[1A>G;3del]"] {
        assert_converge_on(&['r'], cds_starts_in_one_base, &[body], "1_3delinsGG");
    }
    let cds_ends_with_exon_2 = Fixture {
        exon1: "ACGTACGTACGTACGTACGC",
        intron1: "CCGTCTGTCTGTC",
        exon2: "CC",
        third: Some(("CGTCTGTC", "GTACG")),
        cds: Some((1, 22)),
    };
    assert_converge_on(
        &['r'],
        cds_ends_with_exon_2,
        &["20dup", "20delinsCC"],
        "20+2dup",
    );
}

/// Exon 2 is a copy of exon 1's last bases, so on the transcript the change also
/// reads as one of exon 2. On `n.` the exon junction rule pulls that back to exon
/// 1 (#1621), so it continues into intron 1 and not into intron 2.
#[test]
fn a_result_the_junction_rule_pulls_back_continues_from_the_previous_exon() {
    let fixture = Fixture {
        exon1: "ACGTACGTACGTACGTAGAC",
        intron1: "AAGTCTGTCTGTC",
        exon2: "AC",
        third: Some(("ACGTCTGTCTGTC", "GGTACGTACG")),
        cds: None,
    };
    assert_converge_on(
        &['n'],
        fixture,
        &[
            "19_20dup",
            "18delinsGAC",
            "18_19insAC",
            "19_20insCA",
            "22_23insAC",
        ],
        "20_20+1dup",
    );
    assert_converge_on(&['n'], fixture, &["19_20del", "18_20delinsG"], "20_20+1del");
}

/// The inserted copy also reads as a `dup` of the transcript's last bases. No
/// intron follows those, so the change continues from where it was written.
#[test]
fn a_result_at_the_end_of_the_transcript_continues_from_the_input() {
    let fixture = Fixture {
        exon1: "CGTGA",
        intron1: "AAGTCTGTC",
        exon2: "AAAA",
        third: Some(("AAAGTCTGTC", "CGTACG")),
        cds: None,
    };
    assert_converge(fixture, &["8_9insACGT"], "9_9+1insCGTA");
}

/// A tract that fills exon 2 from exon 1 keeps its count over the junction, and
/// is not continued from a span that crosses it.
#[test]
fn a_tract_that_starts_in_the_previous_exon_is_not_continued() {
    let fixture = Fixture {
        exon1: "ACGTACGTACGTACGTACCA",
        intron1: "GTAAGTCTGTCTGTC",
        exon2: "AA",
        third: Some(("AAAGTCTGTCTGTC", "CGTACGTACG")),
        cds: None,
    };
    assert_converge(fixture, &["22delinsAAA", "21_22A[4]"], "20_22A[5]");
}

/// In a cis allele the continuation would carry a member past its sibling, where
/// the passes that keep the two apart no longer see it, and change the variant.
/// A member with a sibling therefore stays in the exon.
#[test]
fn a_cis_member_is_not_carried_past_its_sibling() {
    assert_converge(TRACT, &["[18_19insA;20A>G]"], "20_21insG");
    assert_converge(TRACT, &["[18_19insAA;20A>G]"], "20_21insAG");
    let ca = Fixture {
        exon1: "GCGTCGCACAC",
        intron1: "ACACGTCCGTCCGG",
        exon2: "GCGTACGTCG",
        third: None,
        cds: None,
    };
    assert_converge(ca, &["[7_8CA[2];9C>A]"], "10A[3]");
    assert_converge(ca, &["[6_7insCA;8A>C]"], "9C[3]");
    assert_converge_on(&['r'], ca, &["[7_8CA[2];9C>G]"], "10_11insGA");
}

/// Members on different molecules have no sibling to cross, and neither has an
/// allele that merges into one change.
#[test]
fn a_member_without_a_cis_sibling_continues() {
    assert_converge(TRACT, &["[18_19insA];[5A>G]"], "[20+9dup];[5A>G]");
    assert_converge(TRACT, &["[18_19insA;19_20insA]"], "19_20+9A[13]");
}

/// In the CDS the codon-frame rule spells three added copies as an `ins`, which
/// is not continued; `n.` has no such rule. `c.` keeps the same `ins`.
#[test]
fn copies_a_coding_r_spells_as_an_insertion_stay_in_the_exon() {
    let fixture = Fixture {
        cds: Some((1, 30)),
        ..TRACT
    };
    let inputs = ["20delinsAAAA", "19_20insAAA", "19_20A[5]"];
    assert_converge_on(&['r', 'c'], fixture, &inputs, "20_21insAAA");
    assert_converge_on(&['n'], fixture, &inputs, "19_20+9A[14]");
}

/// With one tract base in the exon, the result on the transcript is a
/// one-position repeat (`n.20A[3]`). Read on the genome as an anchor, its three
/// copies would be counted against the ten-base genomic tract and seven bases
/// lost; two copies are added instead.
#[test]
fn a_one_position_repeat_keeps_the_copies_it_adds() {
    let fixture = Fixture {
        exon1: "ACGTACGTACGTACGTACCA",
        ..TRACT
    };
    assert_converge(fixture, &["20delinsAAA", "20A[3]"], "20_20+9A[12]");
}

/// A repeat is spelled out to be continued, so a long one is checked too. One
/// too long to spell out stays as written.
#[test]
fn a_long_repeat_continues_into_the_intron() {
    assert_converge(TRACT, &["19_20A[1000000]"], "19_20+9A[1000009]");
    let too_long = format!("19_20A[{}]", u64::MAX);
    assert_converge(TRACT, &[&too_long], &too_long);
}

/// A repeat that states the transcript's own copy number changes nothing, so it
/// is left as written, including when it names the tract by one position.
#[test]
fn an_unchanged_repeat_is_left_alone() {
    for body in ["19_20A[2]", "20A[2]"] {
        assert_converge(TRACT, &[body], body);
    }
}

/// The same holds when the tract runs over an exon/exon junction, and the
/// position named is the only tract base in its exon. With or without a genome,
/// the copy number stated is the transcript's, and a count that differs from it
/// is measured against the transcript too.
#[test]
fn an_unchanged_repeat_over_an_exon_junction_is_left_alone() {
    let into_the_next = Fixture {
        exon1: "GTCTTGCA",
        intron1: "AAGTGTCTTG",
        exon2: "AA",
        third: Some(("AAGTGTCC", "GTCTGTCT")),
        cds: None,
    };
    let from_the_previous = Fixture {
        exon2: "A",
        ..into_the_next
    };
    let over_two_junctions = Fixture {
        exon1: "GTCTTGAA",
        exon2: "A",
        third: Some(("AAGTGTCC", "ACTGTCTG")),
        ..into_the_next
    };
    for (fixture, unchanged) in [
        (into_the_next, &["8A[3]", "9A[3]", "10A[3]", "8_10A[3]"][..]),
        (from_the_previous, &["8A[2]", "9A[2]", "8_9A[2]"]),
        (over_two_junctions, &["8A[4]", "9A[4]", "10A[4]"]),
    ] {
        for cds in [None, Some((1, 17))] {
            let fixture = Fixture { cds, ..fixture };
            for body in unchanged {
                assert_converge(fixture, &[body], body);
                for strand in STRANDS {
                    let strict = Normalizer::with_config(
                        fixture.provider(strand, false),
                        NormalizeConfig::strict(),
                    );
                    for axis in ['n', 'r'] {
                        let input = description(axis, body);
                        assert_eq!(normalize(&strict, &input), input, "{strand:?}, no genome");
                    }
                }
            }
        }
    }
    assert_converge(into_the_next, &["8A[4]"], "10+2dup");
    assert_converge(into_the_next, &["8A[2]"], "10+2del");
}

/// A tract that ends with the exon keeps its exon-confined answer.
#[test]
fn a_tract_that_stops_at_the_exon_edge_stays_in_the_exon() {
    let fixture = Fixture {
        intron1: "GTCTGTCTGTC",
        ..TRACT
    };
    assert_converge(
        fixture,
        &["19_20dup", "20delinsAAA", "19_20insAA", "19_20A[4]"],
        "19_20A[4]",
    );
    assert_converge(fixture, &["20dup", "20delinsAA"], "20dup");
    assert_converge(fixture, &["20del", "19_20delinsA"], "20del");
}

/// An edit on the exon edge that adds no copy of the tract is not moved.
#[test]
fn a_delins_that_is_not_a_tandem_change_stays_in_the_exon() {
    assert_converge(TRACT, &["20delinsGG"], "20delinsGG");
}

/// The last exon has no intron to continue into, even when the genome carries
/// the tract on past it. An insertion there also saturates at the transcript's
/// end, which #1202 rewrites as a `delins`.
#[test]
fn an_edit_at_the_end_of_the_last_exon_stays_in_the_exon() {
    let fixture = Fixture {
        exon2: "CGTACGTAGG",
        ..TRACT
    };
    assert_converge(fixture, &["29_30dup", "30delinsGGG"], "29_30G[4]");
    assert_converge(fixture, &["30delinsGT"], "30delinsGT");
}

/// When exon 2 starts with the tract's base, a repeat is counted across the
/// exon/exon junction, for the `dup` and the `delins` alike. For one copy `n.`
/// converges and `r.` does not: `r.` has no rule for that junction yet (#2211).
#[test]
fn a_tract_that_runs_on_into_the_next_exon_is_unchanged() {
    let fixture = Fixture {
        exon2: "ACGTACGTAC",
        ..TRACT
    };
    assert_converge(fixture, &["19_20dup", "20delinsAAA"], "19_21A[5]");
    assert_converge_on(&['n'], fixture, &["20dup", "20delinsAA"], "20+9dup");
    assert_converge_on(&['n'], fixture, &["20del", "19_20delinsA"], "20+9del");
    assert_converge_on(&['r'], fixture, &["20dup"], "20+9dup");
    assert_converge_on(&['r'], fixture, &["20delinsAA"], "21dup");
}

/// The 5' shuffle direction never leaves the exon.
#[test]
fn the_five_prime_direction_stays_in_the_exon() {
    let config = NormalizeConfig::default().with_direction(ShuffleDirection::FivePrime);
    for strand in STRANDS {
        let normalizer = Normalizer::with_config(TRACT.provider(strand, true), config.clone());
        for axis in ['n', 'r'] {
            for (body, expected) in [
                ("20delinsAAA", "19_20A[4]"),
                ("20delinsAA", "19dup"),
                ("19_20delinsA", "19del"),
            ] {
                assert_eq!(
                    normalize(&normalizer, &description(axis, body)),
                    description(axis, expected),
                    "{strand:?} {axis}. {body}"
                );
            }
        }
    }
}

/// Without genomic data the exon-confined answer stands and is marked degraded,
/// as it is for the equivalent `dup`, so strict mode refuses it. An edit that
/// could not have continued is not marked.
#[test]
fn without_a_genome_the_exon_confined_answer_is_marked_degraded() {
    for strand in STRANDS {
        let normalizer =
            Normalizer::with_config(TRACT.provider(strand, false), NormalizeConfig::lenient());
        let strict =
            Normalizer::with_config(TRACT.provider(strand, false), NormalizeConfig::strict());
        for axis in ['n', 'r'] {
            for (body, expected, degraded) in [
                ("19_20dup", "19_20A[4]", true),
                ("20delinsAAA", "19_20A[4]", true),
                ("20delinsAA", "20dup", true),
                ("20delinsGG", "20delinsGG", false),
            ] {
                let input = description(axis, body);
                let output = normalizer
                    .normalize_with_diagnostics(&parse_hgvs(&input).unwrap())
                    .unwrap();
                assert_eq!(output.result.to_string(), description(axis, expected));
                assert_eq!(
                    output
                        .warnings
                        .iter()
                        .any(|w| w.code() == "REDUCED_CAPABILITY_NO_GENOME"),
                    degraded,
                    "{strand:?} {input}: {:?}",
                    output.warnings
                );
                let refused = matches!(
                    strict.normalize(&parse_hgvs(&input).unwrap()),
                    Err(FerroError::ReducedReferenceCapability { .. })
                );
                assert_eq!(refused, degraded, "{strand:?} {input}, strict");
            }
        }
    }
}
