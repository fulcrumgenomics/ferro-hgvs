//! Pins the `CONSEQUENCE` term and the `ANN` impact `annotate-vcf` reports for
//! intronic records (#2304). The class comes from the typed intronic offset of
//! the edit, never from the digits of the rendered HGVS string, so `c.10+12`
//! and `c.*1-20` are not canonical sites.
//!
//! The term follows VEP's splice-region definition, which
//! `ferro_hgvs::effect::SpliceRegionBin` holds: a canonical donor or acceptor
//! base is `splice_region_variant`/HIGH, the rest of the intronic splice
//! region is `splice_region_variant`/LOW, and anything farther is
//! `intron_variant`/MODIFIER. The expected values below are VEP's ("within
//! 1-3 bases of the exon or 3-8 bases of the intron", Ensembl's calculated
//! consequences table), written out rather than read from that type, so a
//! change to the ladder fails here.
//!
//! Each case runs on a plus-strand transcript and on its minus-strand mirror
//! (genomic position `MIRROR - g`), on a coding transcript whose 5' UTR and
//! 3' UTR both contain an intron, and on a non-coding one. A range is
//! classified by its end nearest the exon, so the same `c.` range reports the
//! same term on both strands. The GFF3 is generated into a temporary
//! directory, so there is no committed fixture. `HGVS_C` is checked by suffix
//! only, so these tests do not depend on how the reference sequence is written
//! in front of the `c.` (#2302).

use std::io::Write;

use ferro_hgvs::reference::annotation::{load_annotations, LoaderConfig};
use ferro_hgvs::reference::loader::TranscriptDb;
use ferro_hgvs::reference::transcript::GenomeBuild;
use ferro_hgvs::vcf::{
    percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord, INFO_ANN, INFO_CONSEQUENCE,
};

const CHROM: &str = "NC_000001.11";

/// The minus-strand transcripts are the plus-strand ones reflected through
/// this point: plus-strand g.`x` is minus-strand g.`MIRROR - x`, at the same
/// transcript coordinate.
const MIRROR: u64 = 20000;

/// Plus-strand layout, in genomic order.
///
/// Coding `NM_000111.1` has five exons:
///
/// | exon | genomic     | c.             |
/// |------|-------------|----------------|
/// | 1    | 1000-1099   | -100 .. -1     |
/// | 2    | 2000-2009   | 1 .. 10        |
/// | 3    | 3000-3094   | 11 .. 105      |
/// | 4    | 4000-4049   | *1 .. *50      |
/// | 5    | 5000-5099   | *51 .. *150    |
///
/// so intron 1 (g.1100-1999) lies in the 5' UTR, intron 2 (g.2010-2999) in
/// the CDS, intron 3 (g.3095-3999) between the stop codon and c.*1, and
/// intron 4 (g.4050-4999) in the 3' UTR. Non-coding `NR_000111.1` has exons
/// g.7000-7099 (n.1 .. n.100) and g.8000-8099 (n.101 .. n.200).
const PLUS_FEATURES: &[(&str, u64, u64, &str)] = &[
    ("exon", 1000, 1099, "."),
    ("exon", 2000, 2009, "."),
    ("exon", 3000, 3094, "."),
    ("exon", 4000, 4049, "."),
    ("exon", 5000, 5099, "."),
    ("CDS", 2000, 2009, "0"),
    ("CDS", 3000, 3094, "2"),
];
const PLUS_NONCODING_EXONS: &[(u64, u64)] = &[(7000, 7099), (8000, 8099)];

fn gff3() -> String {
    let mut out = String::from("##gff-version 3\n");
    let mut row = |strand: char, kind: &str, start: u64, end: u64, phase: &str, attrs: String| {
        out.push_str(&format!(
            "{CHROM}\tRefSeq\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"
        ));
    };
    for (strand, nm, nr, offset) in [
        ('+', "NM_000111.1", "NR_000111.1", None),
        ('-', "NM_000222.1", "NR_000222.1", Some(MIRROR)),
    ] {
        let place = |s: u64, e: u64| match offset {
            None => (s, e),
            Some(m) => (m - e, m - s),
        };
        let (gs, ge) = place(1000, 5099);
        row(
            strand,
            "gene",
            gs,
            ge,
            ".",
            format!("ID=gene-{nm};Name=G{nm};gene_biotype=protein_coding"),
        );
        row(
            strand,
            "mRNA",
            gs,
            ge,
            ".",
            format!("ID={nm};Parent=gene-{nm};transcript_id={nm}"),
        );
        for (i, &(kind, s, e, phase)) in PLUS_FEATURES.iter().enumerate() {
            let (s, e) = place(s, e);
            row(
                strand,
                kind,
                s,
                e,
                phase,
                format!("ID={kind}-{nm}-{i};Parent={nm}"),
            );
        }
        let (gs, ge) = place(7000, 8099);
        row(
            strand,
            "gene",
            gs,
            ge,
            ".",
            format!("ID=gene-{nr};Name=G{nr};gene_biotype=lncRNA"),
        );
        row(
            strand,
            "lnc_RNA",
            gs,
            ge,
            ".",
            format!("ID={nr};Parent=gene-{nr};transcript_id={nr}"),
        );
        for (i, &(s, e)) in PLUS_NONCODING_EXONS.iter().enumerate() {
            let (s, e) = place(s, e);
            row(
                strand,
                "exon",
                s,
                e,
                ".",
                format!("ID=exon-{nr}-{i};Parent={nr}"),
            );
        }
    }
    out
}

fn load_db(dir: &std::path::Path) -> TranscriptDb {
    let path = dir.join("transcripts.gff3");
    let mut file = std::fs::File::create(&path).unwrap();
    file.write_all(gff3().as_bytes()).unwrap();
    file.flush().unwrap();
    let cfg = LoaderConfig::new().with_genome_build(GenomeBuild::GRCh38);
    let (db, _report) = load_annotations(&path, &cfg).unwrap();
    assert_eq!(db.len(), 4, "expected all four transcripts to load");
    db
}

/// What one record reports: the single `ANN` entry's HGVS, term and impact.
/// `report` checks that the `CONSEQUENCE` INFO value matches the term.
#[derive(Debug)]
struct Reported {
    hgvs: String,
    term: String,
    impact: String,
}

fn report(db: &TranscriptDb, pos: u64, reference: &str, alt: &str) -> Reported {
    let vcf = VcfRecord::new(
        CHROM.to_string(),
        pos,
        reference.to_string(),
        vec![alt.to_string()],
    );
    let info = |annotator: VcfAnnotator, key: &str| match annotator
        .annotate(&vcf)
        .unwrap()
        .info
        .get(key)
    {
        Some(InfoValue::String(s)) => s.clone(),
        other => panic!("{pos} {reference}>{alt}: expected a {key} string, got {other:?}"),
    };
    let ann = info(VcfAnnotator::new(db).use_ann_field(true), INFO_ANN);
    let fields: Vec<&str> = ann.split('|').collect();
    assert!(
        !ann.contains(','),
        "{pos} {reference}>{alt}: expected one ANN entry, got {ann}"
    );
    let consequence = percent_decode_info_value(&info(VcfAnnotator::new(db), INFO_CONSEQUENCE));
    let term = percent_decode_info_value(fields[1]);
    assert_eq!(
        consequence, term,
        "{pos} {reference}>{alt}: CONSEQUENCE and ANN disagree"
    );
    Reported {
        hgvs: percent_decode_info_value(fields[8]),
        term,
        impact: fields[2].to_string(),
    }
}

/// An expected (`CONSEQUENCE` term, `ANN` impact) pair.
type Expected = (&'static str, &'static str);

const SPLICE_SITE: Expected = ("splice_region_variant", "HIGH");
const SPLICE_REGION: Expected = ("splice_region_variant", "LOW");
const INTRON: Expected = ("intron_variant", "MODIFIER");
const UTR5: Expected = ("5_prime_UTR_variant", "MODIFIER");
const UTR3: Expected = ("3_prime_UTR_variant", "MODIFIER");

/// Check a single-base substitution at plus-strand g.`g`, written `A>G`, and
/// at its mirror, which reads `T>C` on the minus-strand transcript.
fn check_snvs(cases: &[(u64, &str, Expected)]) {
    let records: Vec<Record> = cases
        .iter()
        .flat_map(|&(g, location, expected)| {
            [(g, "A>G"), (MIRROR - g, "T>C")].map(|(pos, edit)| {
                (
                    pos,
                    "A".to_string(),
                    "G",
                    format!("{location}{edit}"),
                    expected,
                )
            })
        })
        .collect();
    check_records(&records);
}

/// One VCF record: (POS, REF, ALT, expected `HGVS_C` suffix, expected class).
type Record = (u64, String, &'static str, String, Expected);

/// Annotate each record and check its `HGVS_C` suffix, term and impact,
/// reporting every mismatch at once.
fn check_records(records: &[Record]) {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path());
    let mut failures = Vec::new();
    for (pos, reference, alt, suffix, (term, impact)) in records {
        let got = report(&db, *pos, reference, alt);
        if !got.hgvs.ends_with(suffix.as_str()) || got.term != *term || got.impact != *impact {
            let reference = if reference.len() > 8 {
                format!("{}x{}", &reference[..1], reference.len())
            } else {
                reference.to_string()
            };
            failures.push(format!(
                "g.{pos} {reference}>{alt}: expected …{suffix} {term}/{impact}, got {got:?}"
            ));
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// A deletion of plus-strand g.`first`..=g.`last`, as a VCF record anchored on
/// the base before it, and the same deletion on the minus-strand mirror. Both
/// expect the same `HGVS_C` suffix and class.
fn mirrored_deletion(first: u64, last: u64, suffix: &str, expected: Expected) -> [Record; 2] {
    let reference = "A".repeat((last - first + 2) as usize);
    [
        (
            first - 1,
            reference.clone(),
            "A",
            suffix.to_string(),
            expected,
        ),
        (
            MIRROR - last - 1,
            reference,
            "A",
            suffix.to_string(),
            expected,
        ),
    ]
}

/// The coding transcript's CDS intron (intron 2, c.10 / c.11).
#[test]
fn coding_cds_intron_snvs_are_classified_by_offset() {
    check_snvs(&[
        (2010, ":c.10+1", SPLICE_SITE),
        (2011, ":c.10+2", SPLICE_SITE),
        (2012, ":c.10+3", SPLICE_REGION),
        (2014, ":c.10+5", SPLICE_REGION),
        (2017, ":c.10+8", SPLICE_REGION),
        (2018, ":c.10+9", INTRON),
        // `0+1` / `0+2` in the string, but not canonical.
        (2019, ":c.10+10", INTRON),
        (2021, ":c.10+12", INTRON),
        (2029, ":c.10+20", INTRON),
        (2209, ":c.10+200", INTRON),
        (2999, ":c.11-1", SPLICE_SITE),
        (2998, ":c.11-2", SPLICE_SITE),
        (2997, ":c.11-3", SPLICE_REGION),
        (2992, ":c.11-8", SPLICE_REGION),
        (2991, ":c.11-9", INTRON),
        // `1-1` / `1-2` in the string, but not canonical.
        (2988, ":c.11-12", INTRON),
        (2979, ":c.11-21", INTRON),
        (2900, ":c.11-100", INTRON),
    ]);
}

/// The 5' UTR intron (intron 1, c.-1 / c.1), and an exonic 5' UTR control.
#[test]
fn coding_five_prime_utr_intron_snvs_are_classified_by_offset() {
    check_snvs(&[
        (1100, ":c.-1+1", SPLICE_SITE),
        (1101, ":c.-1+2", SPLICE_SITE),
        (1102, ":c.-1+3", SPLICE_REGION),
        (1107, ":c.-1+8", SPLICE_REGION),
        (1111, ":c.-1+12", INTRON),
        (1219, ":c.-1+120", INTRON),
        (1999, ":c.1-1", SPLICE_SITE),
        (1998, ":c.1-2", SPLICE_SITE),
        (1992, ":c.1-8", SPLICE_REGION),
        (1990, ":c.1-10", INTRON),
        (1979, ":c.1-21", INTRON),
        // `-1` / `-12` with no offset: an exonic 5' UTR base.
        (1099, ":c.-1", UTR5),
        (1088, ":c.-12", UTR5),
    ]);
}

/// The intron after the stop codon (intron 3, c.105 / c.*1) and the 3' UTR
/// intron (intron 4, c.*50 / c.*51), and an exonic 3' UTR control.
#[test]
fn coding_three_prime_utr_intron_snvs_are_classified_by_offset() {
    check_snvs(&[
        (3095, ":c.105+1", SPLICE_SITE),
        (3096, ":c.105+2", SPLICE_SITE),
        (3999, ":c.*1-1", SPLICE_SITE),
        (3998, ":c.*1-2", SPLICE_SITE),
        (3992, ":c.*1-8", SPLICE_REGION),
        (3980, ":c.*1-20", INTRON),
        (4050, ":c.*50+1", SPLICE_SITE),
        (4051, ":c.*50+2", SPLICE_SITE),
        (4054, ":c.*50+5", SPLICE_REGION),
        (4061, ":c.*50+12", INTRON),
        (4999, ":c.*51-1", SPLICE_SITE),
        (4998, ":c.*51-2", SPLICE_SITE),
        (4800, ":c.*51-200", INTRON),
        (4010, ":c.*11", UTR3),
    ]);
}

/// A non-coding transcript's intron is classified on the same ladder as a
/// coding one.
#[test]
fn noncoding_intron_snvs_are_classified_by_offset() {
    check_snvs(&[
        (7100, ":n.100+1", SPLICE_SITE),
        (7101, ":n.100+2", SPLICE_SITE),
        (7104, ":n.100+5", SPLICE_REGION),
        (7111, ":n.100+12", INTRON),
        (7299, ":n.100+200", INTRON),
        (7999, ":n.101-1", SPLICE_SITE),
        (7998, ":n.101-2", SPLICE_SITE),
        (7992, ":n.101-8", SPLICE_REGION),
        (7980, ":n.101-20", INTRON),
    ]);
}

/// Multi-base edits on a non-coding transcript: a deletion from the exon into
/// the intron covers the donor, and a deletion of the whole intron with its
/// two flanking exonic bases removes both sites although neither end is
/// intronic.
#[test]
fn noncoding_multi_base_edits_covering_a_site_are_canonical() {
    let records: Vec<Record> = [
        mirrored_deletion(7098, 7101, ":n.99_100+2del", SPLICE_SITE),
        mirrored_deletion(7099, 8000, ":n.100_101del", SPLICE_SITE),
    ]
    .into_iter()
    .flatten()
    .collect();
    check_records(&records);
}

/// Insertions, an identity and deletions in the CDS intron: the class comes
/// from the bases the edit changes, not from the offsets that appear in the
/// string.
#[test]
fn coding_intron_indels_and_identity_are_classified_by_the_typed_call() {
    // (POS, REF, ALT, HGVS suffix, expected) per strand. On the minus strand,
    // c.10+k is g.(MIRROR - 2009 - k), so an insertion after VCF POS `p`
    // falls between g.p and g.p+1, the farther-from-exon flank first.
    let cases: &[(u64, &'static str, &'static str, &str, Expected)] = &[
        // Inside the donor dinucleotide.
        (2010, "A", "AT", ":c.10+1_10+2insT", SPLICE_SITE),
        (17989, "A", "AT", ":c.10+1_10+2insA", SPLICE_SITE),
        // Between +2 and +3: the GT is intact, in the splice region.
        (2011, "A", "AT", ":c.10+2_10+3insT", SPLICE_REGION),
        (17988, "A", "AT", ":c.10+2_10+3insA", SPLICE_REGION),
        // Between the exon's last base and +1.
        (2009, "A", "AT", ":c.10_10+1insT", SPLICE_REGION),
        (17990, "A", "AT", ":c.10_10+1insA", SPLICE_REGION),
        // Between +7 and +8, inside the region; between +8 and +9, an
        // insertion is classified by its flank farther from the exon.
        (2016, "A", "AT", ":c.10+7_10+8insT", SPLICE_REGION),
        (17983, "A", "AT", ":c.10+7_10+8insA", SPLICE_REGION),
        (2017, "A", "AT", ":c.10+8_10+9insT", INTRON),
        (17982, "A", "AT", ":c.10+8_10+9insA", INTRON),
        // +10/+11: `0+1` in the string.
        (2019, "A", "AT", ":c.10+10_10+11insT", INTRON),
        (17980, "A", "AT", ":c.10+10_10+11insA", INTRON),
        (2018, "AAA", "A", ":c.10+10_10+11del", INTRON),
        (17979, "AAA", "A", ":c.10+10_10+11del", INTRON),
        // Deep: `0+1` in the string.
        (2108, "AAA", "A", ":c.10+100_10+101del", INTRON),
        (17889, "AAA", "A", ":c.10+100_10+101del", INTRON),
        // Covers +2: canonical.
        (2010, "AAA", "A", ":c.10+2_10+3del", SPLICE_SITE),
        (17987, "AAA", "A", ":c.10+2_10+3del", SPLICE_SITE),
        // An identity changes nothing.
        (2010, "A", "A", ":c.10+1A=", INTRON),
        (17990, "A", "A", ":c.10+1T=", INTRON),
    ];
    let records: Vec<Record> = cases
        .iter()
        .map(|&(pos, reference, alt, suffix, expected)| {
            (
                pos,
                reference.to_string(),
                alt,
                suffix.to_string(),
                expected,
            )
        })
        .collect();
    check_records(&records);
}

/// A range covering no canonical base is classified by its end nearest the
/// exon, on both strands: a range that crosses a band edge reports the more
/// severe band whichever end comes first in genomic order. Each range is
/// checked on the plus strand and its minus-strand mirror.
#[test]
fn intronic_ranges_crossing_a_band_edge_are_classified_by_the_end_nearest_the_exon() {
    // c.10+k is plus-strand g.(2009 + k); c.11-k is g.(3000 - k).
    let donor = |k: u64| 2009 + k;
    let acceptor = |k: u64| 3000 - k;
    let records: Vec<Record> = [
        mirrored_deletion(donor(8), donor(9), ":c.10+8_10+9del", SPLICE_REGION),
        mirrored_deletion(donor(9), donor(12), ":c.10+9_10+12del", INTRON),
        mirrored_deletion(donor(5), donor(30), ":c.10+5_10+30del", SPLICE_REGION),
        mirrored_deletion(donor(3), donor(60), ":c.10+3_10+60del", SPLICE_REGION),
        mirrored_deletion(donor(20), donor(22), ":c.10+20_10+22del", INTRON),
        mirrored_deletion(acceptor(9), acceptor(8), ":c.11-9_11-8del", SPLICE_REGION),
        mirrored_deletion(acceptor(12), acceptor(9), ":c.11-12_11-9del", INTRON),
        mirrored_deletion(acceptor(30), acceptor(3), ":c.11-30_11-3del", SPLICE_REGION),
        mirrored_deletion(
            acceptor(100),
            acceptor(5),
            ":c.11-100_11-5del",
            SPLICE_REGION,
        ),
        mirrored_deletion(acceptor(22), acceptor(20), ":c.11-22_11-20del", INTRON),
    ]
    .into_iter()
    .flatten()
    .collect();
    check_records(&records);
}
