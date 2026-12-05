//! Pins the exact `HGVS_C` strings `VcfAnnotator` (the `annotate-vcf` engine)
//! emits over a GFF3 loaded from disk, for the shapes #2289, #2295, #2291 and
//! #2293 fixed: an insertion names both flanking positions, `REF == ALT` is an
//! identity, REF/ALT are compared case-insensitively, a range keeps both of its
//! ends (or is refused past the transcript's edge), and a deletion carries no
//! deleted sequence. Substitutions, short deletions, delins and an intronic
//! substitution are pinned alongside them, and so is the `CONSEQUENCE` of a
//! coding deletion, of a deletion from an exon past a canonical splice site,
//! and of one across the stop codon.
//!
//! The GFF3 is generated into a temporary directory (the loader writes a
//! sibling `.tdb` cache beside it), so there is no committed fixture. Each
//! shape is pinned on a plus-strand and a minus-strand transcript; on the
//! minus strand the bases are reverse-complemented and ranges run 5' to 3'
//! along the transcript (#2290).

use std::io::Write;

use ferro_hgvs::error::FerroError;
use ferro_hgvs::reference::annotation::{load_annotations, LoaderConfig};
use ferro_hgvs::reference::loader::TranscriptDb;
use ferro_hgvs::reference::transcript::GenomeBuild;
use ferro_hgvs::vcf::{
    percent_decode_info_value, InfoValue, MultiIsoformAnnotator, VcfAnnotator, VcfRecord,
    VcfToHgvsConverter, INFO_CONSEQUENCE, INFO_HGVS_C,
};

const CHROM: &str = "NC_000001.11";

/// A coding transcript, `NM_000088.3` (exons g.1000-1099, g.2000-2099,
/// g.3000-3099; CDS g.1049-3049, so c.1 is g.1049 and c.51 is g.1099), and a
/// non-coding one, `NR_000001.1` (exons g.5000-5099, g.6000-6099), all on
/// the plus strand; and their minus-strand mirrors: `NM_000099.1` (exons
/// g.13000-13099, g.12000-12099, g.11000-11099 in transcript order; CDS
/// g.11050-13050, so c.1 is g.13050, c.-1 is g.13051 and c.51 is g.13000) and
/// `NR_000099.1` (exons g.16000-16099, g.15000-15099, so n.50 is g.16050).
fn gff3() -> String {
    let rows = [
        "+\tgene\t1000\t3099\t.\tID=gene-CODING;Name=CODING;gene_biotype=protein_coding",
        "+\tmRNA\t1000\t3099\t.\tID=NM_000088.3;Parent=gene-CODING;transcript_id=NM_000088.3",
        "+\texon\t1000\t1099\t.\tID=exon-NM_000088.3-1;Parent=NM_000088.3",
        "+\texon\t2000\t2099\t.\tID=exon-NM_000088.3-2;Parent=NM_000088.3",
        "+\texon\t3000\t3099\t.\tID=exon-NM_000088.3-3;Parent=NM_000088.3",
        "+\tCDS\t1049\t1099\t0\tID=cds-NP_1;Parent=NM_000088.3",
        "+\tCDS\t2000\t2099\t0\tID=cds-NP_1;Parent=NM_000088.3",
        "+\tCDS\t3000\t3049\t2\tID=cds-NP_1;Parent=NM_000088.3",
        "+\tgene\t5000\t6099\t.\tID=gene-NONCODING;Name=NONCODING;gene_biotype=lncRNA",
        "+\tlnc_RNA\t5000\t6099\t.\tID=NR_000001.1;Parent=gene-NONCODING;transcript_id=NR_000001.1",
        "+\texon\t5000\t5099\t.\tID=exon-NR_000001.1-1;Parent=NR_000001.1",
        "+\texon\t6000\t6099\t.\tID=exon-NR_000001.1-2;Parent=NR_000001.1",
        "-\tgene\t11000\t13099\t.\tID=gene-MINUS;Name=MINUS;gene_biotype=protein_coding",
        "-\tmRNA\t11000\t13099\t.\tID=NM_000099.1;Parent=gene-MINUS;transcript_id=NM_000099.1",
        "-\texon\t13000\t13099\t.\tID=exon-NM_000099.1-1;Parent=NM_000099.1",
        "-\texon\t12000\t12099\t.\tID=exon-NM_000099.1-2;Parent=NM_000099.1",
        "-\texon\t11000\t11099\t.\tID=exon-NM_000099.1-3;Parent=NM_000099.1",
        "-\tCDS\t13000\t13050\t0\tID=cds-NP_2;Parent=NM_000099.1",
        "-\tCDS\t12000\t12099\t0\tID=cds-NP_2;Parent=NM_000099.1",
        "-\tCDS\t11050\t11099\t2\tID=cds-NP_2;Parent=NM_000099.1",
        "-\tgene\t15000\t16099\t.\tID=gene-MINUSNC;Name=MINUSNC;gene_biotype=lncRNA",
        "-\tlnc_RNA\t15000\t16099\t.\tID=NR_000099.1;Parent=gene-MINUSNC;transcript_id=NR_000099.1",
        "-\texon\t16000\t16099\t.\tID=exon-NR_000099.1-1;Parent=NR_000099.1",
        "-\texon\t15000\t15099\t.\tID=exon-NR_000099.1-2;Parent=NR_000099.1",
    ];
    let mut out = String::from("##gff-version 3\n");
    for row in rows {
        let (strand, row) = row.split_once('\t').unwrap();
        let (kind, rest) = row.split_once('\t').unwrap();
        let mut fields = rest.splitn(4, '\t');
        let (start, end, phase, attrs) = (
            fields.next().unwrap(),
            fields.next().unwrap(),
            fields.next().unwrap(),
            fields.next().unwrap(),
        );
        out.push_str(&format!(
            "{CHROM}\tRefSeq\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"
        ));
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

/// Annotate one single-ALT record and return its `key` INFO value, if any,
/// decoded from the percent-encoded form `annotate-vcf` writes.
fn try_info(
    annotator: &VcfAnnotator,
    key: &str,
    pos: u64,
    reference: &str,
    alt: &str,
) -> Option<String> {
    let vcf = VcfRecord::new(
        CHROM.to_string(),
        pos,
        reference.to_string(),
        vec![alt.to_string()],
    );
    let annotated = annotator.annotate(&vcf).unwrap();
    match annotated.info.get(key) {
        Some(InfoValue::String(s)) => Some(percent_decode_info_value(s)),
        None => None,
        other => panic!("{pos} {reference}>{alt}: expected a {key} string, got {other:?}"),
    }
}

/// Annotate one single-ALT record and return its `HGVS_C` INFO value.
fn hgvs_c(annotator: &VcfAnnotator, pos: u64, reference: &str, alt: &str) -> String {
    try_info(annotator, INFO_HGVS_C, pos, reference, alt)
        .unwrap_or_else(|| panic!("{pos} {reference}>{alt}: expected an HGVS_C string, got none"))
}

#[test]
fn annotate_vcf_uses_the_shared_edit_builder() {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path());
    let annotator = VcfAnnotator::new(&db);

    let cases = [
        // Insertion: both flanking positions (not `c.3insTG`).
        (1050, "A", "ATG", "NM_000088.3:c.2_3insTG"),
        // Insertion across the exon 1/intron 1 edge: both flanks mapped.
        (1099, "A", "AT", "NM_000088.3:c.51_51+1insT"),
        // REF == ALT: an identity over the REF (not an empty `delins`).
        (1050, "ACG", "ACG", "NM_000088.3:c.2_4ACG="),
        // Mixed case: trimmed case-insensitively (not `c.2_3delinsAG`).
        (1050, "AC", "ag", "NM_000088.3:c.3C>G"),
        (1050, "A", "G", "NM_000088.3:c.2A>G"),
        // A deletion states no deleted bases (not `c.3_4delCG`).
        (1050, "ACG", "A", "NM_000088.3:c.3_4del"),
        (1050, "AC", "GT", "NM_000088.3:c.2_3delinsGT"),
        // Intronic: g.1500 is 401 bases past c.51 (g.1099).
        (1500, "A", "G", "NM_000088.3:c.51+401A>G"),
        // The same shapes on the non-coding transcript.
        (5050, "A", "ATG", "NR_000001.1:n.51_52insTG"),
        (5050, "A", "A", "NR_000001.1:n.51A="),
        (5050, "a", "aT", "NR_000001.1:n.51_52insT"),
        (5050, "A", "G", "NR_000001.1:n.51A>G"),
        (5050, "ACG", "A", "NR_000001.1:n.52_53del"),
        // Minus strand (#2290): bases reverse-complemented, ranges 5' to 3'.
        // A substitution at c.1 (not `c.1A>G`, which names another variant).
        (13050, "A", "G", "NM_000099.1:c.1T>C"),
        // Insertion between c.1 and c.-1; `TG` reads `CA` (refused before).
        (13050, "A", "ATG", "NM_000099.1:c.-1_1insCA"),
        (12999, "A", "AT", "NM_000099.1:c.51_51+1insA"),
        (13050, "ACG", "ACG", "NM_000099.1:c.-2_1CGT="),
        // Mixed case: g.13051 `C>G` reads `G>C` at c.-1.
        (13050, "AC", "ag", "NM_000099.1:c.-1G>C"),
        // Deletes g.13051-13052 (c.-1, c.-2), listed 5' to 3'.
        (13050, "ACG", "A", "NM_000099.1:c.-2_-1del"),
        (13050, "AC", "GT", "NM_000099.1:c.-1_1delinsAC"),
        // Intronic: g.12500 is 401 bases before c.52 (g.12099).
        (12500, "A", "G", "NM_000099.1:c.52-401T>C"),
        (16050, "A", "ATG", "NR_000099.1:n.49_50insCA"),
        (16050, "A", "A", "NR_000099.1:n.50T="),
        (16050, "a", "aT", "NR_000099.1:n.49_50insA"),
        (16050, "A", "G", "NR_000099.1:n.50T>C"),
        // A range crossing an exon/intron edge keeps both ends (#2291), not
        // `c.50del` / `c.51delinsGT`.
        (1097, "AAAAA", "A", "NM_000088.3:c.50_51+2del"),
        (5097, "AAAAA", "A", "NR_000001.1:n.99_100+2del"),
        (1099, "AA", "GT", "NM_000088.3:c.51_51+1delinsGT"),
        // From the intron into the exon (already kept both ends).
        (1995, "AAAAAAAA", "A", "NM_000088.3:c.52-4_54del"),
        // Minus-strand mirrors: g.12098-12101 are c.53 .. c.52-2, and
        // g.12999-13000 are c.51+1, c.51.
        (12097, "AAAAA", "A", "NM_000099.1:c.52-2_53del"),
        (12999, "AA", "GT", "NM_000099.1:c.51_51+1delinsAC"),
        (16098, "AA", "GT", "NR_000099.1:n.1_2delinsAC"),
    ];
    for (pos, reference, alt, expected) in cases {
        assert_eq!(
            hgvs_c(&annotator, pos, reference, alt),
            expected,
            "{pos} {reference}>{alt}"
        );
    }
}

/// The `CONSEQUENCE` of a coding deletion is read from the length of the
/// c. interval, so it depends on the interval running 5' to 3' on a
/// minus-strand transcript (#2290). A 2-base deletion is a frameshift and a
/// 3-base one is in frame, on either strand.
#[test]
fn annotate_vcf_coding_deletion_consequence_on_both_strands() {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path());
    let annotator = VcfAnnotator::new(&db);

    // (VCF POS, REF, ALT, HGVS_C, CONSEQUENCE)
    let cases = [
        // Plus strand: g.1060-1061 are c.12_13, g.1060-1062 c.12_14.
        (
            1059,
            "AAC",
            "A",
            "NM_000088.3:c.12_13del",
            "frameshift_variant",
        ),
        (
            1059,
            "AACG",
            "A",
            "NM_000088.3:c.12_14del",
            "inframe_deletion",
        ),
        // Minus strand: g.13041-13042 are c.10 and c.9, g.13041-13043 c.10
        // .. c.8.
        (
            13040,
            "AAC",
            "A",
            "NM_000099.1:c.9_10del",
            "frameshift_variant",
        ),
        (
            13040,
            "AACG",
            "A",
            "NM_000099.1:c.8_10del",
            "inframe_deletion",
        ),
    ];
    for (pos, reference, alt, expected_hgvs, expected_consequence) in cases {
        assert_eq!(
            hgvs_c(&annotator, pos, reference, alt),
            expected_hgvs,
            "{pos} {reference}>{alt}"
        );
        assert_eq!(
            try_info(&annotator, INFO_CONSEQUENCE, pos, reference, alt).as_deref(),
            Some(expected_consequence),
            "{pos} {reference}>{alt}"
        );
    }
}

#[test]
fn annotate_vcf_whole_intron_deletion() {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path());
    let annotator = VcfAnnotator::new(&db);
    // Intron 1 alone (g.1100-1999), and with its flanking exonic bases
    // (g.1099-2000), which can only be named c.51 and c.52.
    let intron = "A".repeat(901);
    let with_flanks = "A".repeat(903);
    assert_eq!(
        hgvs_c(&annotator, 1099, &intron, "A"),
        "NM_000088.3:c.51+1_52-1del"
    );
    assert_eq!(
        hgvs_c(&annotator, 1098, &with_flanks, "A"),
        "NM_000088.3:c.51_52del"
    );
    // Both remove the donor and acceptor sites, so both are splice-site
    // variants, although `c.51_52del` has no intronic end (its two-base
    // span is not a frameshift).
    for (pos, reference) in [(1099, &intron), (1098, &with_flanks)] {
        assert_eq!(
            try_info(&annotator, INFO_CONSEQUENCE, pos, reference, "A").as_deref(),
            Some("splice_region_variant"),
            "{pos}"
        );
    }
}

#[test]
fn annotate_vcf_range_past_transcript_edge_has_no_hgvs_c() {
    // A transcript reference cannot describe bases beyond its boundaries
    // (`background/numbering.md:44`), so a range running past either end gets
    // no `HGVS_C`, as an SNV outside it does; before #2291 it collapsed onto
    // its one mapped end.
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path());
    let annotator = VcfAnnotator::new(&db);
    for (transcript_id, pos, reference, alt, needle) in [
        // Plus strand: past the 3' end (g.3099) and before the 5' end (g.1000).
        (
            "NM_000088.3",
            3095,
            "AAAAAAAAAA",
            "A",
            "both ends of the deletion",
        ),
        (
            "NM_000088.3",
            995,
            "AAAAAAAAAA",
            "A",
            "both ends of the deletion",
        ),
        ("NM_000088.3", 999, "AA", "GT", "both ends of the delins"),
        // Minus strand: past the 5' end (g.13099) and the 3' end (g.11000).
        (
            "NM_000099.1",
            13095,
            "AAAAAAAAAA",
            "A",
            "both ends of the deletion",
        ),
        (
            "NM_000099.1",
            10995,
            "AAAAAAAAAA",
            "A",
            "both ends of the deletion",
        ),
        // Non-coding.
        (
            "NR_000001.1",
            6095,
            "AAAAAAAAAA",
            "A",
            "both ends of the deletion",
        ),
    ] {
        assert_eq!(
            try_info(&annotator, INFO_HGVS_C, pos, reference, alt),
            None,
            "{pos} {reference}>{alt}"
        );
        // The record overlaps the transcript; it is the converter that refuses.
        let transcript = db.get(transcript_id).unwrap();
        let vcf = VcfRecord::new(
            CHROM.to_string(),
            pos,
            reference.to_string(),
            vec![alt.to_string()],
        );
        match VcfToHgvsConverter::new(transcript).convert(&vcf) {
            Err(FerroError::ConversionError { msg }) => assert!(
                msg.contains(needle) && msg.contains(transcript_id),
                "{pos} {reference}>{alt}: {msg}"
            ),
            other => panic!("{pos} {reference}>{alt}: expected a refusal, got {other:?}"),
        }
        // The annotator selects the transcript and reports the same refusal as
        // that ALT's failure (#2292), so the missing `HGVS_C` is the refusal and
        // not a missed overlap.
        let (_, failures) = MultiIsoformAnnotator::new(&db)
            .annotate_with_failures(&vcf)
            .unwrap();
        assert!(
            failures.iter().any(|f| f.alt_index == 0
                && f.transcript == transcript_id
                && f.error.contains(needle)),
            "{pos} {reference}>{alt}: {failures:?}"
        );
    }
    // A deletion ending on the transcript's last base (g.3096-3099) is annotated.
    assert_eq!(
        hgvs_c(&annotator, 3095, "AAAAA", "A"),
        "NM_000088.3:c.*44_*47del"
    );
}

/// A deletion from an exon deep into the intron removes the +1 base, so its
/// `CONSEQUENCE` and `ANN` are the canonical splice-site call (`HIGH`), not
/// the `intron_variant` the deep offset in its string would give, on either
/// strand.
#[test]
fn annotate_vcf_exon_to_deep_intron_deletion_is_a_splice_site_variant() {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path());
    let plain = VcfAnnotator::new(&db);
    let with_ann = VcfAnnotator::new(&db).use_ann_field(true);
    for (pos, length, expected_hgvs) in [
        // Deletes g.1099-1600: c.51 (exon 1's last base) through c.52-400.
        (1098, 503, "NM_000088.3:c.51_52-400del"),
        // Deletes g.12500-13000: c.51 (g.13000) through c.52-401 (g.12500),
        // over +1 (g.12999).
        (12499, 502, "NM_000099.1:c.51_52-401del"),
    ] {
        let reference = "A".repeat(length);
        assert_eq!(hgvs_c(&plain, pos, &reference, "A"), expected_hgvs);
        assert_eq!(
            try_info(&plain, INFO_CONSEQUENCE, pos, &reference, "A").as_deref(),
            Some("splice_region_variant"),
            "{expected_hgvs}"
        );
        let ann = try_info(&with_ann, ferro_hgvs::vcf::INFO_ANN, pos, &reference, "A")
            .unwrap_or_else(|| panic!("{expected_hgvs}: no ANN"));
        let entry = ann
            .split(',')
            .find(|e| e.contains(expected_hgvs))
            .unwrap_or_else(|| panic!("no {expected_hgvs} entry in {ann}"));
        let fields: Vec<&str> = entry.split('|').collect();
        assert_eq!(fields[1], "splice_region_variant", "{entry}");
        assert_eq!(fields[2], "HIGH", "{entry}");
    }
}

/// `c.*1` counts from the end of the CDS, so a deletion from the stop codon
/// into the 3' UTR has no span `CONSEQUENCE` can read off the c. numbers; it
/// is neither a 3' UTR variant nor given a frame call, on either strand.
#[test]
fn annotate_vcf_deletion_across_the_stop_codon_has_no_frame_call() {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path());
    let annotator = VcfAnnotator::new(&db);
    // The loaded CDS includes the stop codon, so c.204 is g.3052 (plus) and
    // g.11047 (minus), and c.*1 is g.3053 and g.11046.
    for (pos, expected_hgvs) in [
        (3051, "NM_000088.3:c.204_*1del"),
        (11045, "NM_000099.1:c.204_*1del"),
    ] {
        assert_eq!(hgvs_c(&annotator, pos, "AAC", "A"), expected_hgvs);
        assert_eq!(
            try_info(&annotator, INFO_CONSEQUENCE, pos, "AAC", "A").as_deref(),
            Some("sequence_variant"),
            "{pos}"
        );
    }
}
