//! Pins the exact `HGVS_C` strings `VcfAnnotator` (the `annotate-vcf` engine)
//! emits over a GFF3 loaded from disk, for the shapes #2289 and #2295 fixed:
//! an insertion names both flanking positions, `REF == ALT` is an identity,
//! and REF/ALT are compared case-insensitively. Substitutions, short
//! deletions, delins and an intronic substitution are pinned alongside them,
//! and so is the `CONSEQUENCE` of a coding deletion.
//!
//! The GFF3 is generated into a temporary directory (the loader writes a
//! sibling `.tdb` cache beside it), so there is no committed fixture. Each
//! shape is pinned on a plus-strand and a minus-strand transcript; on the
//! minus strand the bases are reverse-complemented and ranges run 5' to 3'
//! along the transcript (#2290).

use std::io::Write;

use ferro_hgvs::reference::annotation::{load_annotations, LoaderConfig};
use ferro_hgvs::reference::loader::TranscriptDb;
use ferro_hgvs::reference::transcript::GenomeBuild;
use ferro_hgvs::vcf::{
    percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord, INFO_CONSEQUENCE, INFO_HGVS_C,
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

/// Annotate one single-ALT record and return its `key` INFO value, decoded
/// from the percent-encoded form `annotate-vcf` writes.
fn info(annotator: &VcfAnnotator, key: &str, pos: u64, reference: &str, alt: &str) -> String {
    let vcf = VcfRecord::new(
        CHROM.to_string(),
        pos,
        reference.to_string(),
        vec![alt.to_string()],
    );
    let annotated = annotator.annotate(&vcf).unwrap();
    match annotated.info.get(key) {
        Some(InfoValue::String(s)) => percent_decode_info_value(s),
        other => panic!("{pos} {reference}>{alt}: expected a {key} string, got {other:?}"),
    }
}

/// Annotate one single-ALT record and return its `HGVS_C` INFO value.
fn hgvs_c(annotator: &VcfAnnotator, pos: u64, reference: &str, alt: &str) -> String {
    info(annotator, INFO_HGVS_C, pos, reference, alt)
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
        (1050, "ACG", "A", "NM_000088.3:c.3_4delCG"),
        (1050, "AC", "GT", "NM_000088.3:c.2_3delinsGT"),
        // Intronic: g.1500 is 401 bases past c.51 (g.1099).
        (1500, "A", "G", "NM_000088.3:c.51+401A>G"),
        // The same shapes on the non-coding transcript.
        (5050, "A", "ATG", "NR_000001.1:n.51_52insTG"),
        (5050, "A", "A", "NR_000001.1:n.51A="),
        (5050, "a", "aT", "NR_000001.1:n.51_52insT"),
        (5050, "A", "G", "NR_000001.1:n.51A>G"),
        // Minus strand (#2290): bases reverse-complemented, ranges 5' to 3'.
        // A substitution at c.1 (not `c.1A>G`, which names another variant).
        (13050, "A", "G", "NM_000099.1:c.1T>C"),
        // Insertion between c.1 and c.-1; `TG` reads `CA` (refused before).
        (13050, "A", "ATG", "NM_000099.1:c.-1_1insCA"),
        (12999, "A", "AT", "NM_000099.1:c.51_51+1insA"),
        (13050, "ACG", "ACG", "NM_000099.1:c.-2_1CGT="),
        // Mixed case: g.13051 `C>G` reads `G>C` at c.-1.
        (13050, "AC", "ag", "NM_000099.1:c.-1G>C"),
        // Deletes g.13051-13052 (c.-1, c.-2); `CG` is self-complementary.
        (13050, "ACG", "A", "NM_000099.1:c.-2_-1delCG"),
        (13050, "AC", "GT", "NM_000099.1:c.-1_1delinsAC"),
        // Intronic: g.12500 is 401 bases before c.52 (g.12099).
        (12500, "A", "G", "NM_000099.1:c.52-401T>C"),
        (16050, "A", "ATG", "NR_000099.1:n.49_50insCA"),
        (16050, "A", "A", "NR_000099.1:n.50T="),
        (16050, "a", "aT", "NR_000099.1:n.49_50insA"),
        (16050, "A", "G", "NR_000099.1:n.50T>C"),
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
            "NM_000088.3:c.12_13delAC",
            "frameshift_variant",
        ),
        (
            1059,
            "AACG",
            "A",
            "NM_000088.3:c.12_14delACG",
            "inframe_deletion",
        ),
        // Minus strand: g.13041-13042 are c.10 and c.9, g.13041-13043 c.10
        // .. c.8.
        (
            13040,
            "AAC",
            "A",
            "NM_000099.1:c.9_10delGT",
            "frameshift_variant",
        ),
        (
            13040,
            "AACG",
            "A",
            "NM_000099.1:c.8_10delCGT",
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
            info(&annotator, INFO_CONSEQUENCE, pos, reference, alt),
            expected_consequence,
            "{pos} {reference}>{alt}"
        );
    }
}
