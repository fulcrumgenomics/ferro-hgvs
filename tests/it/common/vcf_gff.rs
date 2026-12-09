//! A GFF3 transcript database written to a temporary directory from compact
//! rows, and the `annotate-vcf` INFO values `VcfAnnotator` writes for one
//! record against it. Shared by the VCF annotation suites so each keeps only
//! its own transcript rows.

use std::io::Write;
use std::path::{Path, PathBuf};

use ferro_hgvs::reference::annotation::{load_annotations, LoaderConfig};
use ferro_hgvs::reference::loader::TranscriptDb;
use ferro_hgvs::reference::transcript::GenomeBuild;
use ferro_hgvs::vcf::{percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord};

/// Rows for [`load_db`], shared by the shared-edit-builder and #2302 suites.
/// A coding transcript, `NM_000088.3` (exons g.1000-1099, g.2000-2099,
/// g.3000-3099; CDS g.1049-3049, so c.1 is g.1049 and c.51 is g.1099), and a
/// non-coding one, `NR_000001.1` (exons g.5000-5099, g.6000-6099), all on
/// the plus strand; and their minus-strand mirrors: `NM_000099.1` (exons
/// g.13000-13099, g.12000-12099, g.11000-11099 in transcript order; CDS
/// g.11050-13050, so c.1 is g.13050, c.-1 is g.13051 and c.51 is g.13000) and
/// `NR_000099.1` (exons g.16000-16099, g.15000-15099, so n.50 is g.16050).
pub const FOUR_TRANSCRIPT_ROWS: &[&str] = &[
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

/// A GFF3 document with every row on `seqid`. Each row is
/// `strand\tkind\tstart\tend\tphase\tattributes`; the source column is
/// `RefSeq` and the score `.`.
fn gff3(seqid: &str, rows: &[&str]) -> String {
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
            "{seqid}\tRefSeq\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"
        ));
    }
    out
}

/// Write `rows` on `seqid` as `transcripts.gff3` in `dir` and return its path.
pub fn write_gff3(dir: &Path, seqid: &str, rows: &[&str]) -> PathBuf {
    let path = dir.join("transcripts.gff3");
    let mut file = std::fs::File::create(&path).unwrap();
    file.write_all(gff3(seqid, rows).as_bytes()).unwrap();
    file.flush().unwrap();
    path
}

/// Load `rows` on `seqid` as `build` from a GFF3 written into `dir` (the
/// loader writes a sibling `.tdb` cache beside it, so `dir` should be a fresh
/// temporary directory), and require exactly `transcripts` transcripts.
pub fn load_db(
    dir: &Path,
    seqid: &str,
    rows: &[&str],
    build: GenomeBuild,
    transcripts: usize,
) -> TranscriptDb {
    let path = write_gff3(dir, seqid, rows);
    let cfg = LoaderConfig::new().with_genome_build(build);
    let (db, _report) = load_annotations(&path, &cfg).unwrap();
    assert_eq!(db.len(), transcripts, "expected {transcripts} transcripts");
    db
}

/// A single-ALT record on `chrom`.
pub fn record(chrom: &str, pos: u64, reference: &str, alt: &str) -> VcfRecord {
    VcfRecord::new(
        chrom.to_string(),
        pos,
        reference.to_string(),
        vec![alt.to_string()],
    )
}

/// Annotate `vcf` and return its `key` INFO value, if any, decoded from the
/// percent-encoded form `annotate-vcf` writes.
pub fn try_info(annotator: &VcfAnnotator, vcf: &VcfRecord, key: &str) -> Option<String> {
    let annotated = annotator.annotate(vcf).unwrap();
    match annotated.info.get(key) {
        Some(InfoValue::String(s)) => Some(percent_decode_info_value(s)),
        None => None,
        other => panic!(
            "{} {} {}>{:?}: expected a {key} string, got {other:?}",
            vcf.chrom, vcf.pos, vcf.reference, vcf.alternate
        ),
    }
}

/// [`try_info`], requiring the value to be present.
pub fn info(annotator: &VcfAnnotator, vcf: &VcfRecord, key: &str) -> String {
    try_info(annotator, vcf, key).unwrap_or_else(|| {
        panic!(
            "{} {} {}>{:?}: expected a {key} string, got none",
            vcf.chrom, vcf.pos, vcf.reference, vcf.alternate
        )
    })
}
