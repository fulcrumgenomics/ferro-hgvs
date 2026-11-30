//! Pins the exact `HGVS_C` strings `VcfAnnotator` (the `annotate-vcf` engine)
//! emits over a GFF3 loaded from disk, for the shapes #2289 and #2295 fixed:
//! an insertion names both flanking positions, `REF == ALT` is an identity,
//! and REF/ALT are compared case-insensitively.
//!
//! The GFF3 is generated into a temporary directory (the loader writes a
//! sibling `.tdb` cache beside it), so there is no committed fixture. Both
//! transcripts are on the plus strand: insertions and multi-base identities
//! on a minus-strand transcript are refused until #2290 re-orients them.

use std::io::Write;

use ferro_hgvs::reference::annotation::{load_annotations, LoaderConfig};
use ferro_hgvs::reference::loader::TranscriptDb;
use ferro_hgvs::reference::transcript::GenomeBuild;
use ferro_hgvs::vcf::{percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord, INFO_HGVS_C};

const CHROM: &str = "NC_000001.11";

/// A coding transcript, `NM_000088.3` (exons g.1000-1099, g.2000-2099,
/// g.3000-3099; CDS g.1049-3049, so c.1 is g.1049 and c.51 is g.1099), and a
/// non-coding one, `NR_000001.1` (exons g.5000-5099, g.6000-6099).
fn gff3() -> String {
    let rows = [
        "gene\t1000\t3099\t.\tID=gene-CODING;Name=CODING;gene_biotype=protein_coding",
        "mRNA\t1000\t3099\t.\tID=NM_000088.3;Parent=gene-CODING;transcript_id=NM_000088.3",
        "exon\t1000\t1099\t.\tID=exon-NM_000088.3-1;Parent=NM_000088.3",
        "exon\t2000\t2099\t.\tID=exon-NM_000088.3-2;Parent=NM_000088.3",
        "exon\t3000\t3099\t.\tID=exon-NM_000088.3-3;Parent=NM_000088.3",
        "CDS\t1049\t1099\t0\tID=cds-NP_1;Parent=NM_000088.3",
        "CDS\t2000\t2099\t0\tID=cds-NP_1;Parent=NM_000088.3",
        "CDS\t3000\t3049\t2\tID=cds-NP_1;Parent=NM_000088.3",
        "gene\t5000\t6099\t.\tID=gene-NONCODING;Name=NONCODING;gene_biotype=lncRNA",
        "lnc_RNA\t5000\t6099\t.\tID=NR_000001.1;Parent=gene-NONCODING;transcript_id=NR_000001.1",
        "exon\t5000\t5099\t.\tID=exon-NR_000001.1-1;Parent=NR_000001.1",
        "exon\t6000\t6099\t.\tID=exon-NR_000001.1-2;Parent=NR_000001.1",
    ];
    let mut out = String::from("##gff-version 3\n");
    for row in rows {
        let (kind, rest) = row.split_once('\t').unwrap();
        let mut fields = rest.splitn(4, '\t');
        let (start, end, phase, attrs) = (
            fields.next().unwrap(),
            fields.next().unwrap(),
            fields.next().unwrap(),
            fields.next().unwrap(),
        );
        out.push_str(&format!(
            "{CHROM}\tRefSeq\t{kind}\t{start}\t{end}\t.\t+\t{phase}\t{attrs}\n"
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
    assert_eq!(db.len(), 2, "expected both transcripts to load");
    db
}

/// Annotate one single-ALT record and return its `HGVS_C` INFO value,
/// decoded from the percent-encoded form `annotate-vcf` writes.
fn hgvs_c(annotator: &VcfAnnotator, pos: u64, reference: &str, alt: &str) -> String {
    let vcf = VcfRecord::new(
        CHROM.to_string(),
        pos,
        reference.to_string(),
        vec![alt.to_string()],
    );
    let annotated = annotator.annotate(&vcf).unwrap();
    match annotated.info.get(INFO_HGVS_C) {
        Some(InfoValue::String(s)) => percent_decode_info_value(s),
        other => panic!("{pos} {reference}>{alt}: expected an HGVS_C string, got {other:?}"),
    }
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
        // The same shapes on the non-coding transcript.
        (5050, "A", "ATG", "NR_000001.1:n.51_52insTG"),
        (5050, "A", "A", "NR_000001.1:n.51A="),
        (5050, "a", "aT", "NR_000001.1:n.51_52insT"),
    ];
    for (pos, reference, alt, expected) in cases {
        assert_eq!(
            hgvs_c(&annotator, pos, reference, alt),
            expected,
            "{pos} {reference}>{alt}"
        );
    }
}
