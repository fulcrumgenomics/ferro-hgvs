//! Preserve #2317's ordinary coding consequences while declining exact stop crossings.
//!
//! #2317 corrected `get_indel_length` and retained legacy annotation arithmetic
//! when a span needs transcript structure. #2311 now returns `sequence_variant`
//! for exact CDS-to-3'UTR spans before consulting that fallback. The four
//! `s_del3` through `s_del6` rows intentionally change from the old frame calls;
//! all other rows retain the consequences from `origin/main` at `2d7797758`.
//!
//! The minus-strand rows retain #2309's 5'-to-3' intervals and transcript-strand
//! bases. Every original input and HGVS string is preserved.

use std::io::Write;
use std::process::Command;

/// Two two-exon coding transcripts on a synthetic chr1: `NM_P.1` on the plus
/// strand (CDS ends at g.2059, so g.2060 is the first 3'UTR base) and `NM_M.1`
/// on the minus strand.
const GFF: &str = "\
##gff-version 3
chr1\tt\tgene\t1000\t2099\t.\t+\t.\tID=gene-P;Name=P;gene_biotype=protein_coding
chr1\tt\tmRNA\t1000\t2099\t.\t+\t.\tID=rna-NM_P.1;Parent=gene-P;Name=NM_P.1;transcript_id=NM_P.1;gene=P
chr1\tt\texon\t1000\t1099\t.\t+\t.\tID=e1;Parent=rna-NM_P.1;transcript_id=NM_P.1
chr1\tt\texon\t2000\t2099\t.\t+\t.\tID=e2;Parent=rna-NM_P.1;transcript_id=NM_P.1
chr1\tt\tCDS\t1010\t1099\t.\t+\t0\tID=c1;Parent=rna-NM_P.1;protein_id=NP_P.1
chr1\tt\tCDS\t2000\t2059\t.\t+\t0\tID=c1;Parent=rna-NM_P.1;protein_id=NP_P.1
chr1\tt\tgene\t5000\t6099\t.\t-\t.\tID=gene-M;Name=M;gene_biotype=protein_coding
chr1\tt\tmRNA\t5000\t6099\t.\t-\t.\tID=rna-NM_M.1;Parent=gene-M;Name=NM_M.1;transcript_id=NM_M.1;gene=M
chr1\tt\texon\t6000\t6099\t.\t-\t.\tID=m1;Parent=rna-NM_M.1;transcript_id=NM_M.1
chr1\tt\texon\t5000\t5099\t.\t-\t.\tID=m2;Parent=rna-NM_M.1;transcript_id=NM_M.1
chr1\tt\tCDS\t6000\t6089\t.\t-\t0\tID=c2;Parent=rna-NM_M.1;protein_id=NP_M.1
chr1\tt\tCDS\t5040\t5099\t.\t-\t0\tID=c2;Parent=rna-NM_M.1;protein_id=NP_M.1
";

/// `(POS, ID, REF, ALT, expected CONSEQUENCE, expected HGVS_C)`.
const ROWS: &[(&str, &str, &str, &str, &str, &str)] = &[
    // Plus strand, exonic: unchanged by #2317 either way.
    (
        "1019",
        "p_del1",
        "AC",
        "A",
        "frameshift_variant",
        "c.11delC",
    ),
    (
        "1019",
        "p_del2",
        "ACG",
        "A",
        "frameshift_variant",
        "c.11_12delCG",
    ),
    (
        "1019",
        "p_del3",
        "ACGT",
        "A",
        "inframe_deletion",
        "c.11_13delCGT",
    ),
    (
        "1019",
        "p_del4",
        "ACGTA",
        "A",
        "frameshift_variant",
        "c.11_14delCGTA",
    ),
    (
        "2057",
        "p_stop_del3",
        "ACGT",
        "A",
        "inframe_deletion",
        "c.149_151delCGT",
    ),
    (
        "2057",
        "p_stop_del4",
        "ACGTA",
        "A",
        "frameshift_variant",
        "c.149_152delCGTA",
    ),
    (
        "2057",
        "p_stop_del5",
        "ACGTAC",
        "A",
        "frameshift_variant",
        "c.149_153delCGTAC",
    ),
    (
        "2055",
        "p_stop_del7",
        "ACGTACGT",
        "A",
        "frameshift_variant",
        "c.147_153delCGTACGT",
    ),
    (
        "1007",
        "p_utr5cds_del4",
        "ACGTA",
        "A",
        "frameshift_variant",
        "c.-2_2delCGTA",
    ),
    (
        "2062",
        "u_del2",
        "ACG",
        "A",
        "3_prime_UTR_variant",
        "c.*1_*2delCG",
    ),
    // CDS -> 3'UTR: the corrected length is `None` here.
    (
        "2060",
        "s_del3",
        "ACGT",
        "A",
        "sequence_variant",
        "c.152_*1delCGT",
    ),
    (
        "2060",
        "s_del4",
        "ACGTA",
        "A",
        "sequence_variant",
        "c.152_*2delCGTA",
    ),
    (
        "2060",
        "s_del5",
        "ACGTAC",
        "A",
        "sequence_variant",
        "c.152_*3delCGTAC",
    ),
    (
        "2059",
        "s_del6",
        "ACGTACG",
        "A",
        "sequence_variant",
        "c.151_*3delCGTACG",
    ),
    // Minus strand, exonic: intervals run 5' to 3' (#2309).
    (
        "6019",
        "m_del1",
        "AC",
        "A",
        "frameshift_variant",
        "c.70delG",
    ),
    (
        "6019",
        "m_del2",
        "ACG",
        "A",
        "frameshift_variant",
        "c.69_70delCG",
    ),
    (
        "6019",
        "m_del3",
        "ACGT",
        "A",
        "inframe_deletion",
        "c.68_70delACG",
    ),
    (
        "6019",
        "m_del4",
        "ACGTA",
        "A",
        "frameshift_variant",
        "c.67_70delTACG",
    ),
    (
        "6019",
        "m_delins",
        "ACGTA",
        "TT",
        "inframe_deletion",
        "c.67_71delinsAA",
    ),
];

#[test]
fn annotate_vcf_coding_consequences_preserve_controls_and_decline_stop_crossings() {
    let dir = tempfile::tempdir().unwrap();
    let gff = dir.path().join("t.gff3");
    std::fs::write(&gff, GFF).unwrap();
    let vcf = dir.path().join("t.vcf");
    let mut f = std::fs::File::create(&vcf).unwrap();
    writeln!(f, "##fileformat=VCFv4.2\n##contig=<ID=chr1>").unwrap();
    writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    for (pos, id, r, a, _, _) in ROWS {
        writeln!(f, "chr1\t{pos}\t{id}\t{r}\t{a}\t.\t.\t.").unwrap();
    }
    drop(f);

    let out = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(["annotate-vcf", "-i"])
        .arg(&vcf)
        .arg("--gff")
        .arg(&gff)
        .args(["-o", "-"])
        .output()
        .expect("run ferro");
    assert!(
        out.status.success(),
        "annotate-vcf failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let mut wrong = Vec::new();
    for (_, id, _, _, consequence, hgvs_c) in ROWS {
        let line = stdout
            .lines()
            .find(|l| l.split('\t').nth(2) == Some(id))
            .unwrap_or_else(|| panic!("{id}: no output line in\n{stdout}"));
        let info = line.split('\t').nth(7).unwrap();
        let want_csq = format!("CONSEQUENCE={consequence};");
        let want_c = format!("):{hgvs_c};");
        if !info.contains(&want_csq) || !info.contains(&want_c) {
            wrong.push(format!(
                "{id}: expected {consequence} / {hgvs_c}, got {info}"
            ));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
