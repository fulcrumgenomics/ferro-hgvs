//! Cross-format consistency invariant: GFF3 and GTF representations of the
//! same biological annotation should produce equivalent Transcript objects.

use ferro_hgvs::reference::annotation::{load_annotations, LoaderConfig};
use ferro_hgvs::reference::transcript::Transcript;
use std::io::Write;
use tempfile::NamedTempFile;

fn assert_transcripts_equivalent(a: &Transcript, b: &Transcript) {
    assert_eq!(a.id, b.id, "id mismatch");
    assert_eq!(a.strand, b.strand, "strand mismatch");
    assert_eq!(a.chromosome, b.chromosome, "chromosome mismatch");
    assert_eq!(a.genomic_start, b.genomic_start, "genomic_start mismatch");
    assert_eq!(a.genomic_end, b.genomic_end, "genomic_end mismatch");
    assert_eq!(a.cds_start, b.cds_start, "cds_start mismatch");
    assert_eq!(a.cds_end, b.cds_end, "cds_end mismatch");
    assert_eq!(a.exons.len(), b.exons.len(), "exon count mismatch");
    for (i, (ea, eb)) in a.exons.iter().zip(&b.exons).enumerate() {
        assert_eq!(
            ea.genomic_start, eb.genomic_start,
            "exon {} genomic_start",
            i
        );
        assert_eq!(ea.genomic_end, eb.genomic_end, "exon {} genomic_end", i);
        assert_eq!(ea.start, eb.start, "exon {} tx start", i);
        assert_eq!(ea.end, eb.end, "exon {} tx end", i);
    }
}

use super::common::write_with_suffix;

/// A two-exon plus-strand coding transcript, `NM_000001.1`, as GFF3 and GTF.
/// Exon 1 is g.100-300 and exon 2 g.500-800; the CDS is g.150-300 and
/// g.500-650, so g.150 is c.1, g.300 is c.151, g.301 is c.151+1, g.650 is the
/// last coding base (c.302) and g.651 is c.*1.
fn two_exon_coding_transcript_files() -> (NamedTempFile, NamedTempFile) {
    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t100\t800\t.\t+\t.\tID=g1\n\
         chr1\t.\tmRNA\t100\t800\t.\t+\t.\tID=NM_000001.1;Parent=g1\n\
         chr1\t.\texon\t100\t300\t.\t+\t.\tParent=NM_000001.1\n\
         chr1\t.\texon\t500\t800\t.\t+\t.\tParent=NM_000001.1\n\
         chr1\t.\tCDS\t150\t300\t.\t+\t0\tParent=NM_000001.1\n\
         chr1\t.\tCDS\t500\t650\t.\t+\t0\tParent=NM_000001.1\n\
         chr1\t.\tstop_codon\t648\t650\t.\t+\t0\tParent=NM_000001.1\n",
    );
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\ttranscript\t100\t800\t.\t+\t.\tgene_id \"g1\"; transcript_id \"NM_000001.1\";\n\
         chr1\tHAVANA\texon\t100\t300\t.\t+\t.\tgene_id \"g1\"; transcript_id \"NM_000001.1\";\n\
         chr1\tHAVANA\texon\t500\t800\t.\t+\t.\tgene_id \"g1\"; transcript_id \"NM_000001.1\";\n\
         chr1\tHAVANA\tCDS\t150\t300\t.\t+\t0\tgene_id \"g1\"; transcript_id \"NM_000001.1\";\n\
         chr1\tHAVANA\tCDS\t500\t650\t.\t+\t0\tgene_id \"g1\"; transcript_id \"NM_000001.1\";\n",
    );
    (gff, gtf)
}

#[test]
fn single_exon_transcript_equivalent_across_formats() {
    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t100\t500\t.\t+\t.\tID=g1;Name=GENE1\n\
         chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1;Parent=g1;gene=GENE1\n\
         chr1\t.\texon\t100\t500\t.\t+\t.\tParent=tx1\n\
         chr1\t.\tCDS\t150\t450\t.\t+\t0\tParent=tx1\n\
         chr1\t.\tstop_codon\t448\t450\t.\t+\t0\tParent=tx1\n",
    );

    // GTF: same gene, stop included in CDS by convention (so CDS extends to 450).
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\tgene\t100\t500\t.\t+\t.\tgene_id \"g1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\ttranscript\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\texon\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\tCDS\t150\t450\t.\t+\t0\tgene_id \"g1\"; transcript_id \"tx1\";\n",
    );

    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    let tx_gff = db_gff.get("tx1").expect("GFF3 transcript loaded");
    let tx_gtf = db_gtf.get("tx1").expect("GTF transcript loaded");
    assert_transcripts_equivalent(tx_gff, tx_gtf);
}

#[test]
fn multi_exon_transcript_equivalent_across_formats() {
    // Two-exon transcript with an intron; CDS spans both exons.
    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t100\t800\t.\t+\t.\tID=g1\n\
         chr1\t.\tmRNA\t100\t800\t.\t+\t.\tID=tx1;Parent=g1\n\
         chr1\t.\texon\t100\t300\t.\t+\t.\tParent=tx1\n\
         chr1\t.\texon\t500\t800\t.\t+\t.\tParent=tx1\n\
         chr1\t.\tCDS\t150\t300\t.\t+\t0\tParent=tx1\n\
         chr1\t.\tCDS\t500\t650\t.\t+\t0\tParent=tx1\n\
         chr1\t.\tstop_codon\t648\t650\t.\t+\t0\tParent=tx1\n",
    );

    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\ttranscript\t100\t800\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\texon\t100\t300\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\texon\t500\t800\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\tCDS\t150\t300\t.\t+\t0\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\tCDS\t500\t650\t.\t+\t0\tgene_id \"g1\"; transcript_id \"tx1\";\n",
    );

    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    let tx_gff = db_gff.get("tx1").expect("GFF3 transcript loaded");
    let tx_gtf = db_gtf.get("tx1").expect("GTF transcript loaded");
    assert_transcripts_equivalent(tx_gff, tx_gtf);
}

/// Per-ALT VCF annotation (#2292) agrees across formats: the same transcript
/// loaded from GFF3 and from GTF annotates each ALT of a multi-allelic record
/// independently and identically. A reserved `*` is skipped and a literal that
/// cannot convert (`X`) is reported alone, so the record carries exactly the
/// INFO of its convertible ALTs annotated without them.
#[test]
fn per_alt_vcf_annotation_equivalent_across_formats() {
    use ferro_hgvs::vcf::{VcfAnnotator, VcfRecord};

    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t100\t500\t.\t+\t.\tID=g1;Name=GENE1\n\
         chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1;Parent=g1;gene=GENE1\n\
         chr1\t.\texon\t100\t500\t.\t+\t.\tParent=tx1\n\
         chr1\t.\tCDS\t150\t450\t.\t+\t0\tParent=tx1\n\
         chr1\t.\tstop_codon\t448\t450\t.\t+\t0\tParent=tx1\n",
    );
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\tgene\t100\t500\t.\t+\t.\tgene_id \"g1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\ttranscript\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\texon\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\tCDS\t150\t450\t.\t+\t0\tgene_id \"g1\"; transcript_id \"tx1\";\n",
    );
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    let record = |alts: &[&str]| {
        VcfRecord::new(
            "chr1".to_string(),
            200,
            "A".to_string(),
            alts.iter().map(|a| a.to_string()).collect(),
        )
    };

    let mut per_format = Vec::new();
    for db in [&db_gff, &db_gtf] {
        let annotator = VcfAnnotator::new(db);

        let mut valid = record(&["G", "C"]);
        assert!(annotator
            .annotate_into_with_failures(&mut valid)
            .unwrap()
            .is_empty());
        let hgvs_c = valid.get_info_str("HGVS_C").expect("HGVS_C written");
        assert_eq!(hgvs_c.split(',').count(), 2, "one entry per ALT: {hgvs_c}");

        let mut mixed = record(&["G", "*", "X", "C"]);
        let failures = annotator.annotate_into_with_failures(&mut mixed).unwrap();
        assert_eq!(mixed.info, valid.info, "only the convertible ALTs annotate");
        let failed: Vec<(usize, &str, &str)> = failures
            .iter()
            .map(|f| (f.alt_index, f.alt.as_str(), f.transcript.as_str()))
            .collect();
        assert_eq!(failed, [(2, "X", "tx1")], "only the literal X fails");

        per_format.push(mixed.info);
    }
    assert_eq!(per_format[0], per_format[1], "GFF3 and GTF disagree");
}

/// An ALT refused by the converter does not take its siblings with it, in
/// either format. At g.100, the transcript's first base, the insertion
/// `A>TA` would need g.99 as its 5' flank, which lies outside the transcript,
/// so it is refused; the `A>G` beside it is still written, exactly as it is
/// with no sibling.
#[test]
fn refused_insertion_at_the_transcript_edge_keeps_its_sibling_alt() {
    use ferro_hgvs::vcf::{VcfAnnotator, VcfRecord};

    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t100\t500\t.\t+\t.\tID=g1;Name=GENE1\n\
         chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1;Parent=g1;gene=GENE1\n\
         chr1\t.\texon\t100\t500\t.\t+\t.\tParent=tx1\n\
         chr1\t.\tCDS\t150\t450\t.\t+\t0\tParent=tx1\n\
         chr1\t.\tstop_codon\t448\t450\t.\t+\t0\tParent=tx1\n",
    );
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\tgene\t100\t500\t.\t+\t.\tgene_id \"g1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\ttranscript\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\texon\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\tCDS\t150\t450\t.\t+\t0\tgene_id \"g1\"; transcript_id \"tx1\";\n",
    );
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    let record = |alts: &[&str]| {
        VcfRecord::new(
            "chr1".to_string(),
            100,
            "A".to_string(),
            alts.iter().map(|a| a.to_string()).collect(),
        )
    };

    let mut per_format = Vec::new();
    for db in [&db_gff, &db_gtf] {
        let annotator = VcfAnnotator::new(db);

        let mut alone = record(&["G"]);
        assert!(annotator
            .annotate_into_with_failures(&mut alone)
            .unwrap()
            .is_empty());
        let hgvs_c = alone.get_info_str("HGVS_C").expect("HGVS_C written");
        assert!(hgvs_c.ends_with(":c.-50A>G"), "{hgvs_c}");

        let mut both = record(&["G", "TA"]);
        let failures = annotator.annotate_into_with_failures(&mut both).unwrap();
        assert_eq!(both.info, alone.info, "the A>G annotation is kept");
        assert_eq!(failures.len(), 1, "{failures:?}");
        assert_eq!((failures[0].alt_index, failures[0].alt.as_str()), (1, "TA"));
        assert!(
            failures[0]
                .error
                .contains("both flanking positions of the insertion"),
            "{}",
            failures[0].error
        );

        per_format.push(both.info);
    }
    assert_eq!(per_format[0], per_format[1], "GFF3 and GTF disagree");
}

/// `annotate-vcf` reads the same `HGVS_C` and `CONSEQUENCE` for a VCF record
/// whichever format the annotation came from, and an intronic insertion's
/// consequence follows the bases it falls between, not the offsets its
/// two-flank interval names (#2289). An insertion inside the splice region is
/// `splice_region_variant` whether or not it touches the dinucleotide, as a
/// substitution there is (#2304). This term alone does not separate a
/// canonical site from the wider region; `ANN` impact does.
#[test]
fn annotate_vcf_insertions_near_a_splice_donor_agree_across_formats() {
    use ferro_hgvs::vcf::{
        percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord, INFO_CONSEQUENCE,
        INFO_HGVS_C,
    };

    // The two-exon transcript above, under a versioned accession: exon 1
    // ends at g.300, which is c.151, so g.301 is c.151+1.
    let (gff, gtf) = two_exon_coding_transcript_files();
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    let info = |record: &VcfRecord, key: &str| -> Vec<String> {
        [&db_gff, &db_gtf]
            .into_iter()
            .map(|db| {
                let annotated = VcfAnnotator::new(db).annotate(record).unwrap();
                match annotated.info.get(key) {
                    // Written percent-encoded (VCF 4.3); compare decoded.
                    Some(InfoValue::String(s)) => percent_decode_info_value(s),
                    other => panic!("{key}: expected a string, got {other:?}"),
                }
            })
            .collect()
    };

    let cases = [
        // Between the exon's last base and +1: the dinucleotide is intact, but
        // the insertion is in the splice region.
        (
            300,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.151_151+1insT",
            "splice_region_variant",
        ),
        // Between +1 and +2: inside the donor dinucleotide.
        (
            301,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.151+1_151+2insT",
            "splice_region_variant",
        ),
        // Between +2 and +3: the dinucleotide is intact, in the splice region.
        (
            302,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.151+2_151+3insT",
            "splice_region_variant",
        ),
        // Between +7 and +8: in the splice region, as a substitution at +7 or
        // +8 is (#2304).
        (
            307,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.151+7_151+8insT",
            "splice_region_variant",
        ),
        // Between +30 and +31: past the splice region.
        (
            330,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.151+30_151+31insT",
            "intron_variant",
        ),
        // Between +8 and +9: classified by the flank farther from the exon,
        // which is past the splice region.
        (
            308,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.151+8_151+9insT",
            "intron_variant",
        ),
        // The acceptor side: -8/-7 is in the splice region, -14/-13 is past
        // it, and -1 and the exon's first base is at the exon edge.
        (
            492,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.152-8_152-7insT",
            "splice_region_variant",
        ),
        (
            486,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.152-14_152-13insT",
            "intron_variant",
        ),
        (
            499,
            "A",
            "AT",
            "NC_000001.11(NM_000001.1):c.152-1_152insT",
            "splice_region_variant",
        ),
        // After the stop codon's last base (c.302) and before c.*1: the coding
        // sequence is intact, so 3' UTR rather than a frameshift.
        (
            650,
            "A",
            "AT",
            "NM_000001.1:c.302_*1insT",
            "3_prime_UTR_variant",
        ),
        // One base earlier the insertion is inside the CDS and the frame check
        // still applies.
        (
            649,
            "A",
            "AT",
            "NM_000001.1:c.301_302insT",
            "frameshift_variant",
        ),
    ];
    for (pos, reference, alt, hgvs_c, consequence) in cases {
        let record = VcfRecord::new(
            "chr1".to_string(),
            pos,
            reference.to_string(),
            vec![alt.to_string()],
        );
        for got in info(&record, INFO_HGVS_C) {
            assert_eq!(got, hgvs_c, "{pos} {reference}>{alt}: HGVS_C");
        }
        for got in info(&record, INFO_CONSEQUENCE) {
            assert_eq!(got, consequence, "{pos} {reference}>{alt}: CONSEQUENCE");
        }
    }
}

/// An intronic substitution's `CONSEQUENCE` and `ANN` impact come from its
/// intronic offset, whichever format the annotation came from (#2304): a
/// `<digit>+1` in the HGVS string (`c.151+10`) does not make it canonical.
#[test]
fn annotate_vcf_intronic_substitutions_are_classified_by_offset_across_formats() {
    use ferro_hgvs::vcf::{
        percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord, INFO_ANN,
    };

    // Exon 1 ends at g.300 (c.151); exon 2 starts at g.500 (c.152).
    let (gff, gtf) = two_exon_coding_transcript_files();
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    // (VCF POS, HGVS_C, ANN consequence, ANN impact)
    let cases = [
        (
            301,
            "NC_000001.11(NM_000001.1):c.151+1A>G",
            "splice_region_variant",
            "HIGH",
        ),
        (
            303,
            "NC_000001.11(NM_000001.1):c.151+3A>G",
            "splice_region_variant",
            "LOW",
        ),
        (
            308,
            "NC_000001.11(NM_000001.1):c.151+8A>G",
            "splice_region_variant",
            "LOW",
        ),
        (
            310,
            "NC_000001.11(NM_000001.1):c.151+10A>G",
            "intron_variant",
            "MODIFIER",
        ),
        (
            321,
            "NC_000001.11(NM_000001.1):c.151+21A>G",
            "intron_variant",
            "MODIFIER",
        ),
        (
            400,
            "NC_000001.11(NM_000001.1):c.151+100A>G",
            "intron_variant",
            "MODIFIER",
        ),
        (
            488,
            "NC_000001.11(NM_000001.1):c.152-12A>G",
            "intron_variant",
            "MODIFIER",
        ),
        (
            492,
            "NC_000001.11(NM_000001.1):c.152-8A>G",
            "splice_region_variant",
            "LOW",
        ),
        (
            479,
            "NC_000001.11(NM_000001.1):c.152-21A>G",
            "intron_variant",
            "MODIFIER",
        ),
        (
            498,
            "NC_000001.11(NM_000001.1):c.152-2A>G",
            "splice_region_variant",
            "HIGH",
        ),
    ];
    for (pos, hgvs_c, term, impact) in cases {
        let record = VcfRecord::new(
            "chr1".to_string(),
            pos,
            "A".to_string(),
            vec!["G".to_string()],
        );
        for db in [&db_gff, &db_gtf] {
            let annotated = VcfAnnotator::new(db)
                .use_ann_field(true)
                .annotate(&record)
                .unwrap();
            let Some(InfoValue::String(ann)) = annotated.info.get(INFO_ANN) else {
                panic!("{pos}: expected an ANN string");
            };
            let fields: Vec<String> = ann.split('|').map(percent_decode_info_value).collect();
            assert_eq!(
                (fields[1].as_str(), fields[2].as_str(), fields[8].as_str()),
                (term, impact, hgvs_c),
                "{pos} A>G"
            );
        }
    }
}

/// Refused references must not leak into INFO/ANN or suppress a valid sibling.
#[test]
fn annotate_vcf_refuses_ambiguous_transcript_references_but_keeps_siblings() {
    use ferro_hgvs::vcf::{percent_decode_info_value, VcfAnnotator, VcfRecord};

    for coding in [true, false] {
        let kind = if coding { "mRNA" } else { "ncRNA" };
        let mut gff = String::from("##gff-version 3\n");
        for (id, gene) in [
            ("tx1", "GENE1"),
            ("bad", "AL627309.1"),
            ("NM_000088.03", "GENE1"),
        ] {
            gff.push_str(&format!(
                "chr1\t.\t{kind}\t100\t500\t.\t+\t.\tID={id};gene={gene}\n\
                 chr1\t.\texon\t100\t500\t.\t+\t.\tParent={id}\n"
            ));
            if coding {
                gff.push_str(&format!("chr1\t.\tCDS\t150\t450\t.\t+\t0\tParent={id}\n"));
            }
        }
        let file = write_with_suffix(".gff3", &gff);
        let (db, _) = load_annotations(file.path(), &LoaderConfig::new()).unwrap();
        let expected = if coding {
            "tx1(GENE1):c.2A>G"
        } else {
            "tx1(GENE1):n.52A>G"
        };
        for ann in [false, true] {
            let mut record = VcfRecord::new("chr1".into(), 151, "A".into(), vec!["G".into()]);
            let failures = VcfAnnotator::new(&db)
                .use_ann_field(ann)
                .annotate_into_with_failures(&mut record)
                .unwrap();
            assert_eq!(failures.len(), 2, "{failures:?}");
            for (id, reason) in [
                ("bad", "gene selector"),
                ("NM_000088.03", "reads back as 'NM_000088.3'"),
            ] {
                let failure = failures.iter().find(|f| f.transcript == id).unwrap();
                assert!(failure.error.contains(reason), "{failure:?}");
            }
            if ann {
                let value = record.get_info_str("ANN").unwrap();
                assert!(!value.contains(','), "{value}");
                let fields: Vec<_> = value.split('|').map(percent_decode_info_value).collect();
                assert_eq!(fields[6], "tx1");
                assert_eq!(fields[8], expected);
            } else {
                assert_eq!(
                    percent_decode_info_value(&record.get_info_str("HGVS_C").unwrap()),
                    expected
                );
                assert_eq!(record.get_info_str("TRANSCRIPT").as_deref(), Some("tx1"));
            }
            let vcf = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t151\t.\tA\tG\t.\tPASS\t.\n";
            let out = run_annotate_vcf(file.path(), vcf, true, ann);
            let row = out.lines().find(|l| !l.starts_with('#')).unwrap();
            let info = row.split('\t').nth(7).unwrap();
            let field = if ann { "ANN=" } else { "HGVS_C=" };
            let value = info.split(';').find_map(|f| f.strip_prefix(field)).unwrap();
            let hgvs = if ann {
                value.split('|').nth(8).unwrap()
            } else {
                value
            };
            assert_eq!(percent_decode_info_value(hgvs), expected);
            assert!(
                !info.contains("AL627309.1") && !info.contains("NM_000088.03"),
                "{info}"
            );
        }
    }
}

/// Run `ferro annotate-vcf` on `vcf`, reading it from a file or from stdin.
fn run_annotate_vcf(gff: &std::path::Path, vcf: &str, from_stdin: bool, ann: bool) -> String {
    use std::process::{Command, Stdio};

    let file = write_with_suffix(".vcf", vcf);
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_ferro"));
    cmd.arg("annotate-vcf")
        .arg("-i")
        .arg(if from_stdin {
            std::path::Path::new("-")
        } else {
            file.path()
        })
        .arg("--gff")
        .arg(gff)
        .args(["-o", "-"])
        .stdin(if from_stdin {
            Stdio::piped()
        } else {
            Stdio::null()
        })
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    if ann {
        cmd.arg("--ann-format");
    }
    let mut child = cmd.spawn().expect("run ferro annotate-vcf");
    if from_stdin {
        child
            .stdin
            .take()
            .unwrap()
            .write_all(vcf.as_bytes())
            .unwrap();
    }
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "annotate-vcf failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

/// `annotate-vcf` declares VCF 4.3 once, as its first line, and
/// percent-encodes `%`, `;`, `=`, `,`, CR, LF and TAB inside the INFO values
/// it writes, so an HGVS identity's `=` becomes `%3D`. The accession's `:`
/// and the `,` and `|` separators between values stay literal. Both the file
/// and the stdin input paths, and both the separate-field and ANN layouts
/// (#2305).
#[test]
fn annotate_vcf_writes_vcf_4_3_with_percent_encoded_info_values() {
    let (gff, gtf) = two_exon_coding_transcript_files();
    // g.151 is c.2; REF == ALT is the identity `c.2A=`. The input declares
    // VCF 4.2, which the stdin path must replace rather than repeat.
    let vcf = "##fileformat=VCFv4.2\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
               chr1\t151\t.\tA\tA\t.\tPASS\t.\n";
    for annotation in [gff.path(), gtf.path()] {
        for from_stdin in [false, true] {
            for ann in [false, true] {
                let label = format!("{} stdin={from_stdin} ann={ann}", annotation.display());
                let out = run_annotate_vcf(annotation, vcf, from_stdin, ann);
                let fileformat: Vec<&str> = out
                    .lines()
                    .filter(|l| l.starts_with("##fileformat="))
                    .collect();
                assert_eq!(fileformat, ["##fileformat=VCFv4.3"], "{label}");
                assert_eq!(
                    out.lines().next(),
                    Some("##fileformat=VCFv4.3"),
                    "{label}: fileformat must be the first line"
                );
                let record = out
                    .lines()
                    .find(|l| !l.starts_with('#'))
                    .unwrap_or_else(|| panic!("{label}: no record in {out}"));
                let info = record.split('\t').nth(7).unwrap();
                let encoded = "NM_000001.1:c.2A%3D";
                if ann {
                    // The gene field differs by format (GTF names `g1`), so
                    // check the HGVS field and that `|` stays literal.
                    let entry = info
                        .split(';')
                        .find_map(|f| f.strip_prefix("ANN="))
                        .unwrap_or_else(|| panic!("{label}: no ANN in {info}"));
                    let fields: Vec<&str> = entry.split('|').collect();
                    assert_eq!(fields.len(), 10, "{label}: {entry}");
                    assert_eq!(fields[8], encoded, "{label}: {entry}");
                } else {
                    let expected = format!("HGVS_C={encoded}");
                    assert!(
                        info.split(';').any(|f| f == expected),
                        "{label}: expected {expected} in {info}"
                    );
                }
                assert!(!info.contains("c.2A="), "{label}: literal `=` in {info}");
            }
        }
    }
}

/// Retained scalar/list INFO values encode literal equals without changing
/// delimiters or flags; the meaning of percent triplets follows the input version.
#[test]
fn review_retained_info_equals_are_encoded_on_raw_and_typed_paths() {
    use ferro_hgvs::reference::transcript::GenomeBuild;
    use ferro_hgvs::vcf::{BatchConfig, BatchProcessor, VcfLineParser};

    let (gff, gtf) = two_exon_coding_transcript_files();
    for version in ["4.2", "4.3", "4.4"] {
        let escaped = if version == "4.2" { "a%253Db" } else { "a%3Db" };
        let vcf = format!(
            "##fileformat=VCFv{version}\n\
            ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"note\">\n\
            ##INFO=<ID=LIST,Number=.,Type=String,Description=\"list\">\n\
            ##INFO=<ID=FLAG,Number=0,Type=Flag,Description=\"flag\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
            chr1\t151\t.\tA\tA\t.\tPASS\tNOTE=a=b;LIST=x=y,a%3Db;UNKNOWN=z=w;FLAG\n"
        );
        let header = vcf
            .lines()
            .filter(|line| line.starts_with('#'))
            .collect::<Vec<_>>();
        let record = VcfLineParser::new(&header, GenomeBuild::GRCh38)
            .parse_line(vcf.lines().last().unwrap())
            .unwrap();
        assert_eq!(record.info["NOTE"].to_string(), "a%3Db");
        assert_eq!(record.info["LIST"].to_string(), format!("x%3Dy,{escaped}"));
        assert_eq!(record.info["UNKNOWN"].to_string(), "z%3Dw");
        for annotation in [gff.path(), gtf.path()] {
            let (db, _) = load_annotations(annotation, &LoaderConfig::new()).unwrap();
            let mut outputs = Vec::new();
            for input in [vcf.clone(), vcf.replace("\t.\tPASS\t", "\tq30\tPASS\t")] {
                let mut bytes = Vec::new();
                BatchProcessor::new(&db)
                    .with_config(BatchConfig::new())
                    .process_stream(input.as_bytes(), &mut bytes)
                    .unwrap();
                outputs.push(String::from_utf8(bytes).unwrap());
            }
            for from_stdin in [false, true] {
                outputs.push(run_annotate_vcf(annotation, &vcf, from_stdin, false));
            }
            for output in outputs {
                let info = output
                    .lines()
                    .find(|line| !line.starts_with('#'))
                    .unwrap()
                    .split('\t')
                    .nth(7)
                    .unwrap()
                    .split(';')
                    .collect::<Vec<_>>();
                let mut retained = info
                    .into_iter()
                    .filter(|entry| {
                        matches!(
                            entry.split('=').next(),
                            Some("NOTE" | "LIST" | "UNKNOWN" | "FLAG")
                        )
                    })
                    .collect::<Vec<_>>();
                retained.sort_unstable();
                assert_eq!(
                    retained,
                    [
                        "FLAG".to_string(),
                        format!("LIST=x%3Dy,{escaped}"),
                        "NOTE=a%3Db".to_string(),
                        "UNKNOWN=z%3Dw".to_string(),
                    ],
                    "{output}"
                );
            }
        }
    }
}

/// `extract-hgvs` reads back what `annotate-vcf --ann-format` writes: the
/// literal `:` and the decoded `=` of an identity (#2305).
#[test]
fn extract_hgvs_reads_annotate_vcf_ann_output() {
    use std::process::Command;

    let (gff, _gtf) = two_exon_coding_transcript_files();
    let vcf = "##fileformat=VCFv4.2\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
               chr1\t151\t.\tA\tA\t.\tPASS\t.\n";
    let annotated = write_with_suffix(".vcf", &run_annotate_vcf(gff.path(), vcf, false, true));
    let patterns = tempfile::Builder::new().suffix(".txt").tempfile().unwrap();
    // ANN's HGVS field is index 8 (see `build_ann_value`); 9 is empty.
    let out = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .arg("extract-hgvs")
        .arg(annotated.path())
        .arg(patterns.path())
        .args(["--field", "ANN", "--hgvsc-idx", "8", "--hgvsp-idx", "9"])
        .output()
        .expect("run ferro extract-hgvs");
    assert!(
        out.status.success(),
        "extract-hgvs failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let extracted = std::fs::read_to_string(patterns.path()).unwrap();
    assert_eq!(extracted.lines().collect::<Vec<_>>(), ["NM_000001.1:c.2A="]);
}

/// `extract-hgvs --search` matches the transcript inside a genomic-reference
/// wrapper as well as the leading accession, so the intronic values
/// `annotate-vcf` writes as `NC_…(NM_…):c.` (#2302) are not dropped by a
/// transcript prefix.
#[test]
fn extract_hgvs_search_matches_the_transcript_inside_a_genomic_reference() {
    use std::process::Command;

    let (gff, _gtf) = two_exon_coding_transcript_files();
    // g.151 is c.2 (exonic); g.400 is c.151+100 (intronic).
    let vcf = "##fileformat=VCFv4.2\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
               chr1\t151\t.\tA\tG\t.\tPASS\t.\n\
               chr1\t400\t.\tA\tG\t.\tPASS\t.\n";
    let annotated = write_with_suffix(".vcf", &run_annotate_vcf(gff.path(), vcf, false, true));
    let extract = |search: &str| -> Vec<String> {
        let patterns = tempfile::Builder::new().suffix(".txt").tempfile().unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_ferro"))
            .arg("extract-hgvs")
            .arg(annotated.path())
            .arg(patterns.path())
            .args(["--field", "ANN", "--hgvsc-idx", "8", "--hgvsp-idx", "9"])
            .args(["--search", search])
            .output()
            .expect("run ferro extract-hgvs");
        assert!(
            out.status.success(),
            "extract-hgvs failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        std::fs::read_to_string(patterns.path())
            .unwrap()
            .lines()
            .map(str::to_string)
            .collect()
    };
    let both = [
        "NM_000001.1:c.2A>G",
        "NC_000001.11(NM_000001.1):c.151+100A>G",
    ];
    assert_eq!(extract("NM_000001"), both);
    assert_eq!(extract("NM_"), both);
    // A prefix past the accession matches the wrapped value with the wrapper
    // removed, as it matches the bare one.
    assert_eq!(extract("NM_000001.1:"), both);
    assert_eq!(extract("NM_000001.1:c."), both);
    assert_eq!(extract("NM_000001.1:c.151"), [both[1]]);
    assert!(extract("NM_000001.1)").is_empty());
    assert_eq!(extract("NC_000001.11"), [both[1]]);
    assert!(extract("NR_").is_empty());
}

/// On a minus-strand transcript an insertion converts, re-oriented to the
/// transcript strand like the substitution beside it (#2290; #2305 refused
/// it), and both ALTs agree across formats.
#[test]
fn minus_strand_insertion_converts_beside_its_sibling_alt() {
    use ferro_hgvs::vcf::{VcfAnnotator, VcfRecord};

    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t100\t500\t.\t-\t.\tID=g1;Name=GENE1\n\
         chr1\t.\tmRNA\t100\t500\t.\t-\t.\tID=tx1;Parent=g1;gene=GENE1\n\
         chr1\t.\texon\t100\t500\t.\t-\t.\tParent=tx1\n\
         chr1\t.\tCDS\t150\t450\t.\t-\t0\tParent=tx1\n\
         chr1\t.\tstop_codon\t150\t152\t.\t-\t0\tParent=tx1\n",
    );
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\tgene\t100\t500\t.\t-\t.\tgene_id \"g1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\ttranscript\t100\t500\t.\t-\t.\tgene_id \"g1\"; transcript_id \"tx1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\texon\t100\t500\t.\t-\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\tCDS\t150\t450\t.\t-\t0\tgene_id \"g1\"; transcript_id \"tx1\";\n",
    );
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    let record = |alts: &[&str]| {
        VcfRecord::new(
            "chr1".to_string(),
            300,
            "A".to_string(),
            alts.iter().map(|a| a.to_string()).collect(),
        )
    };

    let mut per_format = Vec::new();
    for db in [&db_gff, &db_gtf] {
        let annotator = VcfAnnotator::new(db);

        // g.300 is c.151 on the minus strand (c.1 is g.450), so `A>G` reads
        // `T>C`, and the `T` inserted after g.300 goes between c.151 and c.150
        // and reads `A`.
        let mut both = record(&["G", "AT"]);
        let failures = annotator.annotate_into_with_failures(&mut both).unwrap();
        assert!(failures.is_empty(), "{failures:?}");
        let hgvs_c = both.get_info_str("HGVS_C").expect("HGVS_C written");
        // The custom ID is written as loaded (#2341; it used to gain a `_`).
        assert_eq!(hgvs_c, "tx1(GENE1):c.151T>C,tx1(GENE1):c.150_151insA");

        per_format.push(both.info);
    }
    assert_eq!(per_format[0], per_format[1], "GFF3 and GTF disagree");
}

/// Reading an annotated file back keeps an existing ANN value as written: a
/// `%7C` inside one ANN subfield stays escaped, so it does not become a `|`
/// that shifts the subfields after it. Re-annotating the file removes that
/// ANN, since the output header defines ANN as the annotator's (#2300).
#[test]
fn annotate_vcf_keeps_escaped_pipes_in_an_existing_ann_value() {
    let (gff, _gtf) = two_exon_coding_transcript_files();
    let ann = "G|missense_variant|MODERATE|A%7CB|||||c.1A>G|";
    let vcf = format!(
        "##fileformat=VCFv4.3\n\
         ##INFO=<ID=ANN,Number=.,Type=String,Description=\"a\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t151\t.\tA\tG\t.\tPASS\tANN={ann}\n"
    );
    let record = ferro_hgvs::vcf::parse_vcf_string(&vcf)
        .unwrap()
        .read_record()
        .unwrap()
        .unwrap();
    let read = record.to_string();
    let info = read.split('\t').nth(7).unwrap();
    assert_eq!(info, format!("ANN={ann}"));

    let out = run_annotate_vcf(gff.path(), &vcf, false, false);
    let record = out
        .lines()
        .find(|l| !l.starts_with('#'))
        .unwrap_or_else(|| panic!("no record in {out}"));
    let info = record.split('\t').nth(7).unwrap();
    assert!(!info.contains("ANN="), "{info}");
}

/// The minus-strand mirror of [`two_exon_coding_transcript_files`]:
/// `NM_000002.1`, exons g.1500-1800 (exon 1) and g.1100-1300 (exon 2), CDS
/// g.1650 down to g.1500 and g.1300 down to g.1150. So g.1650 is c.1, g.1651
/// is c.-1, and g.1641 is c.10.
fn two_exon_minus_strand_transcript_files() -> (NamedTempFile, NamedTempFile) {
    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t1100\t1800\t.\t-\t.\tID=g2\n\
         chr1\t.\tmRNA\t1100\t1800\t.\t-\t.\tID=NM_000002.1;Parent=g2\n\
         chr1\t.\texon\t1500\t1800\t.\t-\t.\tParent=NM_000002.1\n\
         chr1\t.\texon\t1100\t1300\t.\t-\t.\tParent=NM_000002.1\n\
         chr1\t.\tCDS\t1500\t1650\t.\t-\t0\tParent=NM_000002.1\n\
         chr1\t.\tCDS\t1150\t1300\t.\t-\t0\tParent=NM_000002.1\n\
         chr1\t.\tstop_codon\t1150\t1152\t.\t-\t0\tParent=NM_000002.1\n",
    );
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\ttranscript\t1100\t1800\t.\t-\t.\tgene_id \"g2\"; transcript_id \"NM_000002.1\";\n\
         chr1\tHAVANA\texon\t1500\t1800\t.\t-\t.\tgene_id \"g2\"; transcript_id \"NM_000002.1\";\n\
         chr1\tHAVANA\texon\t1100\t1300\t.\t-\t.\tgene_id \"g2\"; transcript_id \"NM_000002.1\";\n\
         chr1\tHAVANA\tCDS\t1500\t1650\t.\t-\t0\tgene_id \"g2\"; transcript_id \"NM_000002.1\";\n\
         chr1\tHAVANA\tCDS\t1150\t1300\t.\t-\t0\tgene_id \"g2\"; transcript_id \"NM_000002.1\";\n",
    );
    (gff, gtf)
}

/// On a minus-strand transcript `annotate-vcf` reverse-complements the bases
/// and writes ranges 5' to 3' along the transcript, identically from GFF3
/// and GTF (#2290). A deletion that covers c.1 changes a coding base, so it
/// is not a 5' UTR variant even though its interval starts at c.-1.
#[test]
fn annotate_vcf_minus_strand_agrees_across_formats() {
    use ferro_hgvs::vcf::{
        percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord, INFO_CONSEQUENCE,
        INFO_HGVS_C,
    };

    let (gff, gtf) = two_exon_minus_strand_transcript_files();
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    // (VCF POS, REF, ALT, HGVS_C, CONSEQUENCE)
    let cases = [
        // A substitution at c.1: g.1650 `A>G` reads `T>C`.
        (1650, "A", "G", "NM_000002.1:c.1T>C", "sequence_variant"),
        // Deletes g.1641-1642, c.10 and c.9: a frameshift.
        (
            1640,
            "AAC",
            "A",
            "NM_000002.1:c.9_10del",
            "frameshift_variant",
        ),
        // Deletes g.1652-1653, c.-2 and c.-3: wholly in the 5' UTR.
        (
            1651,
            "ACG",
            "A",
            "NM_000002.1:c.-3_-2del",
            "5_prime_UTR_variant",
        ),
        // Replaces g.1640-1641, c.11 and c.10; the delins classifier reports
        // a same-length replacement as in frame.
        (
            1640,
            "AC",
            "GT",
            "NM_000002.1:c.10_11delinsAC",
            "inframe_deletion",
        ),
        // Deletes g.1650-1651, c.1 and c.-1. The start codon's first base
        // goes, so it is not a 5' UTR variant. HGVS has no c.0, so the
        // interval covers two bases: a frameshift (#2317).
        (
            1649,
            "AAC",
            "A",
            "NM_000002.1:c.-1_1del",
            "frameshift_variant",
        ),
        // Replaces g.1650-1651, c.1 and c.-1: two bases for two, in frame
        // like the wholly coding c.10_11 replacement above.
        (
            1650,
            "AC",
            "GT",
            "NM_000002.1:c.-1_1delinsAC",
            "inframe_deletion",
        ),
    ];
    // Annotate one record and return its decoded (HGVS_C, CONSEQUENCE).
    fn annotate(
        db: &ferro_hgvs::reference::loader::TranscriptDb,
        pos: u64,
        reference: &str,
        alt: &str,
    ) -> (String, String) {
        let record = VcfRecord::new(
            "chr1".to_string(),
            pos,
            reference.to_string(),
            vec![alt.to_string()],
        );
        let annotated = VcfAnnotator::new(db).annotate(&record).unwrap();
        let get = |key: &str| match annotated.info.get(key) {
            Some(InfoValue::String(s)) => percent_decode_info_value(s),
            other => panic!("{pos} {reference}>{alt} {key}: got {other:?}"),
        };
        (get(INFO_HGVS_C), get(INFO_CONSEQUENCE))
    }

    for (format, db) in [("GFF3", &db_gff), ("GTF", &db_gtf)] {
        for (pos, reference, alt, expected_hgvs_c, expected_consequence) in cases {
            let label = format!("{format} {pos} {reference}>{alt}");
            let (hgvs_c, consequence) = annotate(db, pos, reference, alt);
            assert_eq!(hgvs_c, expected_hgvs_c, "{label}");
            assert_eq!(consequence, expected_consequence, "{label}");
        }
    }
}

/// #2301: `BatchProcessor` reads records with the database's genome build
/// rather than a fixed GRCh38. The annotation of an exonic record must not
/// depend on that build, from either annotation format: a GRCh37 and an
/// `Unknown` database (where a genomic-accession lookup fails) annotate
/// exactly as a GRCh38 one does, and as the record parsed with the database's
/// build and annotated directly. An intronic record is written on the genomic
/// reference of the transcript's placement on the database's build (#2302),
/// so it does depend on the build; that is pinned in
/// `issue_2302_vcf_intronic_genomic_reference`. The tag itself is not visible through the public API
/// (the annotator only maps through transcript coordinates); the unit tests
/// in `src/vcf/batch.rs` pin it.
#[test]
fn batch_annotation_is_identical_for_every_database_build_across_formats() {
    use ferro_hgvs::reference::transcript::GenomeBuild;
    use ferro_hgvs::vcf::{
        generate_info_header_lines, parse_vcf_line_with_build, BatchProcessor, VcfAnnotator,
        VCF_FILEFORMAT_LINE,
    };

    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t100\t500\t.\t+\t.\tID=g1;Name=GENE1\n\
         chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1;Parent=g1;gene=GENE1\n\
         chr1\t.\texon\t100\t500\t.\t+\t.\tParent=tx1\n\
         chr1\t.\tCDS\t150\t450\t.\t+\t0\tParent=tx1\n\
         chr1\t.\tstop_codon\t448\t450\t.\t+\t0\tParent=tx1\n",
    );
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\tgene\t100\t500\t.\t+\t.\tgene_id \"g1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\ttranscript\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\texon\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\tCDS\t150\t450\t.\t+\t0\tgene_id \"g1\"; transcript_id \"tx1\";\n",
    );
    let line = "chr1\t200\t.\tA\tG\t.\t.\t.";

    let mut outputs = Vec::new();
    for path in [gff.path(), gtf.path()] {
        for build in [
            GenomeBuild::GRCh38,
            GenomeBuild::GRCh37,
            GenomeBuild::Unknown,
        ] {
            let (db, _) =
                load_annotations(path, &LoaderConfig::new().with_genome_build(build)).unwrap();
            assert_eq!(db.genome_build, build);

            let mut out = Vec::new();
            let stats = BatchProcessor::new(&db)
                .process_stream(format!("{line}\n").as_bytes(), &mut out)
                .unwrap();
            assert_eq!((stats.total, stats.annotated, stats.failed), (1, 1, 0));
            let out = String::from_utf8(out).unwrap();

            let mut direct = parse_vcf_line_with_build(line, db.genome_build).unwrap();
            assert_eq!(direct.genome_build, build);
            VcfAnnotator::new(&db).annotate_into(&mut direct).unwrap();
            // The stream output is the VCF 4.3 header and annotation INFO
            // definitions `process_stream` always writes, then the record.
            let mut expected = format!("{VCF_FILEFORMAT_LINE}\n");
            for header in generate_info_header_lines() {
                expected.push_str(&header);
                expected.push('\n');
            }
            expected.push_str(&format!("{direct}\n"));
            assert_eq!(out, expected, "{path:?} {build:?}");
            // c.51: POS 200 is the 51st base of the CDS starting at 150.
            let hgvs_c = out
                .lines()
                .last()
                .unwrap_or_default()
                .split('\t')
                .nth(7)
                .and_then(|info| info.split(';').find_map(|kv| kv.strip_prefix("HGVS_C=")))
                .unwrap_or_else(|| panic!("{path:?} {build:?}: no HGVS_C in {out}"));
            assert!(
                hgvs_c.starts_with("tx1") && hgvs_c.ends_with(":c.51A>G"),
                "{path:?} {build:?}: {hgvs_c}"
            );

            outputs.push(out);
        }
    }
    assert!(
        outputs.windows(2).all(|w| w[0] == w[1]),
        "batch output differs across formats or builds: {outputs:?}"
    );
}

/// A deletion crossing an exon/intron edge names both ends, read from GFF3
/// and from GTF, instead of collapsing onto its exonic end (#2291), states no
/// deleted bases (#2293), and one that removes a canonical splice-site base is
/// a splice-site variant.
#[test]
fn annotate_vcf_range_deletion_across_an_exon_edge_agrees_across_formats() {
    use ferro_hgvs::vcf::{
        percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord, INFO_ANN, INFO_CONSEQUENCE,
        INFO_HGVS_C,
    };

    // ANN is an alternative output mode, not an extra field on the default output.
    fn assert_high_ann_impact(
        db: &ferro_hgvs::reference::loader::TranscriptDb,
        record: &VcfRecord,
        format: &str,
    ) {
        let annotated = VcfAnnotator::new(db)
            .use_ann_field(true)
            .annotate(record)
            .unwrap();
        let ann = annotated
            .get_info_str(INFO_ANN)
            .unwrap_or_else(|| panic!("{format} expected ANN string"));
        assert_eq!(ann.split('|').nth(2), Some("HIGH"), "{format}");
    }

    let (gff, gtf) = two_exon_coding_transcript_files();
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    // Deletes g.299-302: c.150, c.151 (exon 1's last base), +1 and +2.
    let record = VcfRecord::new(
        "chr1".to_string(),
        298,
        "AAAAA".to_string(),
        vec!["A".to_string()],
    );
    for (format, db) in [("GFF3", &db_gff), ("GTF", &db_gtf)] {
        let annotated = VcfAnnotator::new(db).annotate(&record).unwrap();
        let get = |key: &str| match annotated.info.get(key) {
            Some(InfoValue::String(s)) => percent_decode_info_value(s),
            other => panic!("{format} {key}: got {other:?}"),
        };
        assert_eq!(
            get(INFO_HGVS_C),
            "NC_000001.11(NM_000001.1):c.150_151+2del",
            "{format}"
        );
        assert_eq!(get(INFO_CONSEQUENCE), "splice_region_variant", "{format}");
        assert_high_ann_impact(db, &record, format);
    }

    // Deletes g.300-450: c.151 through c.152-50. It removes +1, so it is a
    // canonical splice-site variant although its string names only `-50`.
    let reference = "A".repeat(152);
    let record = VcfRecord::new("chr1".to_string(), 299, reference, vec!["A".to_string()]);
    for (format, db) in [("GFF3", &db_gff), ("GTF", &db_gtf)] {
        let annotated = VcfAnnotator::new(db).annotate(&record).unwrap();
        let get = |key: &str| match annotated.info.get(key) {
            Some(InfoValue::String(s)) => percent_decode_info_value(s),
            other => panic!("{format} {key}: got {other:?}"),
        };
        assert_eq!(
            get(INFO_HGVS_C),
            "NC_000001.11(NM_000001.1):c.151_152-50del",
            "{format}"
        );
        assert_eq!(get(INFO_CONSEQUENCE), "splice_region_variant", "{format}");
        assert_high_ann_impact(db, &record, format);
    }

    // Over a 2-bp intron (g.2100-2101), a 4-base deletion of g.2099-2102
    // is c.90, the whole intron and c.91. The transcript interval holds two
    // bases, and like every deletion (#2293) it states none of the deleted
    // ones.
    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t2000\t2201\t.\t+\t.\tID=g3\n\
         chr1\t.\tmRNA\t2000\t2201\t.\t+\t.\tID=NM_000003.1;Parent=g3\n\
         chr1\t.\texon\t2000\t2099\t.\t+\t.\tParent=NM_000003.1\n\
         chr1\t.\texon\t2102\t2201\t.\t+\t.\tParent=NM_000003.1\n\
         chr1\t.\tCDS\t2010\t2099\t.\t+\t0\tParent=NM_000003.1\n\
         chr1\t.\tCDS\t2102\t2190\t.\t+\t0\tParent=NM_000003.1\n",
    );
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\ttranscript\t2000\t2201\t.\t+\t.\tgene_id \"g3\"; transcript_id \"NM_000003.1\";\n\
         chr1\tHAVANA\texon\t2000\t2099\t.\t+\t.\tgene_id \"g3\"; transcript_id \"NM_000003.1\";\n\
         chr1\tHAVANA\texon\t2102\t2201\t.\t+\t.\tgene_id \"g3\"; transcript_id \"NM_000003.1\";\n\
         chr1\tHAVANA\tCDS\t2010\t2099\t.\t+\t0\tgene_id \"g3\"; transcript_id \"NM_000003.1\";\n\
         chr1\tHAVANA\tCDS\t2102\t2190\t.\t+\t0\tgene_id \"g3\"; transcript_id \"NM_000003.1\";\n",
    );
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();
    let record = VcfRecord::new(
        "chr1".to_string(),
        2098,
        "CAAAA".to_string(),
        vec!["C".to_string()],
    );
    for (format, db) in [("GFF3", &db_gff), ("GTF", &db_gtf)] {
        let annotated = VcfAnnotator::new(db).annotate(&record).unwrap();
        let get = |key: &str| match annotated.info.get(key) {
            Some(InfoValue::String(s)) => percent_decode_info_value(s),
            other => panic!("{format} {key}: got {other:?}"),
        };
        assert_eq!(get(INFO_HGVS_C), "NM_000003.1:c.90_91del", "{format}");
        assert_eq!(get(INFO_CONSEQUENCE), "splice_region_variant", "{format}");
        assert_high_ann_impact(db, &record, format);
    }
}

/// A converted deletion beside a one-base exon must map back through the
/// following intron, not the preceding intron's opposite-boundary fallback.
/// See assets/hgvs-nomenclature/docs/background/numbering.md:34 and :53.
#[test]
fn one_base_exon_intronic_deletion_round_trips_across_formats() {
    use ferro_hgvs::convert::mapper::CoordinateMapper;
    use ferro_hgvs::hgvs::variant::HgvsVariant;
    use ferro_hgvs::vcf::{VcfRecord, VcfToHgvsConverter};

    for (strand, pos, expected_end) in [("+", 1999, 2001), ("-", 1998, 1999)] {
        let mut gff = format!(
            "##gff-version 3\nchr1\t.\tncRNA\t1000\t3099\t.\t{strand}\t.\tID=NR_000001.1\n"
        );
        let mut gtf = format!(
            "chr1\t.\ttranscript\t1000\t3099\t.\t{strand}\t.\tgene_id \"g1\"; transcript_id \"NR_000001.1\";\n"
        );
        for (start, end) in [(1000, 1099), (2000, 2000), (3000, 3099)] {
            gff.push_str(&format!(
                "chr1\t.\texon\t{start}\t{end}\t.\t{strand}\t.\tParent=NR_000001.1\n"
            ));
            gtf.push_str(&format!(
                "chr1\t.\texon\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"g1\"; transcript_id \"NR_000001.1\";\n"
            ));
        }
        let (gff, gtf) = (
            write_with_suffix(".gff3", &gff),
            write_with_suffix(".gtf", &gtf),
        );
        for file in [&gff, &gtf] {
            let (db, _) = load_annotations(file.path(), &LoaderConfig::new()).unwrap();
            let tx = db.get("NR_000001.1").expect("noncoding transcript loaded");
            let record = VcfRecord::new(
                "chr1".to_string(),
                pos,
                "AAA".to_string(),
                vec!["A".to_string()],
            );
            let annotations = VcfToHgvsConverter::new(tx).convert(&record).unwrap();
            assert_eq!(annotations.len(), 1);
            assert_eq!(
                annotations[0].hgvs_string(),
                "NC_000001.11(NR_000001.1):n.101_101+1del"
            );
            let HgvsVariant::Tx(v) = &annotations[0].variant else {
                panic!("expected n. annotation")
            };
            let mapper = CoordinateMapper::new(tx);
            assert_eq!(
                mapper
                    .tx_to_genomic_with_intron(v.loc_edit.location.start.inner().unwrap())
                    .unwrap(),
                2000
            );
            assert_eq!(
                mapper
                    .tx_to_genomic_with_intron(v.loc_edit.location.end.inner().unwrap())
                    .unwrap(),
                expected_end
            );
        }
    }
}

/// A programmatic consumer can widen a converter annotation's exact endpoints.
/// Mixed CDS/3' UTR bounds must not turn its unknown span into a frame call.
#[test]
fn mixed_zone_uncertain_annotation_gets_no_frame_call_across_formats() {
    use ferro_hgvs::vcf::{determine_consequence, Consequence, VcfRecord, VcfToHgvsConverter};

    let (gff, gtf) = two_exon_coding_transcript_files();
    for (format, file) in [("GFF3", &gff), ("GTF", &gtf)] {
        let (db, _) = load_annotations(file.path(), &LoaderConfig::new()).unwrap();
        let tx = db.get("NM_000001.1").expect("coding transcript loaded");
        let record = VcfRecord::new("chr1".into(), 649, "AAA".into(), vec!["A".into()]);
        let mut annotations = VcfToHgvsConverter::new(tx).convert(&record).unwrap();
        assert_eq!(annotations.len(), 1, "{format}");
        let mut annotation = annotations.pop().unwrap();
        assert!(annotation.is_coding, "{format}");
        assert!(!annotation.is_intronic, "{format}");
        for location in [
            "(300_*1)_*2",
            "300_(301_*2)",
            "(300_*1)_(301_*2)",
            "(300_?)_*2",
            "300_(?_*2)",
            "(?_*2)",
            "(*2_?)",
            "?_*2",
            "300_?",
            "?_301",
            "?_?",
            "(*1-?_*2)_(*4_*5)",
            "(*1_*2)_(*4_*5-?)",
            "(-5_-4)_(-2_-1+?)",
            "(-5+?_-4)_(-2_-1)",
            "*1-?_*5",
            "-5_-1+?",
        ] {
            for edit in ["del", "delinsA", "dup"] {
                let input = format!("NM_000001.1:c.{location}{edit}");
                annotation.variant = ferro_hgvs::parse_hgvs(&input).unwrap();
                assert_eq!(
                    determine_consequence(&annotation),
                    Consequence::Unknown,
                    "{format} {input}"
                );
            }
        }
    }
}

/// Classify programmatic annotations from all bounds known to lie in one UTR,
/// using transcript metadata loaded from either file format.
#[test]
fn wholly_utr_uncertain_annotation_agrees_across_formats() {
    use ferro_hgvs::vcf::{determine_consequence, Consequence, VcfRecord, VcfToHgvsConverter};

    let (gff, gtf) = two_exon_coding_transcript_files();
    for (format, file) in [("GFF3", &gff), ("GTF", &gtf)] {
        let (db, _) = load_annotations(file.path(), &LoaderConfig::new()).unwrap();
        let tx = db.get("NM_000001.1").expect("coding transcript loaded");
        let record = VcfRecord::new("chr1".into(), 649, "AAA".into(), vec!["A".into()]);
        let mut annotations = VcfToHgvsConverter::new(tx).convert(&record).unwrap();
        assert_eq!(annotations.len(), 1, "{format}");
        let mut annotation = annotations.pop().unwrap();
        assert!(annotation.is_coding, "{format}");
        assert!(!annotation.is_intronic, "{format}");
        for (location, expected) in [
            ("(*1_*2)_*5", Consequence::ThreePrimeUtr),
            ("*1_(*4_*5)", Consequence::ThreePrimeUtr),
            ("(*1_*2)_(*4_*5)", Consequence::ThreePrimeUtr),
            ("(*1_*5)", Consequence::ThreePrimeUtr),
            ("(-5_-4)_-1", Consequence::FivePrimeUtr),
            ("-5_(-2_-1)", Consequence::FivePrimeUtr),
            ("(-5_-4)_(-2_-1)", Consequence::FivePrimeUtr),
            ("(-5_-1)", Consequence::FivePrimeUtr),
            ("(*1+?_*2)_(*4_*5)", Consequence::ThreePrimeUtr),
            ("(*1_*2)_(*4_*5+?)", Consequence::ThreePrimeUtr),
            ("(-5-?_-4)_(-2_-1)", Consequence::FivePrimeUtr),
            ("(-5_-4)_(-2_-1-?)", Consequence::FivePrimeUtr),
        ] {
            for edit in ["del", "delinsA", "dup"] {
                let input = format!("NM_000001.1:c.{location}{edit}");
                annotation.variant = ferro_hgvs::parse_hgvs(&input).unwrap();
                assert_eq!(
                    determine_consequence(&annotation),
                    expected,
                    "{format} {input}"
                );
            }
        }
    }
}

/// A deletion from the stop codon into the 3' UTR gets no frame call, read
/// from GFF3 and from GTF: `c.*1` counts from the end of the CDS, so the span
/// cannot be read off the c. numbers (`c.302_*1` is two bases, not -300).
/// The deletions beside it, wholly coding or wholly 3' UTR, are controls.
#[test]
fn annotate_vcf_deletion_across_the_stop_codon_agrees_across_formats() {
    use ferro_hgvs::vcf::{
        percent_decode_info_value, InfoValue, VcfAnnotator, VcfRecord, INFO_CONSEQUENCE,
        INFO_HGVS_C,
    };

    let (gff, gtf) = two_exon_coding_transcript_files();
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();
    // (VCF POS, HGVS_C, CONSEQUENCE) for `AAA` > `A`, deleting POS+1 and POS+2.
    let cases = [
        (648, "NM_000001.1:c.301_302del", "frameshift_variant"),
        (649, "NM_000001.1:c.302_*1del", "sequence_variant"),
        (650, "NM_000001.1:c.*1_*2del", "3_prime_UTR_variant"),
    ];
    for (format, db) in [("GFF3", &db_gff), ("GTF", &db_gtf)] {
        for (pos, expected_hgvs, expected_consequence) in cases {
            let record = VcfRecord::new(
                "chr1".to_string(),
                pos,
                "AAA".to_string(),
                vec!["A".to_string()],
            );
            let annotated = VcfAnnotator::new(db).annotate(&record).unwrap();
            let get = |key: &str| match annotated.info.get(key) {
                Some(InfoValue::String(s)) => percent_decode_info_value(s),
                other => panic!("{format} {pos} {key}: got {other:?}"),
            };
            assert_eq!(get(INFO_HGVS_C), expected_hgvs, "{format} {pos}");
            assert_eq!(
                get(INFO_CONSEQUENCE),
                expected_consequence,
                "{format} {pos}"
            );
        }
    }
}

/// #2296: a record whose REF span has no representable end (a multi-base REF
/// at POS `u64::MAX`, an empty REF at POS 0) is passed through unannotated with
/// a warning, while a span ending exactly at `u64::MAX` is representable and
/// takes the ordinary no-overlap path. Both outcomes are the same whichever
/// annotation format the database was loaded from.
#[test]
fn position_overflow_passes_through_identically_across_formats() {
    use ferro_hgvs::vcf::{MultiIsoformAnnotator, VcfRecord};

    let gff = write_with_suffix(
        ".gff3",
        "##gff-version 3\n\
         chr1\t.\tgene\t100\t500\t.\t+\t.\tID=g1;Name=GENE1\n\
         chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1;Parent=g1;gene=GENE1\n\
         chr1\t.\texon\t100\t500\t.\t+\t.\tParent=tx1\n\
         chr1\t.\tCDS\t150\t450\t.\t+\t0\tParent=tx1\n\
         chr1\t.\tstop_codon\t448\t450\t.\t+\t0\tParent=tx1\n",
    );
    let gtf = write_with_suffix(
        ".gtf",
        "chr1\tHAVANA\tgene\t100\t500\t.\t+\t.\tgene_id \"g1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\ttranscript\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\"; gene_name \"GENE1\";\n\
         chr1\tHAVANA\texon\t100\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"tx1\";\n\
         chr1\tHAVANA\tCDS\t150\t450\t.\t+\t0\tgene_id \"g1\"; transcript_id \"tx1\";\n",
    );
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();

    // (record, expected warning)
    let cases = [
        (
            VcfRecord::deletion("chr1", u64::MAX, "AT"),
            format!(
                "Reference allele at 1:{} has no representable end position",
                u64::MAX
            ),
        ),
        (
            VcfRecord::new("chr1".into(), 0, String::new(), vec!["A".into()]),
            "Reference allele at 1:0 has no representable end position".to_string(),
        ),
        (
            VcfRecord::snv("chr1", u64::MAX, 'A', 'G'),
            format!("No overlapping transcripts found for 1:{0}-{0}", u64::MAX),
        ),
        (
            VcfRecord::deletion("chr1", u64::MAX - 1, "AT"),
            format!(
                "No overlapping transcripts found for 1:{}-{}",
                u64::MAX - 1,
                u64::MAX
            ),
        ),
    ];

    for db in [&db_gff, &db_gtf] {
        // The database does annotate an ordinary record, so an empty result
        // below is the overflow handling rather than an empty database.
        let ordinary = MultiIsoformAnnotator::new(db)
            .annotate(&VcfRecord::snv("chr1", 200, 'A', 'G'))
            .unwrap();
        assert_eq!(ordinary.annotation_count(), 1);

        for (vcf, warning) in &cases {
            let result = MultiIsoformAnnotator::new(db).annotate(vcf).unwrap();
            assert_eq!(result.annotation_count(), 0, "{vcf:?}");
            assert_eq!(result.warnings, vec![warning.clone()], "{vcf:?}");
        }
    }
}

/// Genomic contig identity and exact-version refusal are independent of the
/// annotation format supplying the converter's transcript context.
#[test]
fn unknown_refseq_contigs_keep_exact_identity_across_formats() {
    use ferro_hgvs::vcf::HgvsToVcfConverter;
    use ferro_hgvs::{parse_hgvs, FerroError, MultiFastaProvider};

    let (gff, gtf) = two_exon_coding_transcript_files();
    let (db_gff, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let (db_gtf, _) = load_annotations(gtf.path(), &LoaderConfig::new()).unwrap();
    for (accession, sibling) in [
        ("NC_007112.7", "NC_007112.8"),
        ("NT_167244.2", "NT_167244.3"),
        ("NW_003315947.1", "NW_003315947.2"),
    ] {
        let exact = super::issue_2342_exact_genomic_reference::indexed_reference(&[
            (accession, "GGAATTCC"),
            (sibling, "AACCGGTT"),
        ]);
        let only_sibling =
            super::issue_2342_exact_genomic_reference::indexed_reference(&[(sibling, "AACCGGTT")]);
        let exact_provider = MultiFastaProvider::from_directory(exact.path()).unwrap();
        let sibling_provider = MultiFastaProvider::from_directory(only_sibling.path()).unwrap();
        let variant = parse_hgvs(&format!("{accession}:g.3_4del")).unwrap();
        for db in [&db_gff, &db_gtf] {
            let transcript = db.get("NM_000001.1").expect("transcript loaded");
            let record = HgvsToVcfConverter::new(transcript, &exact_provider)
                .convert(&variant)
                .unwrap()
                .record;
            assert_eq!(record.chrom, accession);
            assert_eq!(record.pos, 2);
            assert_eq!(record.reference, "GAA");
            assert_eq!(record.alternate, vec!["G".to_string()]);
            let start = record.pos as usize - 1;
            let source = "GGAATTCC";
            assert_eq!(
                format!(
                    "{}{}{}",
                    &source[..start],
                    record.alternate[0],
                    &source[start + record.reference.len()..]
                ),
                "GGTTCC",
                "deleting positions 3-4 must remove the two A bases"
            );
            let refused = HgvsToVcfConverter::new(transcript, &sibling_provider).convert(&variant);
            assert!(
                matches!(&refused, Err(FerroError::GenomicReferenceNotAvailable { contig, .. }) if contig == accession),
                "{accession}: {refused:?}"
            );
        }
    }
}
