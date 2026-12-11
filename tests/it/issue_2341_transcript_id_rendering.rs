//! `VcfToHgvsConverter` writes the transcript ID it was given as the
//! reference of a `c.`/`n.` description, and refuses an ID it cannot write
//! (#2341).
//!
//! The converter used to rebuild an `Accession` by splitting the ID on `.`
//! and `_` itself, which renamed every ID that was not `PREFIX_NNN.V`: `tx1`
//! became `tx1_`, `ENST00000000001.1_PAR_Y` lost its version and suffix and
//! so rendered exactly like a different transcript, and `U43746.1` and
//! `ENSMUST00000000001.2` became `U43746_.1` and `ENSMUST00000000001_.2`.
//! The accession is now the one ferro's own parser reads from the ID. An ID
//! the parser does not read as an accession at all is written verbatim; an
//! ID it reads as a *different* accession (`NM_000088.03` reads as
//! `NM_000088.3`) is refused, and the CLI reports the refusal on stderr.
//!
//! The gene selector follows the crate's `Display` policy, as it does for
//! `NM_`/`ENST` IDs: a transcript-class accession (RefSeq, any Ensembl
//! species, LRG transcript) drops it, a custom one keeps it.
//!
//! Each GFF here is built in memory: two-exon transcripts with exon 1 at
//! 1001-1100, exon 2 at 2001-2100, and (when coding) the CDS starting at
//! 1050, so position 1050 is `c.1`/`n.50` and position 1500 is
//! `c.51+400`/`n.100+400`.

use super::common::{run_ferro_stdin, write_with_suffix};
use std::collections::BTreeMap;

use ferro_hgvs::error_handling::ErrorConfig;
use ferro_hgvs::hgvs::parser::parse_hgvs_with_config;
use ferro_hgvs::parse_hgvs;
use ferro_hgvs::reference::annotation::{load_annotations, LoaderConfig};
use ferro_hgvs::vcf::{VcfRecord, VcfToHgvsConverter};
use tempfile::NamedTempFile;

/// One transcript: contig, ID, gene, whether it has a CDS.
struct Tx {
    contig: &'static str,
    id: &'static str,
    gene: &'static str,
    coding: bool,
}

const TRANSCRIPTS: &[Tx] = &[
    Tx {
        contig: "NC_000021.9",
        id: "tx1",
        gene: "g1",
        coding: true,
    },
    Tx {
        contig: "NC_000021.9",
        id: "ncx",
        gene: "g5",
        coding: false,
    },
    Tx {
        contig: "NC_000021.9",
        id: "U43746.1",
        gene: "g3",
        coding: true,
    },
    Tx {
        contig: "NC_000021.9",
        id: "ENSMUST00000000001.2",
        gene: "g4",
        coding: true,
    },
    Tx {
        contig: "NC_000021.9",
        id: "NM_000088.3",
        gene: "COL1A1",
        coding: true,
    },
    Tx {
        contig: "NC_000021.9",
        id: "ENST00000367770.5",
        gene: "G6",
        coding: true,
    },
    // The PAR copy on chrY and its chrX twin: same stable ID and version,
    // told apart only by the `_PAR_Y` suffix.
    Tx {
        contig: "NC_000023.11",
        id: "ENST00000000001.1",
        gene: "g2",
        coding: true,
    },
    Tx {
        contig: "NC_000024.10",
        id: "ENST00000000001.1_PAR_Y",
        gene: "g2",
        coding: true,
    },
];

/// `(contig, transcript ID, position) -> expected description`.
const EXPECTED: &[(&str, &str, u64, &str)] = &[
    // A custom ID keeps its gene selector (`admits_gene_selector`).
    ("NC_000021.9", "tx1", 1050, "tx1(g1):c.1A>G"),
    ("NC_000021.9", "tx1", 1500, "tx1(g1):c.51+400A>G"),
    ("NC_000021.9", "ncx", 1050, "ncx(g5):n.50A>G"),
    ("NC_000021.9", "ncx", 1500, "ncx(g5):n.100+400A>G"),
    ("NC_000021.9", "U43746.1", 1050, "U43746.1(g3):c.1A>G"),
    (
        "NC_000021.9",
        "U43746.1",
        1500,
        "NC_000021.9(U43746.1):c.51+400A>G",
    ),
    // A mouse Ensembl transcript is a transcript reference, like ENST.
    (
        "NC_000021.9",
        "ENSMUST00000000001.2",
        1050,
        "ENSMUST00000000001.2:c.1A>G",
    ),
    (
        "NC_000021.9",
        "ENSMUST00000000001.2",
        1500,
        "NC_000021.9(ENSMUST00000000001.2):c.51+400A>G",
    ),
    // Unchanged.
    ("NC_000021.9", "NM_000088.3", 1050, "NM_000088.3:c.1A>G"),
    (
        "NC_000021.9",
        "NM_000088.3",
        1500,
        "NC_000021.9(NM_000088.3):c.51+400A>G",
    ),
    (
        "NC_000021.9",
        "ENST00000367770.5",
        1050,
        "ENST00000367770.5:c.1A>G",
    ),
    (
        "NC_000021.9",
        "ENST00000367770.5",
        1500,
        "NC_000021.9(ENST00000367770.5):c.51+400A>G",
    ),
    (
        "NC_000023.11",
        "ENST00000000001.1",
        1050,
        "ENST00000000001.1:c.1A>G",
    ),
    (
        "NC_000023.11",
        "ENST00000000001.1",
        1500,
        "NC_000023.11(ENST00000000001.1):c.51+400A>G",
    ),
    // Not an accession ferro's parser reads, so written verbatim; as an
    // unclassified reference it keeps its selector.
    (
        "NC_000024.10",
        "ENST00000000001.1_PAR_Y",
        1050,
        "ENST00000000001.1_PAR_Y(g2):c.1A>G",
    ),
    (
        "NC_000024.10",
        "ENST00000000001.1_PAR_Y",
        1500,
        "ENST00000000001.1_PAR_Y(g2):c.51+400A>G",
    ),
];

/// The GFF3 text for `txs`.
fn gff_text(txs: &[&Tx]) -> String {
    let mut gff = String::from("##gff-version 3\n");
    for tx in txs {
        let (c, id, gene) = (tx.contig, tx.id, tx.gene);
        let kind = if tx.coding { "mRNA" } else { "ncRNA" };
        gff.push_str(&format!(
            "{c}\t.\t{kind}\t1001\t2100\t.\t+\t.\tID={id};gene={gene}\n\
             {c}\t.\texon\t1001\t1100\t.\t+\t.\tParent={id}\n\
             {c}\t.\texon\t2001\t2100\t.\t+\t.\tParent={id}\n"
        ));
        if tx.coding {
            gff.push_str(&format!(
                "{c}\t.\tCDS\t1050\t1100\t.\t+\t0\tParent={id}\n\
                 {c}\t.\tCDS\t2001\t2081\t.\t+\t0\tParent={id}\n"
            ));
        }
    }
    gff
}

fn gff_file(txs: &[&Tx]) -> NamedTempFile {
    write_with_suffix(".gff3", &gff_text(txs))
}

fn all_transcripts() -> Vec<&'static Tx> {
    TRANSCRIPTS.iter().collect()
}

fn record(contig: &str, pos: u64) -> VcfRecord {
    VcfRecord::new(contig.into(), pos, "A".into(), vec!["G".into()])
}

/// The accession a description reads back as under the default parser,
/// rendered. Strict and lenient parsing are checked to read the same
/// reference whenever they accept it; strict may refuse where the default
/// accepts (a bare intronic transcript position, W4007, which #2345 handles),
/// and that is a refusal, not a different reference.
fn reparsed_accession(description: &str, expected_context: Option<&str>) -> Result<String, String> {
    let default = parse_hgvs(description).map_err(|e| e.to_string());
    for config in [ErrorConfig::strict(), ErrorConfig::lenient()] {
        if let Ok(moded) = parse_hgvs_with_config(description, config) {
            assert_eq!(
                moded.result.accession(),
                default.as_ref().ok().and_then(|v| v.accession()),
                "{description}: strict/lenient read a different reference"
            );
            assert_eq!(
                moded.result.gene_symbol(),
                default.as_ref().ok().and_then(|v| v.gene_symbol()),
                "{description}: strict/lenient read a different gene"
            );
        }
    }
    let variant = default?;
    let accession = variant.accession().ok_or("no accession")?;
    assert_eq!(
        accession
            .genomic_context
            .as_ref()
            .map(|a| a.full())
            .as_deref(),
        expected_context,
        "{description}"
    );
    assert!(accession.assembly.is_none(), "{description}");
    let expected_gene = if expected_context.is_some() || accession.is_transcript_reference() {
        None
    } else {
        TRANSCRIPTS
            .iter()
            .find(|tx| tx.id == accession.full())
            .map(|tx| tx.gene)
    };
    assert_eq!(variant.gene_symbol(), expected_gene, "{description}");
    Ok(accession.transcript_accession())
}

#[test]
fn the_converter_writes_each_transcript_id_as_loaded() {
    let gff = gff_file(&all_transcripts());
    let (db, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    for &(contig, id, pos, expected) in EXPECTED {
        let tx = db.get(id).unwrap_or_else(|| panic!("{id} loaded"));
        let annotations = VcfToHgvsConverter::new(tx)
            .convert(&record(contig, pos))
            .unwrap_or_else(|e| panic!("{id} {pos}: {e}"));
        assert_eq!(annotations.len(), 1, "{id} {pos}");
        assert_eq!(annotations[0].hgvs_string(), expected, "{id} {pos}");
        assert_eq!(
            annotations[0].transcript_accession.as_deref(),
            Some(id),
            "{id} {pos}"
        );
    }
}

/// Every description the converter writes reads back with the loaded ID as
/// its reference, or does not read back at all. It never reads back as a
/// different accession.
#[test]
fn every_description_reads_back_as_the_loaded_id_or_not_at_all() {
    for &(contig, id, _, expected) in EXPECTED {
        let context = expected.starts_with("NC_").then_some(contig);
        match reparsed_accession(expected, context) {
            Ok(accession) => assert_eq!(accession, id, "{expected}"),
            Err(e) => assert_eq!(
                id, "ENST00000000001.1_PAR_Y",
                "{expected} does not read back: {e}"
            ),
        }
    }
}

/// An ID ferro's parser reads as a different accession, or whose `(` would
/// read as a gene selector, is refused rather than written as that other
/// reference: `NM_000088.03` used to come out as `NM_000088.3:c.1A>G`.
#[test]
fn an_id_that_would_name_another_reference_is_refused() {
    for (id, reason) in [
        ("NM_000088.03", "reads back as 'NM_000088.3'"),
        ("LRG_199t1.1", "reads back as 'LRG_199t1'"),
        ("tx(1)", "contains '('"),
    ] {
        let tx = Tx {
            contig: "NC_000021.9",
            id,
            gene: "g1",
            coding: true,
        };
        let gff = gff_file(&[&tx]);
        let (db, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
        let loaded = db.get(id).unwrap_or_else(|| panic!("{id} loaded"));
        let err = VcfToHgvsConverter::new(loaded)
            .convert(&record("NC_000021.9", 1050))
            .expect_err(id)
            .to_string();
        assert!(err.contains(&format!("'{id}'")), "{id}: {err}");
        assert!(err.contains(reason), "{id}: {err}");
    }
}

/// Verbatim IDs are not corrected by the writer. Lenient parsing remains an
/// explicit opt-in correction, outside the default read-back guarantee.
#[test]
fn lowercase_prefix_is_written_verbatim_and_only_lenient_parsing_corrects_it() {
    let tx = Tx {
        contig: "NC_000021.9",
        id: "nm_000088.3",
        gene: "g1",
        coding: true,
    };
    let gff = gff_file(&[&tx]);
    let (db, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
    let annotations = VcfToHgvsConverter::new(db.get(tx.id).unwrap())
        .convert(&record(tx.contig, 1050))
        .unwrap();
    let description = annotations[0].hgvs_string();
    assert_eq!(description, "nm_000088.3(g1):c.1A>G");
    let default = parse_hgvs(&description).unwrap();
    let default_acc = default.accession().unwrap();
    assert_eq!(default_acc.full(), tx.id);
    assert_eq!(default_acc.genomic_context, None);
    assert_eq!(default_acc.assembly, None);
    assert_eq!(default.gene_symbol(), Some("g1"));
    assert!(parse_hgvs_with_config(&description, ErrorConfig::strict()).is_err());
    let parsed = parse_hgvs_with_config(&description, ErrorConfig::lenient()).unwrap();
    let acc = parsed.result.accession().unwrap();
    assert_eq!(acc.full(), "NM_000088.3");
    assert_eq!(acc.genomic_context, None);
    assert_eq!(acc.assembly, None);
    assert_eq!(parsed.result.gene_symbol(), Some("g1"));
    assert!(parsed
        .warnings
        .iter()
        .any(|w| w.error_type == ferro_hgvs::error_handling::ErrorType::LowercaseAccessionPrefix));
}

/// The selector is part of the written reference, not just metadata. Keep
/// Display's selector policy, but refuse a selector that changes the reference.
#[test]
fn ambiguous_gene_selectors_are_refused_in_coding_and_noncoding_output() {
    for (id, gene, reading) in [
        ("tx1", "AL627309.1", "tx1(AL627309.1)"),
        ("STRG.1.1", "STRG.1", "STRG.1.1(STRG.1)"),
        ("U43746.1", "AC004556.1", "U43746.1(AC004556.1)"),
        ("rna-NM_000088.3", "Z98884.1", "rna-NM_000088.3(Z98884.1)"),
        ("tx2", "NM_000088.3", "tx2(NM_000088.3)"),
        ("hg19", "g", "hg19(g)"),
        ("GRCh38", "g", "GRCh38(g)"),
    ] {
        for coding in [true, false] {
            let tx = Tx {
                contig: "NC_000021.9",
                id,
                gene,
                coding,
            };
            let gff = gff_file(&[&tx]);
            let (db, _) = load_annotations(gff.path(), &LoaderConfig::new()).unwrap();
            let loaded = db.get(id).unwrap();
            assert_eq!(loaded.gene_symbol.as_deref(), Some(gene));
            // Pin the parser's actual alternate reading in every mode.
            let axis = if coding { "c.1" } else { "n.50" };
            let ambiguous = format!("{id}({gene}):{axis}A>G");
            let default = parse_hgvs(&ambiguous).unwrap();
            let acc = default.accession().unwrap();
            assert_eq!(acc.full(), reading);
            assert_eq!(default.gene_symbol(), None);
            if matches!(id, "hg19" | "GRCh38") {
                assert_eq!(acc.assembly.as_deref(), Some(id));
                assert_eq!(acc.genomic_context, None);
            } else {
                assert_eq!(
                    acc.genomic_context
                        .as_ref()
                        .map(|outer| outer.full())
                        .as_deref(),
                    Some(id)
                );
                assert_eq!(acc.transcript_accession(), gene);
                assert_eq!(acc.assembly, None);
            }
            for config in [ErrorConfig::strict(), ErrorConfig::lenient()] {
                let parsed = parse_hgvs_with_config(&ambiguous, config).unwrap().result;
                assert_eq!(parsed.accession(), Some(acc));
                assert_eq!(parsed.gene_symbol(), None);
            }
            let err = VcfToHgvsConverter::new(loaded)
                .convert(&record(tx.contig, 1050))
                .expect_err(&ambiguous)
                .to_string();
            assert!(err.contains(&format!("transcript ID '{id}'")), "{err}");
            assert!(err.contains("gene selector"), "{err}");
            assert!(err.contains(reading), "{err}");
        }
    }
}

/// `ferro vcf-to-hgvs --gff` on `vcf`; returns `(stdout, stderr)` after
/// asserting the run succeeded.
fn vcf_to_hgvs_cli(gff: &NamedTempFile, vcf: &str, format: &str) -> (String, String) {
    let args: Vec<&std::ffi::OsStr> = ["vcf-to-hgvs", "-i", "-", "-f", format, "--gff"]
        .into_iter()
        .map(std::ffi::OsStr::new)
        .chain(std::iter::once(gff.path().as_os_str()))
        .collect();
    let out = run_ferro_stdin(&args, vcf);
    let (stdout, stderr) = (
        String::from_utf8(out.stdout).unwrap(),
        String::from_utf8(out.stderr).unwrap(),
    );
    assert!(out.status.success(), "ferro failed: {stderr}");
    (stdout, stderr)
}

#[test]
fn the_cli_writes_each_transcript_id_as_loaded() {
    let gff = gff_file(&all_transcripts());
    let mut vcf = String::new();
    for contig in ["NC_000021.9", "NC_000023.11", "NC_000024.10"] {
        for pos in [1050, 1500] {
            vcf.push_str(&format!("{contig}\t{pos}\t.\tA\tG\t.\tPASS\t.\n"));
        }
    }
    let (stdout, stderr) = vcf_to_hgvs_cli(&gff, &vcf, "json");
    // The loader's summary line (the CDS stop codon is assumed) is the only
    // stderr output: no transcript is refused.
    assert!(
        !stderr.contains("WARNING") && !stderr.contains("ERROR"),
        "{stderr}"
    );
    let got: BTreeMap<String, Vec<String>> =
        stdout
            .lines()
            .fold(BTreeMap::new(), |mut acc: BTreeMap<_, Vec<_>>, line| {
                let v: serde_json::Value = serde_json::from_str(line).unwrap();
                if let Some(tx) = v.get("transcript").and_then(|t| t.as_str()) {
                    acc.entry(tx.to_string())
                        .or_default()
                        .push(v["hgvs"].as_str().unwrap().to_string());
                }
                acc
            });
    let mut want: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for &(_, id, _, expected) in EXPECTED {
        want.entry(id.to_string())
            .or_default()
            .push(expected.to_string());
    }
    assert_eq!(got, want, "{stdout}");
}

/// The refusal reaches the CLI as a per-transcript warning, the way any
/// other transcript that cannot be annotated is reported; the genomic line
/// and the other transcripts are unaffected.
#[test]
fn the_cli_reports_a_refused_id_on_stderr() {
    let refused = Tx {
        contig: "NC_000021.9",
        id: "NM_000088.03",
        gene: "g1",
        coding: true,
    };
    let gff = gff_file(&[&TRANSCRIPTS[0], &refused]);
    let (stdout, stderr) =
        vcf_to_hgvs_cli(&gff, "NC_000021.9\t1050\t.\tA\tG\t.\tPASS\t.\n", "text");
    assert_eq!(
        stdout, "NC_000021.9:1050 A/G -> NC_000021.9:g.1050A>G\n  tx1 (g1) -> tx1(g1):c.1A>G\n",
        "{stdout}"
    );
    assert!(
        stderr.contains("WARNING: NC_000021.9:1050") && stderr.contains("NM_000088.03"),
        "{stderr}"
    );
    assert!(stderr.contains("reads back as 'NM_000088.3'"), "{stderr}");
}
