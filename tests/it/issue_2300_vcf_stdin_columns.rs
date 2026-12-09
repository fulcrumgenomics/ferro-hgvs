//! `ferro annotate-vcf` writes the same VCF whether it reads stdin or a file,
//! and that VCF carries the input's QUAL, FILTER, INFO, FORMAT and sample
//! columns and its meta-lines (#2300).
//!
//! The stdin path parsed each data line with the five-column
//! `parse_vcf_line_with_build`, so QUAL became `.`, FILTER became `PASS`, the
//! input's INFO was dropped and FORMAT and the sample columns were lost, while
//! the passed-through `#CHROM` line still declared them. The file path kept the
//! columns but wrote a fixed eight-column `#CHROM` line and dropped the input's
//! `##FILTER`/`##INFO`/`##FORMAT` definitions. Both paths wrote a missing
//! FILTER (`.`) as `PASS`. `vcf::BatchProcessor::process_stream` had the stdin
//! path's column loss.
//!
//! `annotate-vcf` now parses only CHROM, POS, ID, REF and ALT and writes every
//! other column back byte for byte, adding the annotation to the INFO column.
//! The records below carry the values a typed reader would change: a float
//! with no exact binary form (`AF=0.1`), a comma list of a key the header does
//! not define (`AC=3,4`), a missing list element (`AF=0.1,.`), a missing value
//! (`DP=.`), a value that does not match its header type (`DP=abc`), a QUAL
//! that is not a number, a record annotated before, and three sample columns.

use std::io::Write;

use crate::common::cli::run_ferro;
use ferro_hgvs::reference::annotation::{load_annotations, LoaderConfig};
use ferro_hgvs::vcf::{
    BatchConfig, BatchProcessor, BatchStats, INFO_ANN, INFO_CONSEQUENCE, INFO_GENE, INFO_HGVS_C,
    INFO_HGVS_P, INFO_TRANSCRIPT, VCF_FILEFORMAT_LINE,
};
use ferro_hgvs::FerroError;
use tempfile::NamedTempFile;

const MICRO_GFF: &str = "tests/fixtures/annotation/refseq_chr21_micro.gff3";

/// The input's meta-lines, which the output must keep.
const META: [&str; 7] = [
    "##FILTER=<ID=LowQual,Description=\"low\">",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"allele frequency\">",
    "##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"somatic\">",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"depth\">",
    "##source=issue-2300",
];

const CHROM_LINE: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3";

/// Every INFO key the output header defines as the annotator's: an input
/// entry with one of these keys is removed.
const ANNOTATION_KEYS: [&str; 6] = [
    INFO_HGVS_C,
    INFO_HGVS_P,
    INFO_GENE,
    INFO_CONSEQUENCE,
    INFO_TRANSCRIPT,
    INFO_ANN,
];

/// The annotation `annotate-vcf` adds to every record below.
const ANNOTATION: &str =
    "CONSEQUENCE=non_coding_transcript_variant;HGVS_C=NR_027228.1:n.269T>C;TRANSCRIPT=NR_027228.1";

/// `NC_000021.9:5016910` lies in an exon of `NR_027228.1` (minus strand) in the
/// micro chr21 GFF, so each record gets one transcript annotation. Each pair
/// is (QUAL, FILTER, INFO, FORMAT and samples).
const RECORDS: [(&str, &str, &str, &str); 7] = [
    ("50", "LowQual", "DP=10", "GT:DP\t0/1:7\t1/1:3\t0/0:1"),
    (".", ".", ".", "GT:DP\t./.:.\t0|1:4\t.:."),
    (
        "12.5",
        "PASS",
        "AF=0.5;SOMATIC",
        "GT:DP\t0/1:9\t0/0:2\t0/1:5",
    ),
    (
        "30",
        "PASS",
        "AF=0.1;AC=3,4;DP=.",
        "GT:DP:AD\t0/1:.:3,4\t0/0:2:1,.\t./.:.:.",
    ),
    (
        "50",
        "LowQual",
        "DP=abc;AF=0.1,.",
        "GT:DP\t0/1:7\t1/1:3\t0/0:1",
    ),
    ("q30", "PASS", "DP=1", "GT:DP\t0/1:7\t1/1:3\t0/0:1"),
    (
        "40",
        "PASS",
        "HGVS_C=old;DP=3;GENE=X",
        "GT:DP\t0/1:7\t1/1:3\t0/0:1",
    ),
];

const POS: &str = "NC_000021.9\t5016910";

/// The input data lines.
fn records() -> Vec<String> {
    RECORDS
        .iter()
        .enumerate()
        .map(|(i, (qual, filter, info, samples))| {
            format!("{POS}\tv{i}\tA\tG\t{qual}\t{filter}\t{info}\t{samples}")
        })
        .collect()
}

/// The INFO column `annotate-vcf` writes for an input INFO column: every
/// annotation key the input has is removed, and the annotation replaces a
/// missing INFO or is appended.
fn annotated_info(info: &str) -> String {
    let kept: Vec<&str> = info
        .split(';')
        .filter(|e| *e != "." && !ANNOTATION_KEYS.contains(&e.split('=').next().unwrap()))
        .collect();
    if kept.is_empty() {
        ANNOTATION.to_string()
    } else {
        format!("{};{ANNOTATION}", kept.join(";"))
    }
}

/// The data lines `annotate-vcf` must write, in input order: each input line
/// with only its INFO column changed.
fn expected_data_lines() -> Vec<String> {
    RECORDS
        .iter()
        .enumerate()
        .map(|(i, (qual, filter, info, samples))| {
            let info = annotated_info(info);
            format!("{POS}\tv{i}\tA\tG\t{qual}\t{filter}\t{info}\t{samples}")
        })
        .collect()
}

/// The whole input VCF: `##fileformat`, the meta-lines, `#CHROM`, the records.
fn input_vcf() -> String {
    let mut lines = vec!["##fileformat=VCFv4.2".to_string()];
    lines.extend(META.iter().map(|l| l.to_string()));
    lines.push(CHROM_LINE.to_string());
    lines.extend(records());
    lines.join("\n") + "\n"
}

fn write_vcf(content: &str) -> NamedTempFile {
    let mut tf = tempfile::Builder::new().suffix(".vcf").tempfile().unwrap();
    tf.write_all(content.as_bytes()).unwrap();
    tf.flush().unwrap();
    tf
}

/// Run `ferro annotate-vcf -i <input> <extra>` and return stdout and stderr.
fn annotate_vcf(input: &str, stdin: Option<&str>, extra: &[&str]) -> (String, String) {
    let mut args = vec!["annotate-vcf", "-i", input, "--gff", MICRO_GFF, "-o", "-"];
    args.extend_from_slice(extra);
    let out = run_ferro(&args, stdin);
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(
        out.status.success(),
        "annotate-vcf {args:?} failed:\n{stderr}"
    );
    (String::from_utf8(out.stdout).unwrap(), stderr)
}

/// Annotate `input` from stdin, from a file and from a file with two workers,
/// assert the three outputs (stdout and stderr) are byte-identical, and
/// return stdout.
fn annotate_on_every_path(input: &str) -> String {
    let vcf = write_vcf(input);
    let path = vcf.path().to_str().unwrap();
    let from_stdin = annotate_vcf("-", Some(input), &[]);
    let from_file = annotate_vcf(path, None, &[]);
    let from_file_parallel = annotate_vcf(path, None, &["-j", "2"]);
    let from_stdin_parallel = annotate_vcf("-", Some(input), &["-j", "2"]);
    assert_eq!(from_stdin, from_file);
    assert_eq!(from_file, from_file_parallel);
    assert_eq!(from_stdin, from_stdin_parallel);
    from_stdin.0
}

fn data_lines(vcf: &str) -> Vec<&str> {
    vcf.lines().filter(|l| !l.starts_with('#')).collect()
}

/// The header lines an annotated VCF of `input_header` must start with:
/// `##fileformat`, the annotation INFO definitions, then the input's header
/// lines less its `##fileformat` line, in order.
fn expected_header(input_header: &[&str]) -> Vec<String> {
    let mut header = vec![VCF_FILEFORMAT_LINE.to_string()];
    header.extend([
        "##INFO=<ID=HGVS_C,Number=.,Type=String,Description=\"HGVS coding notation\">".to_string(),
        "##INFO=<ID=HGVS_P,Number=.,Type=String,Description=\"HGVS protein notation\">".to_string(),
        "##INFO=<ID=GENE,Number=.,Type=String,Description=\"Gene symbol\">".to_string(),
        "##INFO=<ID=CONSEQUENCE,Number=.,Type=String,Description=\"Variant consequence (SO terms)\">".to_string(),
        "##INFO=<ID=TRANSCRIPT,Number=.,Type=String,Description=\"Transcript accession\">".to_string(),
        "##INFO=<ID=ANN,Number=.,Type=String,Description=\"Functional annotations (VEP format)\">".to_string(),
    ]);
    header.extend(
        input_header
            .iter()
            .filter(|l| !l.starts_with("##fileformat="))
            .map(|l| l.to_string()),
    );
    header
}

/// The output is a well-formed VCF that keeps the input's header exactly:
/// the generated lines, the input's meta-lines and its `#CHROM` line, once
/// each and in order, and data lines with as many columns as `#CHROM`
/// declares.
fn assert_well_formed(vcf: &str, what: &str) {
    let header: Vec<&str> = vcf.lines().filter(|l| l.starts_with('#')).collect();
    let input_header: Vec<&str> = META.iter().copied().chain([CHROM_LINE]).collect();
    assert_eq!(header, expected_header(&input_header), "{what}:\n{vcf}");
    let columns = CHROM_LINE.split('\t').count();
    for line in data_lines(vcf) {
        assert_eq!(line.split('\t').count(), columns, "{what}: {line}");
    }
}

/// The issue's acceptance: every column survives on both input paths, as
/// written, the outputs are byte-identical, and the header matches the data
/// lines.
#[test]
fn annotate_vcf_stdin_and_file_keep_every_column_identically() {
    let out = annotate_on_every_path(&input_vcf());
    assert_eq!(data_lines(&out), expected_data_lines());
    assert_well_formed(&out, "annotate-vcf");
}

/// Headerless input, which the stdin path has always accepted, works on both
/// paths and keeps the columns as written, comma lists included. The header
/// is `##fileformat` and the annotation INFO definitions only: there is no
/// `#CHROM` line to pass through.
#[test]
fn annotate_vcf_headerless_input_keeps_every_column() {
    let out = annotate_on_every_path(&(records().join("\n") + "\n"));
    assert_eq!(data_lines(&out), expected_data_lines());
    let header: Vec<&str> = out.lines().filter(|l| l.starts_with('#')).collect();
    assert_eq!(header, expected_header(&[]));
}

/// Annotating an annotated VCF changes nothing: the annotation keys are
/// replaced, not repeated, and their definitions are not duplicated.
#[test]
fn annotate_vcf_reannotation_is_a_no_op() {
    let once = annotate_on_every_path(&input_vcf());
    let twice = annotate_on_every_path(&once);
    assert_eq!(twice, once);
}

/// A header that does not parse as a VCF header (here a malformed `##INFO`
/// line) is passed through like any other: annotation reads no definitions,
/// so both paths accept it and keep its records' columns.
#[test]
fn annotate_vcf_passes_an_unparseable_header_through() {
    let input = format!(
        "##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1>\n{CHROM_LINE}\n{}\n",
        records()[0]
    );
    let out = annotate_on_every_path(&input);
    let header: Vec<&str> = out.lines().filter(|l| l.starts_with('#')).collect();
    assert_eq!(
        header,
        expected_header(&["##INFO=<ID=DP,Number=1>", CHROM_LINE]),
        "{out}"
    );
    assert_eq!(data_lines(&out), expected_data_lines()[..1]);
}

/// The library's `BatchProcessor::process_stream` writes typed records,
/// every column kept. Typed values keep their meaning, not their text (QUAL
/// as an `f32`, INFO in key order), so the records here use values whose
/// text is already canonical: CHROM through FILTER and FORMAT and the
/// samples come back as written, and the INFO entries as written plus the
/// annotation. A line the typed reader rejects (QUAL `q30`) is written back
/// as read with the annotation, as `annotate-vcf` writes it.
#[test]
fn batch_processor_process_stream_keeps_every_column() {
    let (db, _) = load_annotations(MICRO_GFF, &LoaderConfig::new()).unwrap();
    let mut processor = BatchProcessor::new(&db).with_config(BatchConfig::new().with_batch_size(2));
    let mut output = Vec::new();
    processor
        .process_stream(input_vcf().as_bytes(), &mut output)
        .unwrap();
    let out = String::from_utf8(output).unwrap();
    assert_well_formed(&out, "BatchProcessor");

    // Sorted rather than a set, so a repeated entry is not hidden.
    let entries = |info: &str| -> Vec<String> {
        let mut entries: Vec<String> = info
            .split(';')
            .filter(|e| *e != ".")
            .map(str::to_string)
            .collect();
        entries.sort();
        entries
    };
    let written = data_lines(&out);
    let expected = expected_data_lines();
    assert_eq!(written.len(), expected.len());
    for (written, expected) in written.iter().zip(&expected) {
        let w: Vec<&str> = written.split('\t').collect();
        let e: Vec<&str> = expected.split('\t').collect();
        assert_eq!(w[..7], e[..7], "{written}");
        assert_eq!(w[8..], e[8..], "{written}");
        assert_eq!(entries(w[7]), entries(e[7]), "{written}");
    }
    assert_eq!(written[5], expected[5]);
}

/// Run `BatchProcessor::process_stream` over `input` with the micro GFF.
fn process_stream(input: &str, config: BatchConfig) -> Result<(String, BatchStats), FerroError> {
    let (db, _) = load_annotations(MICRO_GFF, &LoaderConfig::new()).unwrap();
    let mut processor = BatchProcessor::new(&db).with_config(config);
    let mut output = Vec::new();
    let stats = processor.process_stream(input.as_bytes(), &mut output)?;
    Ok((String::from_utf8(output).unwrap(), stats))
}

#[test]
fn review_short_rows_match_header_width_on_every_path() {
    for width in [8, 10, 12] {
        let header = CHROM_LINE
            .split('\t')
            .take(width)
            .collect::<Vec<_>>()
            .join("\t");
        let mut rows = vec![
            format!("{POS}\t.\tA\tG"),
            "NC_000021.9\t1\t.\tA\tG\t30\tPASS\t.".to_string(),
            format!("{POS}\t.\tA\tG\tq30\tPASS\t."),
        ];
        if width > 8 {
            rows.push(format!("{POS}\t.\tA\tG\t.\tPASS\tDP=3\tGT:DP"));
            rows.push(format!("{POS}\t.\tA\tG\t.\tPASS\tDP=3\tGT:DP\t0/1:7"));
        }
        let input = format!("##fileformat=VCFv4.2\n{header}\n{}\n", rows.join("\n"));
        let cli = annotate_on_every_path(&input);
        let (batch, stats) = process_stream(&input, BatchConfig::new()).unwrap();
        assert_eq!(stats.total, rows.len());
        for output in [&cli, &batch] {
            let written = data_lines(output);
            assert_eq!(written.len(), rows.len());
            assert!(output.lines().any(|line| line == header));
            for (row, original) in written.iter().zip(&rows) {
                let cols = row.split('\t').collect::<Vec<_>>();
                let mut expected = original.split('\t').collect::<Vec<_>>();
                expected.resize(width, ".");
                assert_eq!(cols.len(), width, "{row}");
                assert_eq!(cols[..7], expected[..7], "{row}");
                assert_eq!(cols[8..], expected[8..], "{row}");
                let info = if expected[1] == "1" {
                    expected[7].to_string()
                } else {
                    annotated_info(expected[7])
                };
                let entries = |info: &str| {
                    let mut entries = info.split(';').map(str::to_string).collect::<Vec<_>>();
                    entries.sort();
                    entries
                };
                assert_eq!(entries(cols[7]), entries(&info), "{row}");
            }
        }
    }
}

/// Compare the complete retained row payload and every INFO entry, preserving
/// multiplicity rather than hiding duplicate keys in a map or set.
fn assert_annotated_row(written: &str, original: &str, annotation: &str) {
    let actual = written.split('\t').collect::<Vec<_>>();
    let expected = original.split('\t').collect::<Vec<_>>();
    assert_eq!(actual.len(), expected.len(), "{written}");
    assert_eq!(actual[..7], expected[..7], "{written}");
    assert_eq!(actual[8..], expected[8..], "{written}");
    let mut actual_info = actual[7].split(';').collect::<Vec<_>>();
    let mut expected_info = expected[7]
        .split(';')
        .filter(|entry| !matches!(*entry, "" | "."))
        .chain(annotation.split(';'))
        .collect::<Vec<_>>();
    actual_info.sort_unstable();
    expected_info.sort_unstable();
    assert_eq!(actual_info, expected_info, "{written}");
}

/// Check the CLI's malformed-row contract on stdin/file and serial/parallel
/// paths: retain the bad row, annotate the complete good row, then fail.
fn assert_cli_unparsed_then_annotated(input: &str, bad: &str, good: &str, diagnostic: &str) {
    let file = write_vcf(input);
    for from_stdin in [false, true] {
        for workers in ["1", "2"] {
            let output = run_ferro(
                &[
                    "annotate-vcf",
                    "-i",
                    if from_stdin {
                        "-"
                    } else {
                        file.path().to_str().unwrap()
                    },
                    "--gff",
                    MICRO_GFF,
                    "-j",
                    workers,
                ],
                from_stdin.then_some(input),
            );
            let stderr = String::from_utf8(output.stderr).unwrap();
            assert!(
                !output.status.success(),
                "stdin={from_stdin} workers={workers}: {input}"
            );
            assert!(
                stderr.contains("1 VCF record(s) could not be parsed"),
                "{stderr}"
            );
            assert!(stderr.contains(diagnostic), "{diagnostic}: {stderr}");
            assert_eq!(
                stderr
                    .lines()
                    .filter(|line| line.starts_with("WARNING (line"))
                    .count(),
                1,
                "{stderr}"
            );
            let stdout = String::from_utf8(output.stdout).unwrap();
            let rows = data_lines(&stdout);
            assert_eq!(rows.len(), 2, "{stdout}");
            assert_eq!(rows[0], bad, "{stdout}");
            assert_annotated_row(rows[1], good, ANNOTATION);
        }
    }
}

/// Reject malformed GT in the first or a later sample, without letting a
/// preceding valid/empty sample hide it or a header-width error stand in for it.
#[test]
fn review_cli_malformed_genotypes_fail_after_later_records_are_written() {
    for genotype in [
        "0/", "/", "|", "0//1", "0||1", "0|/1", "-1/0", "a/1", "\u{e9}/1", "0/1/",
    ] {
        for (format, bad_sample, valid_sample) in [
            ("GT:DP", format!("{genotype}:7"), "0/1:7"),
            ("DP:GT", format!("7:{genotype}"), "7:0/1"),
        ] {
            for prefix in [None, Some(valid_sample), Some("")] {
                let samples = prefix.map_or_else(
                    || bad_sample.clone(),
                    |prefix| format!("{prefix}\t{bad_sample}"),
                );
                let count = samples.split('\t').count();
                let header = CHROM_LINE
                    .split('\t')
                    .take(9 + count)
                    .collect::<Vec<_>>()
                    .join("\t");
                let bad = format!("{POS}\tbad\tA\tG\t50\tPASS\tNOTE=kept\t{format}\t{samples}");
                let good_samples = vec!["0/1"; count].join("\t");
                let good = format!("{POS}\tgood\tA\tG\t50\tPASS\t.\tGT\t{good_samples}");
                let input = format!("##fileformat=VCFv4.4\n{header}\n{bad}\n{good}\n");
                assert_cli_unparsed_then_annotated(
                    &input,
                    &bad,
                    &good,
                    &format!("Invalid VCF genotype: '{genotype}'"),
                );
            }
        }
    }
}

#[test]
fn review_cli_checks_later_duplicate_genotype_fields() {
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1";
    for (format, sample) in [
        ("GT:GT", "0/1:0/"),
        ("DP:GT:GT", "7:0/1:0/"),
        ("GT:DP:GT", "0/1:7:0/"),
        ("GT:GT:GT", "0/1:0/1:0/"),
    ] {
        let bad = format!("{POS}\tbad\tA\tG\t50\tPASS\tNOTE=kept\t{format}\t{sample}");
        let good = format!("{POS}\tgood\tA\tG\t50\tPASS\t.\tGT\t0/1");
        let input = format!("##fileformat=VCFv4.4\n{header}\n{bad}\n{good}\n");
        assert_cli_unparsed_then_annotated(&input, &bad, &good, "Invalid VCF genotype: '0/'");
    }
}

#[test]
fn review_cli_valid_duplicate_genotypes_and_missing_subfields_keep_their_bytes() {
    for sample_columns in [
        "GT:GT\t0/1:|1\t0|1:/0|1\t./.:.",
        "GT:GT\t0/1\t.\t",
        "DP:GT:GT\t7:0/1\t1:.:|1\t9",
    ] {
        let row = format!("{POS}\tduplicate\tA\tG\tq30\tPASS\t.\t{sample_columns}");
        let input = format!("##fileformat=VCFv4.4\n{CHROM_LINE}\n{row}\n");
        let output = annotate_on_every_path(&input);
        let rows = data_lines(&output);
        assert_eq!(rows.len(), 1, "{output}");
        assert_annotated_row(rows[0], &row, ANNOTATION);
    }
}

/// Missing raw sample columns are not present GT tokens. Keep the full row,
/// omitted trailing GT subfields, and first-allele phase markers unchanged.
#[test]
fn review_genotype_validation_keeps_missing_samples_and_valid_phasing() {
    let samples = [
        "GT:DP\t\t0/1:7\t.:.",
        "GT:DP\t0/1:7\t\t.:.",
        "GT:DP\t0/1:7\t.:.\t",
        "DP:GT\t7\t1:.\t9:0/1",
        "GT\t|0/1/2\t/0|1|2\t|1",
    ];
    // Both ALTs lie in the same minus-strand exon: G becomes C and T becomes A.
    const BOTH_ALTS: &str = "CONSEQUENCE=non_coding_transcript_variant;HGVS_C=NR_027228.1:n.269T>C,NR_027228.1:n.269T>A;TRANSCRIPT=NR_027228.1";
    for sample_columns in samples {
        let row = format!("{POS}\tcontrol\tA\tG,T\tq30\tPASS\t.\t{sample_columns}");
        let input = format!("##fileformat=VCFv4.4\n{CHROM_LINE}\n{row}\n");
        for output in [
            annotate_on_every_path(&input),
            process_stream(&input, BatchConfig::new()).unwrap().0,
        ] {
            let rows = data_lines(&output);
            assert_eq!(rows.len(), 1, "{output}");
            assert_annotated_row(rows[0], &row, BOTH_ALTS);
        }
    }
}

/// Isolate non-ASCII refusal from ASCII conversion failure so neither path
/// can hide the other before the library's lossless raw fallback.
#[test]
fn review_batch_raw_fallback_keeps_malformed_genotype_bytes() {
    for sample_columns in ["GT\t\u{e9}/1\t0/0\t1/1", "GT\t0/\t0/0\t1/1"] {
        let row = format!("{POS}\tcontrol\tA\tG\t50\tPASS\t.\t{sample_columns}");
        let input = format!("##fileformat=VCFv4.3\n{CHROM_LINE}\n{row}\n");
        for skip_failed in [false, true] {
            let (output, stats) =
                process_stream(&input, BatchConfig::new().skip_failed(skip_failed)).unwrap();
            assert_eq!(stats.total, 1);
            assert_eq!(stats.failed, 0);
            let rows = data_lines(&output);
            assert_eq!(rows.len(), 1, "{output}");
            assert_annotated_row(rows[0], &row, ANNOTATION);
        }
    }
}

#[test]
fn review_cli_extra_columns_are_unparsed_without_losing_later_rows() {
    for width in [8, 10, 12] {
        let header = CHROM_LINE
            .split('\t')
            .take(width)
            .collect::<Vec<_>>()
            .join("\t");
        let mut columns = records()[0]
            .split('\t')
            .map(str::to_string)
            .collect::<Vec<_>>();
        columns.resize(width + 1, ".".to_string());
        columns[2] = "bad".to_string();
        columns[7] = "NOTE=kept".to_string();
        let bad = columns.join("\t");
        columns.truncate(width);
        columns[2] = "good".to_string();
        columns[7] = ".".to_string();
        let good = columns.join("\t");
        let input = format!("##fileformat=VCFv4.3\n{header}\n{bad}\n{good}\n");
        let diagnostic = format!(
            "VCF row has {} columns but #CHROM declares {width}",
            width + 1
        );
        assert_cli_unparsed_then_annotated(&input, &bad, &good, &diagnostic);
    }
}

#[test]
fn review_batch_extra_columns_follow_skip_failed_policy() {
    for width in [8, 10, 12] {
        let header = CHROM_LINE
            .split('\t')
            .take(width)
            .collect::<Vec<_>>()
            .join("\t");
        let mut columns = records()[0]
            .split('\t')
            .map(str::to_string)
            .collect::<Vec<_>>();
        columns.resize(width + 1, ".".to_string());
        columns[2] = "bad".to_string();
        let bad = columns.join("\t");
        columns.truncate(width);
        columns[2] = "good".to_string();
        let good = columns.join("\t");
        let input = format!("##fileformat=VCFv4.3\n{header}\n{bad}\n{good}\n");
        let diagnostic = format!(
            "VCF row has {} columns but #CHROM declares {width}",
            width + 1
        );
        match process_stream(&input, BatchConfig::new().skip_failed(false)).unwrap_err() {
            FerroError::Parse { msg, pos, .. } => {
                assert_eq!(msg, diagnostic);
                assert_eq!(pos, 0);
            }
            error => panic!("expected a malformed-row Parse error, got {error:?}"),
        }
        let (out, stats) = process_stream(&input, BatchConfig::new().skip_failed(true)).unwrap();
        assert_eq!(stats.total, 2);
        assert_eq!(stats.failed, 1);
        assert_eq!(
            stats.errors,
            [format!("Parse error at position 0: {diagnostic}")]
        );
        let rows = data_lines(&out);
        assert_eq!(rows.len(), 1, "{out}");
        assert_annotated_row(rows[0], &good, ANNOTATION);
    }
}

#[test]
fn review_headerless_rows_keep_variable_sample_widths() {
    let originals = [
        format!("{POS}\tone\tA\tG\t50\tPASS\t."),
        format!("{POS}\ttwo\tA\tG\t50\tPASS\t.\tGT\t0/1"),
        format!("{POS}\tthree\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1"),
    ];
    let input = originals.join("\n") + "\n";
    for output in [
        annotate_on_every_path(&input),
        process_stream(&input, BatchConfig::new()).unwrap().0,
    ] {
        let rows = data_lines(&output);
        assert_eq!(rows.len(), originals.len(), "{output}");
        assert_eq!(
            rows.iter()
                .map(|row| row.split('\t').count())
                .collect::<Vec<_>>(),
            [8, 10, 11]
        );
        for (written, original) in rows.iter().zip(&originals) {
            assert_annotated_row(written, original, ANNOTATION);
        }
    }
}

#[test]
fn review_short_empty_filter_is_missing_in_parser_cli_and_batch() {
    let parser = ferro_hgvs::vcf::VcfLineParser::new(
        &[] as &[&str],
        ferro_hgvs::reference::transcript::GenomeBuild::GRCh38,
    );
    for filter in ["", ".", "PASS", "LowQual"] {
        let row = format!("{POS}\t.\tA\tG\t.\t{filter}");
        let record = parser.parse_line(&row).unwrap();
        let expected = if matches!(filter, "" | ".") {
            None
        } else {
            Some(filter)
        };
        assert_eq!(record.filter.as_deref(), expected);
        let cli = annotate_on_every_path(&format!("{row}\n"));
        let (batch, _) = process_stream(&format!("{row}\n"), BatchConfig::new()).unwrap();
        for output in [&cli, &batch] {
            assert_eq!(
                data_lines(output)[0].split('\t').nth(6),
                Some(expected.unwrap_or("."))
            );
        }
    }
}

/// Refuse declared GP even without records, and undeclared FORMAT GP even
/// when missing or on a row that would otherwise use raw fallback.
#[test]
fn review_old_gp_upgrade_is_rejected_not_skipped() {
    let definitions = [
        "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"posterior\">",
        "##FORMAT=<Number=G,Description=\"comma, ID=OTHER and \\\"quote\\\"\",ID=GP,Type=Float>",
        "##FORMAT=<Description=\"posterior\",ID=\"GP\",Number=G,Type=Float>",
    ];
    let mut inputs = definitions
        .iter()
        .map(|definition| format!("##fileformat=VCFv4.2\n{definition}\n{CHROM_LINE}\n"))
        .collect::<Vec<_>>();
    for qual in [".", "q30"] {
        for sample in ["0/1:6.0206,3.0103,6.0206", "0/1:."] {
            inputs.push(format!("##fileformat=VCFv4.2\n{CHROM_LINE}\n{POS}\t.\tA\tG\t{qual}\t.\t.\tGT:GP\t{sample}\t.\t.\n"));
        }
    }
    for input in inputs {
        let file = write_vcf(&input);
        for from_stdin in [false, true] {
            for workers in ["1", "2"] {
                let output = run_ferro(
                    &[
                        "annotate-vcf",
                        "-i",
                        if from_stdin {
                            "-"
                        } else {
                            file.path().to_str().unwrap()
                        },
                        "--gff",
                        MICRO_GFF,
                        "-j",
                        workers,
                    ],
                    from_stdin.then_some(input.as_str()),
                );
                let stderr = String::from_utf8(output.stderr).unwrap();
                assert!(!output.status.success(), "{input}");
                assert!(
                    stderr.contains("cannot upgrade pre-4.3 VCF with FORMAT GP"),
                    "{stderr}"
                );
                assert!(data_lines(&String::from_utf8(output.stdout).unwrap()).is_empty());
            }
        }
        for skip_failed in [false, true] {
            let result = process_stream(&input, BatchConfig::new().skip_failed(skip_failed));
            let error = result.expect_err(&input).to_string();
            assert!(
                error.contains("cannot upgrade pre-4.3 VCF with FORMAT GP"),
                "{error}"
            );
        }
    }
}

#[test]
fn review_new_gp_and_unrelated_old_format_are_preserved() {
    for version in ["4.2", "4.3", "4.4", "4.5"] {
        let key = if version == "4.2" { "OTHER" } else { "GP" };
        let definition =
            format!("##FORMAT=<Number=G,Description=\"text,ID=GP\",ID={key},Type=Float>");
        let row = format!("{POS}\t.\tA\tG\t.\t.\t.\tGT:{key}\t0/1:0.25,0.5,0.25\t.:.\t.:.");
        let input = format!("##fileformat=VCFv{version}\n{definition}\n{CHROM_LINE}\n{row}\n");
        let cli = annotate_on_every_path(&input);
        let (batch, _) = process_stream(&input, BatchConfig::new()).unwrap();
        for output in [&cli, &batch] {
            assert!(output.lines().any(|line| line == definition));
            assert_eq!(
                data_lines(output)[0]
                    .split('\t')
                    .skip(8)
                    .collect::<Vec<_>>(),
                row.split('\t').skip(8).collect::<Vec<_>>()
            );
        }
    }
}

/// A line with fewer than eight columns is written with eight, QUAL, FILTER
/// and INFO `.` as needed, whether or not it is annotated, so one output
/// never mixes five- and eight-column records.
#[test]
fn annotate_vcf_pads_every_short_line_to_eight_columns() {
    let input =
        "NC_000021.9\t5016910\t.\tA\tG\nNC_000021.9\t1\t.\tA\tG\nNC_000021.9\t2\t.\tA\tG\t30\n";
    let out = annotate_on_every_path(input);
    assert_eq!(
        data_lines(&out),
        [
            format!("NC_000021.9\t5016910\t.\tA\tG\t.\t.\t{ANNOTATION}").as_str(),
            "NC_000021.9\t1\t.\tA\tG\t.\t.\t.",
            "NC_000021.9\t2\t.\tA\tG\t30\t.\t.",
        ]
    );
}

/// The input with blank lines before, inside and right after its header:
/// they are skipped, as htslib skips them, rather than end the header early
/// and lose the meta-lines and `#CHROM` line after them.
fn input_vcf_with_blank_lines() -> String {
    let mut lines = vec![String::new(), "##fileformat=VCFv4.2".to_string()];
    lines.extend(META[..3].iter().map(|l| l.to_string()));
    lines.push("\r".to_string());
    lines.extend(META[3..].iter().map(|l| l.to_string()));
    lines.push(String::new());
    lines.push(CHROM_LINE.to_string());
    lines.push(String::new());
    lines.extend(records());
    lines.join("\n") + "\n"
}

#[test]
fn annotate_vcf_skips_blank_lines_in_and_after_the_header() {
    let out = annotate_on_every_path(&input_vcf_with_blank_lines());
    assert_eq!(out, annotate_on_every_path(&input_vcf()));
    assert_well_formed(&out, "annotate-vcf");
}

#[test]
fn batch_processor_skips_blank_lines_in_and_after_the_header() {
    let (out, _) = process_stream(&input_vcf_with_blank_lines(), BatchConfig::new()).unwrap();
    let (expected, _) = process_stream(&input_vcf(), BatchConfig::new()).unwrap();
    assert_eq!(out, expected);
    assert_well_formed(&out, "BatchProcessor");
}

/// Every INFO key the output header defines as ferro's own is removed from
/// the input before annotating, whether or not this run writes it, so a
/// value from an earlier run (or another tool) never sits under ferro's
/// definition. A record that gets no annotation loses them too.
#[test]
fn reannotation_removes_every_annotation_key() {
    let stale = "GENE=OLD;HGVS_P=NP_9.9:p.Arg1Ter;ANN=x;DP=3;HGVS_C=old;CONSEQUENCE=c;TRANSCRIPT=t";
    let input = format!(
        "##fileformat=VCFv4.2\n{CHROM_LINE}\n\
         {POS}\tv0\tA\tG\t50\tPASS\t{stale}\tGT\t0/1\t0/1\t0/1\n\
         NC_000021.9\t1\tv1\tA\tG\t50\tPASS\t{stale}\tGT\t0/1\t0/1\t0/1\n\
         NC_000021.9\t2\tv2\tA\tG\t50\tPASS\tGENE=OLD\tGT\t0/1\t0/1\t0/1\n"
    );
    let expected = [
        format!("{POS}\tv0\tA\tG\t50\tPASS\tDP=3;{ANNOTATION}\tGT\t0/1\t0/1\t0/1"),
        "NC_000021.9\t1\tv1\tA\tG\t50\tPASS\tDP=3\tGT\t0/1\t0/1\t0/1".to_string(),
        "NC_000021.9\t2\tv2\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/1\t0/1".to_string(),
    ];
    assert_eq!(data_lines(&annotate_on_every_path(&input)), expected);
    // `process_stream` writes typed records, INFO in key order.
    let (out, _) = process_stream(&input, BatchConfig::new()).unwrap();
    let sorted_info = |line: &str| {
        let mut columns: Vec<String> = line.split('\t').map(str::to_string).collect();
        let mut info: Vec<&str> = columns[7].split(';').collect();
        info.sort();
        columns[7] = info.join(";");
        columns
    };
    let written: Vec<Vec<String>> = data_lines(&out).into_iter().map(sorted_info).collect();
    let expected: Vec<Vec<String>> = expected.iter().map(|l| sorted_info(l)).collect();
    assert_eq!(written, expected);
}

/// The output declares VCF 4.3, where `%` starts an escape. A `%` in an
/// input INFO or sample value that does not start one (legal in VCF 4.2) is
/// written as `%25`, including the percent sign of a literal `%XX` triplet.
#[test]
fn a_bare_percent_is_encoded_under_the_vcf_4_3_header() {
    let input = format!(
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"note\">\n\
         {CHROM_LINE}\n\
         {POS}\tv0\tA\tG\t50\tPASS\tNOTE=50%GC;UNDEF=7%_x;ESC=a%7Cb\tGT:FT\t0/1:x%y\t0/1:a%2Cb\t0/1:%\n"
    );
    let expected_info = format!("NOTE=50%25GC;UNDEF=7%25_x;ESC=a%257Cb;{ANNOTATION}");
    let expected = format!(
        "{POS}\tv0\tA\tG\t50\tPASS\t{expected_info}\tGT:FT\t0/1:x%25y\t0/1:a%252Cb\t0/1:%25"
    );
    let out = annotate_on_every_path(&input);
    assert!(
        out.starts_with(ferro_hgvs::vcf::VCF_FILEFORMAT_LINE),
        "{out}"
    );
    assert_eq!(data_lines(&out), [expected.as_str()]);

    let (out, _) = process_stream(&input, BatchConfig::new()).unwrap();
    let line = data_lines(&out)[0].to_string();
    let columns: Vec<&str> = line.split('\t').collect();
    let mut info: Vec<&str> = columns[7].split(';').collect();
    info.sort();
    let mut expected_entries: Vec<&str> = expected_info.split(';').collect();
    expected_entries.sort();
    assert_eq!(info, expected_entries, "{line}");
    assert_eq!(
        columns[8..],
        ["GT:FT", "0/1:x%25y", "0/1:a%252Cb", "0/1:%25"],
        "{line}"
    );
}

/// A record whose FORMAT is `.` with `.` sample columns (as htslib writes a
/// record with samples but no FORMAT fields) keeps every column, as do a
/// trailing empty sample column, extra sample subfields and a repeated INFO
/// key: lines the typed reader cannot hold are written back as read.
#[test]
fn batch_processor_keeps_columns_the_typed_reader_cannot_hold() {
    let lines = [
        format!("{POS}\tv0\tA\tG\t50\tPASS\tDP=3\t.\t.\t.\t."),
        format!("{POS}\tv1\tA\tG\t50\tPASS\tDP=3\tGT\t0/1\t1/1\t"),
        format!("{POS}\tv2\tA\tG\t50\tPASS\tDP=3\tGT:DP\t0/1:5:9\t0/1:1\t0/1:1"),
        format!("{POS}\tv3\tA\tG\t50\tPASS\tDP=3;DP=4\tGT\t0/1\t0/1\t0/1"),
    ];
    let input = format!(
        "##fileformat=VCFv4.2\n{}\n{CHROM_LINE}\n{}\n",
        META.join("\n"),
        lines.join("\n")
    );
    let (out, _) = process_stream(&input, BatchConfig::new()).unwrap();
    let expected: Vec<String> = lines
        .iter()
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            let info = format!("{};{ANNOTATION}", c[7]);
            [&c[..7], &[info.as_str()], &c[8..]].concat().join("\t")
        })
        .collect();
    assert_eq!(data_lines(&out), expected);
    assert_eq!(data_lines(&annotate_on_every_path(&input)), expected);
}

/// A line whose POS does not parse, with an INFO column.
const BAD_POS: &str = "NC_000021.9\tabc\tv9\tA\tG\t.\t.\tGENE=X;DP=1;N=5%\tGT\t0/1\t0/1\t0/1";

/// A header line after the first data line is dropped with a warning that
/// names its line, and an unparseable line is passed through with one; the
/// line numbers count the header and the blank lines.
#[test]
fn annotate_vcf_warns_about_late_header_and_unparsed_lines() {
    let input = format!(
        "##fileformat=VCFv4.2\n\n{CHROM_LINE}\n{}\nbad\tline\n#late\n{}\n{BAD_POS}\n",
        records()[0],
        records()[1]
    );
    let vcf = write_vcf(&input);
    let path = vcf.path().to_str().unwrap();
    let mut outputs = Vec::new();
    for (path, stdin) in [(path, None), ("-", Some(input.as_str()))] {
        for workers in ["1", "2"] {
            let output = run_ferro(
                &[
                    "annotate-vcf",
                    "-i",
                    path,
                    "--gff",
                    MICRO_GFF,
                    "-j",
                    workers,
                ],
                stdin,
            );
            assert!(
                !output.status.success(),
                "malformed rows must fail the command"
            );
            outputs.push((
                String::from_utf8(output.stdout).unwrap(),
                String::from_utf8(output.stderr).unwrap(),
            ));
        }
    }
    assert!(outputs.windows(2).all(|pair| pair[0] == pair[1]));
    let (out, stderr) = &outputs[0];
    assert_eq!(
        data_lines(out),
        [
            expected_data_lines()[0].as_str(),
            "bad\tline",
            expected_data_lines()[1].as_str(),
            // Unannotated, but without the stale annotation key and with
            // its bare `%` encoded, under the output header.
            "NC_000021.9\tabc\tv9\tA\tG\t.\t.\tDP=1;N=5%25\tGT\t0/1\t0/1\t0/1",
        ]
    );
    assert!(!out.contains("#late"), "{out}");
    let warnings: Vec<&str> = stderr
        .lines()
        .filter(|l| l.starts_with("WARNING (line"))
        .collect();
    assert_eq!(warnings.len(), 3, "{stderr}");
    assert!(
        warnings[0].starts_with("WARNING (line 5): passed through unannotated: bad\tline - "),
        "{stderr}"
    );
    assert_eq!(
        warnings[1],
        "WARNING (line 6): dropped a header line after the first data line: #late"
    );
    assert!(
        warnings[2].starts_with(&format!(
            "WARNING (line 8): passed through unannotated: {BAD_POS} - "
        )),
        "{stderr}"
    );
}

#[test]
fn review_batch_input_error_drains_queued_records() {
    struct FailingReader(std::io::Cursor<Vec<u8>>);
    impl std::io::Read for FailingReader {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            let count = self.0.read(buf)?;
            if count == 0 {
                Err(std::io::Error::other("injected input failure"))
            } else {
                Ok(count)
            }
        }
    }
    let (db, _) = load_annotations(MICRO_GFF, &LoaderConfig::new()).unwrap();
    let mut processor =
        BatchProcessor::new(&db).with_config(BatchConfig::new().with_batch_size(100));
    let input = FailingReader(std::io::Cursor::new(
        format!("{}\n", records()[0]).into_bytes(),
    ));
    let mut output = Vec::new();
    let error = processor.process_stream(input, &mut output).unwrap_err();
    assert!(error.to_string().contains("injected input failure"));
    let output = String::from_utf8(output).unwrap();
    assert_eq!(data_lines(&output), [format!(
        "{POS}\tv0\tA\tG\t50\tLowQual\tCONSEQUENCE=non_coding_transcript_variant;DP=10;HGVS_C=NR_027228.1:n.269T>C;TRANSCRIPT=NR_027228.1\tGT:DP\t0/1:7\t1/1:3\t0/0:1"
    )]);
}

#[test]
fn review_newer_versions_and_leading_genotype_phase_survive() {
    for version in ["4.4", "4.5", "5.0"] {
        let input = format!(
            "##fileformat=VCFv{version}\n{}\n{CHROM_LINE}\n\
             {POS}\tv0\tA\tG,T\t50\tPASS\t.\tGT\t|0/1/2\t/0|1|2\t|1\n",
            META.join("\n")
        );
        for out in [
            annotate_on_every_path(&input),
            process_stream(&input, BatchConfig::new()).unwrap().0,
        ] {
            assert_eq!(
                out.lines().next().unwrap(),
                format!("##fileformat=VCFv{version}")
            );
            let columns: Vec<_> = data_lines(&out)[0].split('\t').collect();
            assert_eq!(&columns[8..], ["GT", "|0/1/2", "/0|1|2", "|1"]);
        }
    }
}

#[test]
fn review_percent_triplets_follow_the_declared_input_version() {
    for (version, expected) in [("4.2", "x%253Ay"), ("4.3", "x%3Ay"), ("4.4", "x%3Ay")] {
        for typed in [false, true] {
            let definitions = if typed {
                "##INFO=<ID=NOTE,Number=1,Type=String,Description=\"note\">\n\
                 ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"filter\">\n"
            } else {
                ""
            };
            let input = format!(
                "##fileformat=VCFv{version}\n{definitions}{CHROM_LINE}\n\
                 {POS}\tv0\tA\tG\t50\tPASS\tNOTE=x%3Ay\tFT\tx%3Ay\tx%3Ay\tx%3Ay\n"
            );
            for out in [
                annotate_on_every_path(&input),
                process_stream(&input, BatchConfig::new()).unwrap().0,
            ] {
                let columns: Vec<_> = data_lines(&out)[0].split('\t').collect();
                assert!(
                    columns[7]
                        .split(';')
                        .any(|entry| entry == format!("NOTE={expected}")),
                    "{out}"
                );
                assert_eq!(&columns[9..], [expected; 3]);
            }
        }
    }
}

#[test]
fn review_string_arrays_keep_percent_meaning_and_missing_elements() {
    for (version, expected) in [("4.2", "x%253Ay,a%257Cb,."), ("4.3", "x%3Ay,a%7Cb,.")] {
        let input = format!(
            "##fileformat=VCFv{version}\n\
             ##INFO=<ID=NOTE,Number=.,Type=String,Description=\"note\">\n\
             ##FORMAT=<ID=FT,Number=.,Type=String,Description=\"filter\">\n\
             {CHROM_LINE}\n{POS}\tv0\tA\tG\t50\tPASS\tNOTE=x%3Ay,a%7Cb,.\tFT\tx%3Ay,a%7Cb,.\tx%3Ay,a%7Cb,.\tx%3Ay,a%7Cb,.\n"
        );
        for out in [
            annotate_on_every_path(&input),
            process_stream(&input, BatchConfig::new()).unwrap().0,
        ] {
            let columns: Vec<_> = data_lines(&out)[0].split('\t').collect();
            assert!(
                columns[7]
                    .split(';')
                    .any(|entry| entry == format!("NOTE={expected}")),
                "{out}"
            );
            assert_eq!(&columns[9..], [expected; 3]);
        }
    }
}

#[test]
fn review_batch_falls_back_without_corrupting_malformed_samples() {
    for samples in [
        "GT:DP:DP:GQ\t0/1:7:8\t0/0:1:2\t1/1:3:4",
        "GT\t\u{e9}/1\t0/0\t1/1",
    ] {
        let input = format!(
            "##fileformat=VCFv4.3\n{}\n{CHROM_LINE}\n\
            {POS}\tv0\tA\tG\t50\tPASS\t.\t{samples}\n{}\n",
            META.join("\n"),
            records()[0]
        );
        let (out, stats) = process_stream(&input, BatchConfig::new()).unwrap();
        let lines = data_lines(&out);
        assert_eq!(lines.len(), 2);
        assert_eq!(
            lines[0].split('\t').skip(8).collect::<Vec<_>>().join("\t"),
            samples
        );
        assert_eq!(stats.total, 2);
        assert_eq!(stats.failed, 0);
    }
}

/// `process_stream` does not drop a late header line silently either: it is
/// an error, or with `skip_failed` a failed line in the stats.
#[test]
fn batch_processor_reports_a_late_header_line() {
    let input = format!(
        "##fileformat=VCFv4.2\n{CHROM_LINE}\n{}\n#late\n{}\n",
        records()[0],
        records()[1]
    );
    let err = process_stream(&input, BatchConfig::new().skip_failed(false)).unwrap_err();
    let message = "Parse error at position 0: header line after the first data line: #late";
    assert_eq!(err.to_string(), message);
    let (out, stats) = process_stream(&input, BatchConfig::new().skip_failed(true)).unwrap();
    assert!(!out.contains("#late"), "{out}");
    assert_eq!(data_lines(&out).len(), 2);
    assert_eq!(stats.failed, 1);
    assert_eq!(stats.total, 3);
    assert_eq!(stats.errors, [message]);
}
