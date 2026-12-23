//! #2302: `annotate-vcf` (and `vcf-to-hgvs --gff`, which shares
//! `VcfToHgvsConverter`) wrote an intronic `c.`/`n.` position on a bare
//! transcript accession (`NR_027228.1:n.277+902A>G` as the issue reported it),
//! which ferro's own strict parser refuses as `IntronicOnBareTranscript`
//! (W4007).
//!
//! A transcript reference contains no introns, so the spec gives the intronic
//! form on a genomic reference: "intronic sequences ... may only be used to
//! describe a variant when a genomic reference sequence identifier is provided,
//! e.g., `NC_000023.11(NM_004006.2):c.93+1G>T`" (`background/refseq.md:47`; for
//! `n.`, `consultation/SVD-WG002.md:23`). The decided
//! `bare-transcript-intronic-position` ruling keeps a bare intronic position
//! that a *user* wrote (lenient accepts it), but ferro's own output must not
//! manufacture one. The converter names the genomic sequence the transcript is
//! placed on, for every transcript namespace except LRG, whose transcripts are
//! annotated on their own LRG genomic sequence (`LRG_199t1:c.357+1G>A` is
//! listed as correct at `background/refseq.md:49`).
//!
//! The coding and non-coding fixture is `common::vcf_gff::FOUR_TRANSCRIPT_ROWS`,
//! shared with the shared-edit-builder suite; the GFF3 is generated into a
//! temporary directory.

use ferro_hgvs::error_handling::{ErrorConfig, ErrorType};
use ferro_hgvs::hgvs::parser::parse_hgvs_with_config;
use ferro_hgvs::reference::transcript::GenomeBuild;
use ferro_hgvs::vcf::{
    percent_decode_info_value, MultiIsoformAnnotator, VcfAnnotator, INFO_CONSEQUENCE, INFO_HGVS_C,
};

use crate::common::vcf_gff::{info, load_db, record, write_gff3, FOUR_TRANSCRIPT_ROWS as ROWS};

const CHROM: &str = "NC_000001.11";

/// `emitted` is read back unchanged, with no warning, by the library's strict
/// parse configuration (the one that refuses a bare intronic position as
/// W4007), and names the same reference: the transcript in parentheses is the
/// reference accession and the outer one its genomic context, not a gene
/// selector on the chromosome.
fn assert_strict_round_trip(emitted: &str) {
    let parsed = parse_hgvs_with_config(emitted, ErrorConfig::strict())
        .unwrap_or_else(|e| panic!("strict parse refuses {emitted:?}: {e}"));
    assert!(
        parsed.warnings.is_empty(),
        "{emitted:?} parsed with warnings: {:?}",
        parsed.warnings
    );
    assert_eq!(parsed.result.to_string(), emitted);

    let reference = emitted.split_once(':').unwrap().0;
    let (genomic, transcript) = match reference.split_once('(') {
        Some((outer, inner)) => (Some(outer), inner.strip_suffix(')').unwrap()),
        None => (None, reference),
    };
    let accession = parsed.result.accession().unwrap();
    assert_eq!(accession.transcript_accession(), transcript, "{emitted}");
    assert_eq!(
        accession.genomic_context.as_deref().map(|g| g.full()),
        genomic.map(str::to_string),
        "{emitted}"
    );
    assert_eq!(parsed.result.gene_symbol(), None, "{emitted}");
}

/// An intronic end, on `c.` and `n.` and on either strand, is written on the
/// genomic reference the transcript is placed on, and strict parsing reads it
/// back unchanged. The consequence of a wrapped deep-intronic substitution is
/// still `intron_variant`.
#[test]
fn intronic_positions_are_written_on_the_genomic_reference() {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path(), CHROM, ROWS, GenomeBuild::GRCh38, 4);
    let annotator = VcfAnnotator::new(&db);

    let cases = [
        // g.1500 is 401 bases past c.51 (g.1099).
        (1500, "A", "G", "NC_000001.11(NM_000088.3):c.51+401A>G"),
        // A range with one exonic and one intronic end (#2291).
        (1097, "AAAAA", "A", "NC_000001.11(NM_000088.3):c.50_51+2del"),
        // An insertion whose second flank is intronic.
        (1099, "A", "AT", "NC_000001.11(NM_000088.3):c.51_51+1insT"),
        // The issue's own shape: an intronic `n.` substitution.
        (5500, "A", "G", "NC_000001.11(NR_000001.1):n.100+401A>G"),
        // Minus strand: bases complemented, offset counted back from n.101.
        (15500, "A", "G", "NC_000001.11(NR_000099.1):n.101-401T>C"),
    ];
    for (pos, reference, alt, expected) in cases {
        let emitted = info(&annotator, &record(CHROM, pos, reference, alt), INFO_HGVS_C);
        assert_eq!(emitted, expected, "{pos} {reference}>{alt}");
        assert_strict_round_trip(&emitted);
    }

    let deep = record(CHROM, 1500, "A", "G");
    assert_eq!(info(&annotator, &deep, INFO_CONSEQUENCE), "intron_variant");
}

/// The discriminating half: a description with no intronic position keeps the
/// bare transcript reference. That includes a deletion of a whole intron with
/// its flanking exonic bases, which spans an intron but names only the two
/// exonic ends (`c.51_52del`).
#[test]
fn exonic_positions_keep_the_bare_transcript_reference() {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path(), CHROM, ROWS, GenomeBuild::GRCh38, 4);
    let annotator = VcfAnnotator::new(&db);

    let with_flanks = "A".repeat(903);
    let cases = [
        (1050, "A", "G", "NM_000088.3:c.2A>G"),
        (1098, with_flanks.as_str(), "A", "NM_000088.3:c.51_52del"),
        (5050, "A", "G", "NR_000001.1:n.51A>G"),
        (16050, "A", "G", "NR_000099.1:n.50T>C"),
    ];
    for (pos, reference, alt, expected) in cases {
        let emitted = info(&annotator, &record(CHROM, pos, reference, alt), INFO_HGVS_C);
        assert_eq!(emitted, expected, "{pos} {reference}>{alt}");
        assert_strict_round_trip(&emitted);
    }
}

/// An Ensembl transcript is outside W4007's scope, but its intronic positions
/// have no place on the bare transcript either, so they are wrapped too.
#[test]
fn ensembl_intronic_positions_are_written_on_the_genomic_reference() {
    let rows = [
        "+\tgene\t1000\t2099\t.\tID=gene-ENSG;Name=ENSGENE;gene_biotype=protein_coding",
        "+\tmRNA\t1000\t2099\t.\tID=ENST00000000001.1;Parent=gene-ENSG;transcript_id=ENST00000000001.1",
        "+\texon\t1000\t1099\t.\tID=exon-ENST-1;Parent=ENST00000000001.1",
        "+\texon\t2000\t2099\t.\tID=exon-ENST-2;Parent=ENST00000000001.1",
        "+\tCDS\t1049\t1099\t0\tID=cds-ENSP;Parent=ENST00000000001.1",
        "+\tCDS\t2000\t2049\t0\tID=cds-ENSP;Parent=ENST00000000001.1",
    ];
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path(), CHROM, &rows, GenomeBuild::GRCh38, 1);
    let annotator = VcfAnnotator::new(&db);

    let emitted = info(&annotator, &record(CHROM, 1500, "A", "G"), INFO_HGVS_C);
    assert_eq!(emitted, "NC_000001.11(ENST00000000001.1):c.51+401A>G");
    assert_strict_round_trip(&emitted);
    let exonic = info(&annotator, &record(CHROM, 1050, "A", "G"), INFO_HGVS_C);
    assert_eq!(exonic, "ENST00000000001.1:c.2A>G");
}

/// The genomic reference is the transcript's placement: a `chr1` GFF loaded as
/// GRCh37 gives `NC_000001.10`, also for a record left on the default build.
/// The multi-isoform annotator (`vcf-to-hgvs --gff`) goes through the same
/// converter.
#[test]
fn the_wrapper_follows_the_transcript_placement() {
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path(), "chr1", ROWS, GenomeBuild::GRCh37, 4);

    let annotator = VcfAnnotator::new(&db);
    for vcf in [
        record("chr1", 1500, "A", "G").with_genome_build(GenomeBuild::GRCh37),
        record("chr1", 1500, "A", "G"),
    ] {
        let emitted = info(&annotator, &vcf, INFO_HGVS_C);
        assert_eq!(emitted, "NC_000001.10(NM_000088.3):c.51+401A>G");
        assert_strict_round_trip(&emitted);
    }

    let multi = MultiIsoformAnnotator::new(&db)
        .include_non_coding(true)
        .include_intronic(true);
    let vcf = record("chr1", 5500, "A", "G").with_genome_build(GenomeBuild::GRCh37);
    let annotated = multi.annotate(&vcf).unwrap();
    let strings: Vec<String> = annotated
        .annotations
        .iter()
        .map(|a| a.hgvs_string())
        .collect();
    assert_eq!(strings, ["NC_000001.10(NR_000001.1):n.100+401A>G"]);
}

/// A contig that is itself a versioned RefSeq genomic accession is named
/// directly when the human alias table does not list it (a scaffold here).
#[test]
fn a_refseq_contig_outside_the_alias_table_is_named_directly() {
    let contig = "NW_025791756.1";
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path(), contig, ROWS, GenomeBuild::GRCh38, 4);
    let annotator = VcfAnnotator::new(&db);

    let emitted = info(&annotator, &record(contig, 1500, "A", "G"), INFO_HGVS_C);
    assert_eq!(emitted, "NW_025791756.1(NM_000088.3):c.51+401A>G");
    assert_strict_round_trip(&emitted);
}

/// A contig with no RefSeq genomic accession (an alt scaffold here) has no
/// genomic reference to name. The annotation is still written, on the bare
/// transcript reference as before #2302, rather than dropped: lenient parsing
/// accepts that form, with an `IntronicOnBareTranscript` (W4007) warning
/// (`bare-transcript-intronic-position`).
#[test]
fn a_contig_without_a_refseq_accession_keeps_the_bare_form() {
    let contig = "chr1_GL383518v1_alt";
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path(), contig, ROWS, GenomeBuild::GRCh38, 4);
    let annotator = VcfAnnotator::new(&db);

    let emitted = info(&annotator, &record(contig, 1500, "A", "G"), INFO_HGVS_C);
    assert_eq!(emitted, "NM_000088.3:c.51+401A>G");
    let parsed = parse_hgvs_with_config(&emitted, ErrorConfig::lenient())
        .unwrap_or_else(|e| panic!("lenient parse refuses {emitted:?}: {e}"));
    assert_eq!(parsed.result.to_string(), emitted);
    assert!(
        parsed
            .warnings
            .iter()
            .any(|w| w.error_type == ErrorType::IntronicOnBareTranscript),
        "{:?}",
        parsed.warnings
    );
}

/// One plus-strand coding transcript named `id` (exons g.1000-1099 and
/// g.2000-2099, CDS g.1049-2049), so g.1500 is `c.51+401`.
fn single_transcript_rows(id: &str) -> Vec<String> {
    vec![
        "+\tgene\t1000\t2099\t.\tID=gene-1;Name=GENE1;gene_biotype=protein_coding".to_string(),
        format!("+\tmRNA\t1000\t2099\t.\tID={id};Parent=gene-1;transcript_id={id}"),
        format!("+\texon\t1000\t1099\t.\tID=exon-1;Parent={id}"),
        format!("+\texon\t2000\t2099\t.\tID=exon-2;Parent={id}"),
        format!("+\tCDS\t1049\t1099\t0\tID=cds-1;Parent={id}"),
        format!("+\tCDS\t2000\t2049\t0\tID=cds-1;Parent={id}"),
    ]
}

/// A custom transcript ID is wrapped only when the wrapped form reads back
/// with that ID as the reference. An unversioned ID inside `NC_…(…)` would
/// parse as a gene selector on the chromosome, so it keeps the bare form; a
/// versioned one is wrapped. (How an unversioned ID itself is rendered is
/// #2341.)
#[test]
fn a_custom_transcript_id_is_wrapped_only_when_it_reads_back_as_the_reference() {
    for id in ["CUSTOM_TX", "tx1", "gene1.t1"] {
        let rows = single_transcript_rows(id);
        let rows: Vec<&str> = rows.iter().map(String::as_str).collect();
        let dir = tempfile::tempdir().unwrap();
        let db = load_db(dir.path(), CHROM, &rows, GenomeBuild::GRCh38, 1);
        let emitted = info(
            &VcfAnnotator::new(&db),
            &record(CHROM, 1500, "A", "G"),
            INFO_HGVS_C,
        );
        assert!(!emitted.contains('('), "{id}: {emitted}");
        assert!(emitted.ends_with(":c.51+401A>G"), "{id}: {emitted}");
    }

    // An ID with no `_` (`MYTX.1`) is wrapped too, but rendered `MYTX_.1`
    // (#2341), so the pinned case is one that renders verbatim.
    let rows = single_transcript_rows("CUSTOM_TX.1");
    let rows: Vec<&str> = rows.iter().map(String::as_str).collect();
    let dir = tempfile::tempdir().unwrap();
    let db = load_db(dir.path(), CHROM, &rows, GenomeBuild::GRCh38, 1);
    let emitted = info(
        &VcfAnnotator::new(&db),
        &record(CHROM, 1500, "A", "G"),
        INFO_HGVS_C,
    );
    assert_eq!(emitted, "NC_000001.11(CUSTOM_TX.1):c.51+401A>G");
    assert_strict_round_trip(&emitted);
}

/// The CLI passes `--build` to the loader, so a `chr1` GFF is wrapped in the
/// GRCh37 accession with `--build GRCh37` and in the GRCh38 one by default,
/// through both `annotate-vcf` and `vcf-to-hgvs --gff`.
#[test]
fn the_cli_build_flag_chooses_the_wrapper_accession() {
    use std::process::Command;

    let dir = tempfile::tempdir().unwrap();
    let gff = write_gff3(dir.path(), "chr1", ROWS);
    let vcf = dir.path().join("in.vcf");
    std::fs::write(
        &vcf,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t1500\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    let ferro = |args: &[&str]| -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_ferro"))
            .args(args)
            .output()
            .expect("run ferro");
        assert!(
            out.status.success(),
            "ferro {args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let (gff, vcf) = (gff.to_str().unwrap(), vcf.to_str().unwrap());
    for (build, genomic) in [
        (None, "NC_000001.11"),
        (Some("GRCh37"), "NC_000001.10"),
        (Some("GRCh38"), "NC_000001.11"),
    ] {
        let expected = format!("{genomic}(NM_000088.3):c.51+401A>G");
        let mut annotate = vec!["annotate-vcf", "-i", vcf, "-o", "-", "--gff", gff];
        let mut to_hgvs = vec!["vcf-to-hgvs", "-i", vcf, "--gff", gff];
        if let Some(build) = build {
            annotate.extend(["--build", build]);
            to_hgvs.extend(["--build", build]);
        }
        let annotated = ferro(&annotate);
        let hgvs_c: Vec<String> = annotated
            .lines()
            .filter(|line| !line.starts_with('#'))
            .flat_map(|line| line.split('\t').nth(7).unwrap().split(';'))
            .filter_map(|field| field.strip_prefix("HGVS_C="))
            .map(percent_decode_info_value)
            .collect();
        assert_eq!(
            hgvs_c,
            std::slice::from_ref(&expected),
            "{build:?}: {annotated}"
        );
        let converted = ferro(&to_hgvs);
        assert!(converted.contains(&expected), "{build:?}: {converted}");
    }
}

/// The start of the warning that `--build` was defaulted while it named an
/// accession in the output.
const DEFAULTED_BUILD_WARNING: &str = "WARNING: --build was not given";

/// Run the `ferro` binary, asserting it succeeds; returns (stdout, stderr).
fn run_ferro(args: &[&str]) -> (String, String) {
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(args)
        .output()
        .expect("run ferro");
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "ferro {args:?}: {stderr}");
    (String::from_utf8(out.stdout).unwrap(), stderr)
}

/// A VCF on `chrom` with two intronic records and one exonic record against
/// the `FOUR_TRANSCRIPT_ROWS` fixture.
fn write_three_record_vcf(dir: &std::path::Path, chrom: &str) -> std::path::PathBuf {
    let vcf = dir.join(format!("{chrom}.vcf"));
    let body: String = [(1050, "A", "G"), (1500, "A", "G"), (5500, "A", "G")]
        .iter()
        .map(|(pos, r, a)| format!("{chrom}\t{pos}\t.\t{r}\t{a}\t.\tPASS\t.\n"))
        .collect();
    std::fs::write(
        &vcf,
        format!("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{body}"),
    )
    .unwrap();
    vcf
}

/// The three commands whose output names an accession resolved on `--build`:
/// `annotate-vcf --gff`, `vcf-to-hgvs --gff` and `vcf-to-hgvs` alone (its
/// `g.` descriptions).
fn build_sensitive_commands<'a>(vcf: &'a str, gff: &'a str) -> [Vec<&'a str>; 3] {
    [
        vec!["annotate-vcf", "-i", vcf, "-o", "-", "--gff", gff],
        vec!["vcf-to-hgvs", "-i", vcf, "--gff", gff],
        vec!["vcf-to-hgvs", "-i", vcf],
    ]
}

/// With no `--build`, a run whose `chr1` contig is resolved on the default
/// GRCh38 warns once on stderr, however many records used it, naming the
/// build and both ways to pass the flag. Its stdout is the same as with
/// `--build GRCh38` given explicitly, which does not warn, and neither does
/// `--build GRCh37`.
#[test]
fn a_defaulted_build_on_chr_style_contigs_warns_once() {
    let dir = tempfile::tempdir().unwrap();
    let gff = write_gff3(dir.path(), "chr1", ROWS);
    let vcf = write_three_record_vcf(dir.path(), "chr1");
    let (gff, vcf) = (gff.to_str().unwrap(), vcf.to_str().unwrap());

    for args in build_sensitive_commands(vcf, gff) {
        let (stdout, stderr) = run_ferro(&args);
        let warnings: Vec<&str> = stderr
            .lines()
            .filter(|line| line.contains(DEFAULTED_BUILD_WARNING))
            .collect();
        assert_eq!(warnings.len(), 1, "{args:?}: {stderr}");
        let warning = warnings[0];
        assert!(warning.starts_with(DEFAULTED_BUILD_WARNING), "{warning}");
        for needle in ["GRCh38", "--build GRCh37", "--build GRCh38"] {
            assert!(warning.contains(needle), "{needle} missing: {warning}");
        }
        assert!(!stdout.contains(DEFAULTED_BUILD_WARNING), "{args:?}");

        let mut explicit = args.clone();
        explicit.extend(["--build", "GRCh38"]);
        let (explicit_stdout, explicit_stderr) = run_ferro(&explicit);
        assert_eq!(stdout, explicit_stdout, "{args:?}");
        assert!(
            !explicit_stderr.contains(DEFAULTED_BUILD_WARNING),
            "{explicit:?}: {explicit_stderr}"
        );

        let mut grch37 = args.clone();
        grch37.extend(["--build", "GRCh37"]);
        let (_, grch37_stderr) = run_ferro(&grch37);
        assert!(
            !grch37_stderr.contains(DEFAULTED_BUILD_WARNING),
            "{grch37:?}: {grch37_stderr}"
        );
    }
}

/// The shared line pipeline reports the default-build warning once in input
/// order, identically for stdin/file and serial/parallel annotation.
#[test]
fn annotate_build_warning_survives_the_shared_pipeline() {
    let dir = tempfile::tempdir().unwrap();
    let gff = write_gff3(dir.path(), "chr1", ROWS);
    // Cache hits do not replay parse-time loader diagnostics; compare runs
    // with the same cache state, not the first parse against a later cache hit.
    ferro_hgvs::reference::annotation::load_annotations(
        &gff,
        &ferro_hgvs::reference::annotation::LoaderConfig::new(),
    )
    .unwrap();
    let vcf = write_three_record_vcf(dir.path(), "chr1");
    let input = std::fs::read_to_string(&vcf).unwrap();
    let mut baseline = None;
    for from_stdin in [false, true] {
        for workers in ["1", "2"] {
            let mut args = vec![
                "annotate-vcf",
                "-i",
                if from_stdin {
                    "-"
                } else {
                    vcf.to_str().unwrap()
                },
                "--gff",
                gff.to_str().unwrap(),
                "-j",
                workers,
            ];
            let output = crate::common::cli::run_ferro(&args, from_stdin.then_some(input.as_str()));
            let stderr = String::from_utf8(output.stderr).unwrap();
            assert!(output.status.success(), "{stderr}");
            assert_eq!(
                stderr.matches(DEFAULTED_BUILD_WARNING).count(),
                1,
                "{stderr}"
            );
            let stdout = String::from_utf8(output.stdout).unwrap();
            assert!(stdout.contains("NC_000001.11("), "{stdout}");
            if let Some(expected) = &baseline {
                assert_eq!(&(stdout.clone(), stderr.clone()), expected);
            } else {
                baseline = Some((stdout.clone(), stderr));
            }
            args.extend(["--build", "GRCh38"]);
            let explicit =
                crate::common::cli::run_ferro(&args, from_stdin.then_some(input.as_str()));
            assert!(explicit.status.success());
            assert_eq!(explicit.stdout, stdout.as_bytes());
            assert!(!String::from_utf8(explicit.stderr)
                .unwrap()
                .contains(DEFAULTED_BUILD_WARNING));
        }
    }
}

/// Contigs that are already `NC_` accessions are named as they are, so a
/// defaulted `--build` resolves nothing and there is no warning.
#[test]
fn a_defaulted_build_on_refseq_contigs_does_not_warn() {
    let dir = tempfile::tempdir().unwrap();
    let gff = write_gff3(dir.path(), CHROM, ROWS);
    let vcf = write_three_record_vcf(dir.path(), CHROM);
    let (gff, vcf) = (gff.to_str().unwrap(), vcf.to_str().unwrap());

    for args in build_sensitive_commands(vcf, gff) {
        let (stdout, stderr) = run_ferro(&args);
        assert!(stdout.contains("NC_000001.11"), "{args:?}: {stdout}");
        assert!(
            !stderr.contains(DEFAULTED_BUILD_WARNING),
            "{args:?}: {stderr}"
        );
    }
}

/// With `NC_` records and a `chr1` GFF, the default build resolves only the
/// transcripts' contig. The records do not overlap those transcripts (contig
/// names are matched as written), so the only accession in the output is the
/// records' own `NC_` contig in their `g.` descriptions, which no build
/// resolved: nothing warns, although that `g.` text contains the accession
/// the transcripts' `chr1` resolves to.
#[test]
fn a_defaulted_build_does_not_warn_for_a_record_contig_that_is_an_accession() {
    let dir = tempfile::tempdir().unwrap();
    let gff = write_gff3(dir.path(), "chr1", ROWS);
    let vcf = write_three_record_vcf(dir.path(), CHROM);
    let (gff, vcf) = (gff.to_str().unwrap(), vcf.to_str().unwrap());

    for args in build_sensitive_commands(vcf, gff) {
        let (stdout, stderr) = run_ferro(&args);
        assert!(!stdout.contains("NM_000088.3"), "{args:?}: {stdout}");
        assert!(
            !stderr.contains(DEFAULTED_BUILD_WARNING),
            "{args:?}: {stderr}"
        );
    }
}
