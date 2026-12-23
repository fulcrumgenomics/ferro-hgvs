// Copyright (c) 2024-2025 Fulcrum Genomics LLC
// SPDX-License-Identifier: MIT

//! ferro CLI
//!
//! Command-line interface for HGVS variant normalization and VCF annotation.

use clap::{Parser, Subcommand};
use ferro_hgvs::cli::{
    normalize_tsv_row, normalize_tsv_summary, output_error as cli_output_error,
    output_error_with_context as cli_output_error_with_context, parse_vcf_line_with_build,
    process_input_line, OutputFormat, NORMALIZE_TSV_HEADER,
};
use ferro_hgvs::config::{apply_override, FerroConfig, OverrideSource};
use ferro_hgvs::error_handling::{
    get_code_info, list_all_codes, list_error_codes, list_warning_codes, CodeInfo, ErrorConfig,
    ErrorMode,
};
use ferro_hgvs::liftover::ContigAliases;
use ferro_hgvs::reference::transcript::GenomeBuild;
use ferro_hgvs::reference::TranscriptDb;
use ferro_hgvs::vcf::{
    annotate_info_column_with_version, input_vcf_version, is_reserved_allele, open_vcf,
    percent_decode_info_value, prepare_vcf_annotation_line, read_header_lines_with_eof,
    validate_vcf_header_width, validate_vcf_required_fields, write_annotated_vcf_header,
    AlleleFailure, VcfAnnotator, VcfRecord, INFO_ANN, INFO_HGVS_C,
};
use ferro_hgvs::{parse_hgvs, FerroError, NormalizeConfig, Normalizer};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

/// Clap value parser shared by every genome-build flag (`--build`, and liftover's
/// `--from`/`--to`).
///
/// The library's `parse_genome_build` maps any spelling it does not recognise to
/// GRCh38, so on the CLI a typo such as `b37` or `GRCh37.p13` used to run as GRCh38
/// and exit 0. This accepts the same named spellings (GRCh37/hg19, GRCh38/hg38, in
/// any case) and rejects everything else. It maps them itself rather than calling
/// that lenient function, so a spelling can never pass here and still fall through
/// to its GRCh38 default.
fn parse_build_arg(value: &str) -> Result<GenomeBuild, String> {
    match value.to_uppercase().as_str() {
        "GRCH37" | "HG19" => Ok(GenomeBuild::GRCh37),
        "GRCH38" | "HG38" => Ok(GenomeBuild::GRCh38),
        _ => Err(
            "unrecognised genome build; expected one of GRCh37, hg19, GRCh38, hg38 \
             (case-insensitive)"
                .to_string(),
        ),
    }
}

#[derive(Parser)]
#[command(name = "ferro")]
#[command(author, version, about = "HGVS variant normalizer and VCF annotator")]
#[command(
    long_about = "Normalize HGVS variant descriptions and annotate VCF files.

Examples:
  ferro normalize 'NM_000088.3:c.459del'
  ferro normalize -i variants.txt
  echo 'NC_000001.11:g.12345A>G' | ferro normalize
  ferro parse 'NM_000088.3:c.459del'
  ferro annotate-vcf -i input.vcf -o output.vcf --gff transcripts.gff3"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Annotate a VCF file with HGVS notation
    ///
    /// An intronic c./n. position is written on the genomic sequence the
    /// transcript is placed on (`NC_000017.11(NM_000088.3):c.51+1A>G`), named
    /// from the transcript's contig on `--build`. The bare transcript
    /// reference is kept when the contig has no NC_/NT_/NW_ accession, when
    /// the record's contig is not the same sequence, when the transcript ID
    /// is unversioned, and for LRG. The library's strict parse configuration
    /// refuses that bare form as W4007 (`ferro parse` does not).
    AnnotateVcf {
        /// Input VCF file (use - for stdin). Output is at least VCF 4.3;
        /// declared older inputs defining or using FORMAT GP are rejected
        /// rather than converting their Phred-scaled posterior values
        #[arg(short, long)]
        input: PathBuf,

        /// Output VCF file (use - for stdout)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// Transcript annotation file (GFF3 or GTF)
        #[arg(long)]
        gff: Option<PathBuf>,

        /// Reference FASTA file
        #[arg(long)]
        fasta: Option<PathBuf>,

        /// Genome build: GRCh37 or GRCh38 (aliases hg19, hg38; case-insensitive;
        /// default GRCh38). It names the genomic accession of an intronic
        /// annotation on a `chr1`/`1`-style contig (`NC_000001.10` on GRCh37,
        /// `NC_000001.11` on GRCh38), so pass it for GRCh37 data: the default
        /// labels GRCh37 coordinates with GRCh38 accessions. When the flag is
        /// not given and the default names such an accession, a warning is
        /// printed once on stderr
        #[arg(long, value_parser = parse_build_arg)]
        build: Option<GenomeBuild>,

        /// Use VEP-style ANN field instead of separate INFO fields
        #[arg(long)]
        ann_format: bool,

        /// Include all transcripts (default: true)
        #[arg(long, default_value = "true")]
        all_transcripts: bool,

        /// Number of parallel workers for record annotation (default: 1),
        /// for stdin and file input alike. With more than one worker, data
        /// lines are read and annotated in chunks of several thousand, so
        /// output from a slow stdin producer appears a chunk at a time.
        #[arg(short = 'j', long, default_value = "1")]
        workers: usize,
    },

    /// Liftover genomic coordinates between genome builds
    Liftover {
        /// HGVS variant or position (e.g., NC_000001.10:g.12345A>G or chr1:12345)
        position: Option<String>,

        /// Input file (one position per line)
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Chain file for liftover (e.g., hg19ToHg38.over.chain.gz)
        #[arg(long, required = true)]
        chain: PathBuf,

        /// Reverse chain file (for bidirectional liftover)
        #[arg(long)]
        reverse_chain: Option<PathBuf>,

        /// Source genome build: GRCh37 or GRCh38 (aliases hg19, hg38; case-insensitive)
        #[arg(long, default_value = "GRCh37", value_parser = parse_build_arg)]
        from: GenomeBuild,

        /// Target genome build: GRCh37 or GRCh38 (aliases hg19, hg38; case-insensitive)
        #[arg(long, default_value = "GRCh38", value_parser = parse_build_arg)]
        to: GenomeBuild,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,
    },

    /// Generate HGVS description from reference and observed sequences
    Describe {
        /// Reference sequence
        #[arg(long, required_unless_present = "input")]
        reference: Option<String>,

        /// Observed sequence
        #[arg(long, required_unless_present = "input")]
        observed: Option<String>,

        /// Accession to use in HGVS output (e.g., NC_000001.11)
        #[arg(long)]
        accession: Option<String>,

        /// Input file with tab-separated reference and observed sequences
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,

        /// Detect duplications
        #[arg(long, default_value = "true")]
        detect_duplications: bool,

        /// Detect inversions
        #[arg(long, default_value = "true")]
        detect_inversions: bool,
    },

    /// Predict protein effect from variant
    Effect {
        /// Protein variant (e.g., p.Val600Glu) or coding variant (e.g., c.1799T>A)
        variant: Option<String>,

        /// Input file (one variant per line)
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,
    },

    /// Backtranslate protein variant to possible DNA variants
    Backtranslate {
        /// Protein change (e.g., p.Val600Glu or V600E)
        variant: Option<String>,

        /// Reference amino acid (single letter, e.g., V)
        #[arg(long)]
        ref_aa: Option<String>,

        /// Alternate amino acid (single letter, e.g., E)
        #[arg(long)]
        alt_aa: Option<String>,

        /// Input file (one protein change per line)
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,
    },

    /// Convert VCF to HGVS notation
    VcfToHgvs {
        /// Input VCF file (use - for stdin)
        #[arg(short, long)]
        input: PathBuf,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,

        /// Transcript annotation file (GFF3 or GTF)
        #[arg(long)]
        gff: Option<PathBuf>,

        /// Genome build: GRCh37 or GRCh38 (aliases hg19, hg38; case-insensitive;
        /// default GRCh38). It names the g. accession of a `chr1`/`1`-style
        /// contig and, with `--gff`, the genomic accession of an intronic c./n.
        /// description, so pass it for GRCh37 data: the default labels GRCh37
        /// coordinates with GRCh38 accessions. When the flag is not given and
        /// the default names such an accession, a warning is printed once on
        /// stderr
        #[arg(long, value_parser = parse_build_arg)]
        build: Option<GenomeBuild>,
    },

    /// Convert HGVS to VCF format
    HgvsToVcf {
        /// Input HGVS variant or file
        variant: Option<String>,

        /// Input file (one variant per line)
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Output format
        #[arg(short = 'f', long, default_value = "vcf", value_parser = ["vcf", "text", "json"])]
        format: String,

        /// Reference data file (JSON)
        #[arg(long)]
        reference: Option<PathBuf>,
    },

    /// Normalize HGVS variants
    #[command(long_about = "Normalize HGVS variants (3' shifting).

UNSTABLE EVALUATION SWITCH: FERRO_PARTITION

  Selects which rule cuts a changed block into allele members. It exists so a
  candidate normalization can be measured against the shipped one on a real
  corpus, and it is NOT covered by semantic versioning: the values may change
  or the variable may be removed once the choice is settled. Do not depend on
  it in production.

    live       the rule shipped up to and including v0.14.0. No longer the
               default -- set it by name to reproduce pre-flip output.
    shadow     cut at the steps common to every minimal alignment
    canonical  the member-count-minimal minimal alignment
    canonical-coalesced
               canonical, plus the delins.md:44-47 merge -- a split whose
               payload realigns as one block becomes a single delins. The
               default up to and including v1.0.0; set it by name to reproduce
               that output.
    ruled      the ruled partitioner (the ruled driver). THE DEFAULT; also
               used when unset or empty.

  An unrecognised value is REFUSED: this command exits with an error BEFORE it
  reads any input, naming the value you gave and the arms this build has. It
  does not fall back to `live`. It used to, which made a misspelling look
  exactly like 'the candidate changes nothing' -- and the warning that fallback
  logged went through the `log` facade, which this CLI installs no logger for,
  so it reached no stream and RUST_LOG could not surface it.

  The refusal is delivered here, at the entry point, rather than by panicking
  from inside the normalizer. A development-only switch must not be able to
  abort a process that merely happens to have the variable set, so in a release
  build the library itself falls safe to the default (`ruled`) and leaves the
  refusal for a binary to report. Every arm available in this build is honoured;
  the handling of an unavailable or unrecognised name differs.

  It is read once per process and cached, so it cannot be changed after the
  first variant is normalized. That is also why this is an environment variable
  and not a command-line flag — a real flag would need the value threaded
  through the call path rather than read from a process-global.

  To compare the shipped output against a candidate, run twice and diff column
  3 (the normalized description) of the TSV output:

    ferro normalize -i variants.txt --reference DIR -f tsv -j 10 > shipped.tsv
    FERRO_PARTITION=canonical \\
      ferro normalize -i variants.txt --reference DIR -f tsv -j 10 > candidate.tsv
    diff <(cut -f3 shipped.tsv) <(cut -f3 candidate.tsv)
")]
    #[cfg_attr(
        feature = "dev",
        command(
            after_long_help = "Dev-only partition arm: op-extract (available only in builds with the dev feature)."
        )
    )]
    Normalize {
        /// HGVS variant to normalize
        variant: Option<String>,

        /// Input file (one variant per line)
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Output file (default: stdout)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// Output format. `tsv` writes a header-bearing table (one row per
        /// input: line, input, normalized, changed, status, detail) plus a
        /// summary line on stderr, for answering "which of my variants
        /// changed?".
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json", "tsv"])]
        format: String,

        // There is deliberately no `--direction` flag. `normalization-rules.md` rule 6:
        // there are no user options for normalization form, and a shuffle
        // direction is not orthogonal to the form — it selects the frame every
        // other rule is evaluated in. `ferro normalize` shifts 3', which is the
        // only direction the HGVS recommendations describe. Removing the flag
        // rather than accepting-and-ignoring it is the point: clap rejects an
        // unknown argument with a non-zero exit, so a script that still passes
        // `--direction 5prime` fails loudly instead of silently 3'-shifting
        // (the #1863 failure shape). Pinned by
        // `tests/it/five_prime_public_surface_removed.rs`.
        /// Reference directory (with manifest.json from 'ferro prepare')
        #[arg(long)]
        reference: Option<PathBuf>,

        /// Error handling mode: strict, lenient, or silent
        #[arg(long, default_value = "strict", value_parser = ["strict", "lenient", "silent"])]
        error_mode: String,

        /// Warning codes to ignore (comma-separated, e.g., W1001,W2001)
        #[arg(long, value_delimiter = ',')]
        ignore: Vec<String>,

        /// Warning codes to always reject (comma-separated, e.g., W3003)
        #[arg(long, value_delimiter = ',')]
        reject: Vec<String>,

        /// Output timing information to JSON file
        #[arg(short = 't', long)]
        timing: Option<PathBuf>,

        /// Number of parallel workers (default: 1)
        #[arg(short = 'j', long, default_value = "1")]
        workers: usize,

        /// Hard-fail if the reference's content does not match its recorded
        /// identity (drifted in place). Default: warn and proceed (#1001).
        #[arg(long)]
        strict_reference: bool,
    },

    /// Project an HGVS variant onto a chosen output axis (g/c/n/p/r)
    Project {
        /// HGVS variant to project
        variant: Option<String>,

        /// Output axis: g (genomic), c (coding), n (non-coding), p (protein), r (RNA)
        #[arg(long, required = true, value_parser = ["g", "c", "n", "p", "r"])]
        axis: String,

        /// Transcript accession to project onto (required for a bare g. input)
        #[arg(long)]
        transcript: Option<String>,

        /// Input file (one variant per line)
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Output file (default: stdout)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,

        /// Reference directory (with manifest.json from 'ferro prepare')
        #[arg(long, required = true)]
        reference: PathBuf,

        /// Hard-fail if the reference's content does not match its recorded
        /// identity (drifted in place). Default: warn and proceed (#1001).
        #[arg(long)]
        strict_reference: bool,

        /// Error handling mode: strict, lenient, or silent
        #[arg(long, default_value = "strict", value_parser = ["strict", "lenient", "silent"])]
        error_mode: String,

        /// Warning codes to ignore (comma-separated, e.g., W1001,W2001)
        #[arg(long, value_delimiter = ',')]
        ignore: Vec<String>,

        /// Warning codes to always reject (comma-separated, e.g., W3003)
        #[arg(long, value_delimiter = ',')]
        reject: Vec<String>,
    },

    /// Show a Mutalyzer-style multi-axis view of a variant: the normalized form
    /// plus the equivalent g/c/n/r/p axes, computed by ferro (values are ferro's
    /// own conformant output and can differ from Mutalyzer's)
    Mutalyzer {
        /// HGVS variant to resolve
        variant: Option<String>,

        /// Transcript accession to resolve onto (required for a bare g. input)
        #[arg(long)]
        transcript: Option<String>,

        /// Input file (one variant per line)
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Output file (default: stdout)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,

        /// Reference directory (with manifest.json from 'ferro prepare')
        #[arg(long, required = true)]
        reference: PathBuf,

        /// Hard-fail if the reference's content does not match its recorded
        /// identity (drifted in place). Default: warn and proceed (#1001).
        #[arg(long)]
        strict_reference: bool,

        /// Error handling mode: strict, lenient, or silent
        #[arg(long, default_value = "strict", value_parser = ["strict", "lenient", "silent"])]
        error_mode: String,

        /// Warning codes to ignore (comma-separated, e.g., W1001,W2001)
        #[arg(long, value_delimiter = ',')]
        ignore: Vec<String>,

        /// Warning codes to always reject (comma-separated, e.g., W3003)
        #[arg(long, value_delimiter = ',')]
        reject: Vec<String>,
    },

    /// Parse HGVS variants (validation only)
    Parse {
        /// HGVS variant to parse
        variant: Option<String>,

        /// Input file (one variant per line)
        #[arg(short, long)]
        input: Option<PathBuf>,

        /// Output file (default: stdout)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,

        /// Error handling mode: strict, lenient, or silent
        #[arg(long, default_value = "strict", value_parser = ["strict", "lenient", "silent"])]
        error_mode: String,

        /// Warning codes to ignore (comma-separated, e.g., W1001,W2001)
        #[arg(long, value_delimiter = ',')]
        ignore: Vec<String>,

        /// Warning codes to always reject (comma-separated, e.g., W3003)
        #[arg(long, value_delimiter = ',')]
        reject: Vec<String>,

        /// Output timing information to JSON file
        #[arg(short = 't', long)]
        timing: Option<PathBuf>,

        /// Number of parallel workers (default: 1)
        #[arg(short = 'j', long, default_value = "1")]
        workers: usize,
    },

    /// Explain an error or warning code
    Explain {
        /// Error or warning code to explain (e.g., E1001, W2001)
        code: Option<String>,

        /// List all codes
        #[arg(long)]
        list: bool,

        /// Show only error codes (with --list)
        #[arg(long)]
        errors_only: bool,

        /// Show only warning codes (with --list)
        #[arg(long)]
        warnings_only: bool,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json", "markdown"])]
        format: String,
    },

    /// Convert GFF3/GTF to transcripts.json format
    ConvertGff {
        /// Input GFF3 or GTF file
        #[arg(short, long)]
        gff: PathBuf,

        /// Reference FASTA file (for extracting sequences)
        #[arg(long)]
        fasta: Option<PathBuf>,

        /// Output file (default: stdout)
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// Genome build: GRCh37 or GRCh38 (aliases hg19, hg38; case-insensitive)
        #[arg(long, default_value = "GRCh38", value_parser = parse_build_arg)]
        build: GenomeBuild,

        /// Only include MANE transcripts
        #[arg(long)]
        mane_only: bool,

        /// Filter to specific transcript IDs (comma-separated)
        #[arg(long)]
        transcripts: Option<String>,

        /// Filter to specific gene symbols (comma-separated)
        #[arg(long)]
        genes: Option<String>,

        /// Promote loader warnings to log-level errors and fail if any Severity::Error diagnostic is recorded.
        #[arg(long, conflicts_with = "silent")]
        strict: bool,

        /// Suppress loader diagnostic warnings; still records them in the report.
        #[arg(long, conflicts_with = "strict")]
        silent: bool,

        /// Skip CDS-length and start-codon FASTA-aware validation even when --fasta is supplied.
        #[arg(long)]
        no_validate_fasta: bool,

        /// Also emit a top-level `genomic_sequences` map (the referenced contig bytes
        /// from --fasta, keyed by chromosome) so the resulting transcripts.json is
        /// genome-capable: `Normalizer(reference_json=...)` can then run the
        /// genome-aware normalization rules that need genomic sequence (#1026).
        /// Requires --fasta. Emits full contig sequences, so it can be large for a
        /// whole-genome FASTA — intended for small/synthetic references.
        #[arg(long, requires = "fasta")]
        emit_genomic_sequences: bool,

        /// Write the bounded sample of loader diagnostics as JSON to this path.
        #[arg(long, value_name = "PATH")]
        diagnostics_json: Option<PathBuf>,
    },

    /// Generate HGVS descriptions from components (Name Generator)
    Generate {
        /// Reference sequence accession (e.g., NC_000007.14, NM_000088.3)
        #[arg(long, required = true)]
        accession: String,

        /// Coordinate system: g (genomic), c (coding), n (non-coding), p (protein), r (RNA), m (mitochondrial)
        #[arg(long, required = true, value_parser = ["g", "c", "n", "p", "r", "m"])]
        coord: String,

        /// Variant type: sub, del, ins, dup, delins, inv, repeat
        #[arg(long, required = true, value_parser = ["sub", "del", "ins", "dup", "delins", "inv", "repeat"])]
        variant_type: String,

        /// Start position (1-based)
        #[arg(long, required = true)]
        pos: i64,

        /// End position for intervals (optional, for del/dup/inv/delins)
        #[arg(long)]
        end: Option<i64>,

        /// Reference base(s) for substitution or delins
        #[arg(long)]
        ref_base: Option<String>,

        /// Alternate base(s) for substitution, insertion, or delins
        #[arg(long)]
        alt_base: Option<String>,

        /// Intronic offset (e.g., +5, -10) for c. coordinates
        #[arg(long)]
        offset: Option<i64>,

        /// Repeat count for repeat variants
        #[arg(long)]
        repeat_count: Option<u32>,

        /// Reference amino acid (3-letter code for protein variants)
        #[arg(long)]
        ref_aa: Option<String>,

        /// Alternate amino acid (3-letter code for protein variants)
        #[arg(long)]
        alt_aa: Option<String>,

        /// Output format
        #[arg(short = 'f', long, default_value = "text", value_parser = ["text", "json"])]
        format: String,

        /// Validate the generated HGVS by parsing it
        #[arg(long, default_value = "true")]
        validate: bool,
    },

    /// Extract HGVS patterns from VEP-annotated VCF files
    ExtractHgvs {
        /// Input VCF file (gzipped or uncompressed)
        input: PathBuf,

        /// Output file for extracted HGVS patterns
        output: PathBuf,

        /// VEP annotation field name
        #[arg(long, default_value = "CSQ")]
        field: String,

        /// Index of HGVSc in VEP annotation (0-based)
        #[arg(long, default_value = "29")]
        hgvsc_idx: usize,

        /// Index of HGVSp in VEP annotation (0-based)
        #[arg(long, default_value = "30")]
        hgvsp_idx: usize,

        /// Only extract patterns starting with this prefix. An HGVSc value on
        /// a genomic reference (`NC_000017.11(NM_000088.3):c.51+1A>G`) also
        /// matches when the value without the wrapper
        /// (`NM_000088.3:c.51+1A>G`) does, so `NM_000088.3:` matches both
        #[arg(long)]
        search: Option<String>,
    },

    /// Prepare reference data for normalization
    Prepare {
        /// Output directory for reference data
        #[arg(short, long, default_value = "ferro-reference")]
        output_dir: PathBuf,

        /// Genome build to download: grch38, grch37, all, or none
        #[arg(long, default_value = "grch38", value_parser = ["grch38", "grch37", "all", "none"])]
        genome: String,

        /// Skip transcript FASTA sequences (~2GB)
        #[arg(long)]
        no_transcripts: bool,

        /// Also download companion protein FASTAs (~2GB) for the canonical
        /// translation check (issue #520); off by default
        #[arg(long)]
        proteins: bool,

        /// Skip cdot transcript metadata
        #[arg(long)]
        no_cdot: bool,

        /// Skip RefSeqGene sequences (~600MB)
        #[arg(long)]
        no_refseqgene: bool,

        /// Skip LRG sequences (~50MB)
        #[arg(long)]
        no_lrg: bool,

        /// Force re-download even if files exist
        #[arg(long)]
        force: bool,

        /// Pattern file for deriving supplemental accessions
        #[arg(long)]
        patterns: Option<PathBuf>,

        /// ClinVar file for deriving supplemental accessions
        #[arg(long)]
        clinvar: Option<PathBuf>,

        /// Newline-delimited accession list to validate against authoritative
        /// GenBank records, writing canonical_overrides.json (issue #520)
        #[arg(long)]
        validate_canonical: Option<PathBuf>,

        /// Also download Ensembl reference (cDNA sequences + cdot metadata) so
        /// variants on Ensembl transcripts/genes (ENST/ENSG/ENSP) resolve
        #[arg(long)]
        ensembl: bool,

        /// Newline-delimited file of exact NG_ versions (e.g. `NG_012337.3`) to
        /// derive version-independent genomic placements for at prepare time,
        /// writing `derived_refseqgene_placements.json` and wiring the manifest
        /// field. Requires cdot + genome in the same prepare run. Networked
        /// (NCBI EFetch per accession); per-accession failures warn and continue.
        #[arg(long)]
        derive_ng_placements: Option<PathBuf>,

        /// Newline-delimited file of exact `accession.version`s (e.g.
        /// `NM_002001.2`) to backfill at prepare time (#842): for each that is
        /// present in cdot but absent from the bulk RefSeq RNA FASTA, fetch its
        /// deposited sequence and append it to `backfill/backfill_transcripts.fna`,
        /// wiring the manifest field so the primary path serves it instead of
        /// synthesizing lossy bases from the genome. Requires cdot (downloaded
        /// in this run or already in the reference). Networked (NCBI EFetch per
        /// accession); per-accession failures warn and continue.
        ///
        /// Example: `ferro prepare --backfill-transcripts targets.txt`
        #[arg(long)]
        backfill_transcripts: Option<PathBuf>,

        /// Dry run - show what would be downloaded without downloading
        #[arg(long)]
        dry_run: bool,
    },

    /// Check reference data setup
    Check {
        /// Reference to check: a prepared reference directory (containing
        /// `manifest.json`), or a standalone `transcripts.json` file produced by
        /// `convert-gff`/`build-transcript`.
        #[arg(long, default_value = "ferro-reference")]
        reference: PathBuf,

        /// After checking, load the reference once to build/refresh the on-disk
        /// cdot bincode cache. Pay the one-time cache build here as a setup step
        /// so it doesn't land inside (and slow down the start of) a real run.
        #[arg(long)]
        build_cache: bool,

        /// Validate that every coding transcript's CDS start codon is a
        /// recognized translation initiator — `ATG`, or the alternative
        /// initiators `CTG`/`GTG`/`TTG` — in the served FASTA (issue #629).
        /// Catches a cdot-release / mRNA-FASTA revision mismatch where
        /// `cds_start` has drifted off the true start, which silently breaks
        /// reference-protein translation. Loads the full reference, so it is
        /// opt-in.
        #[arg(long)]
        validate_cds: bool,

        /// Accessions (one per line, `#` comments allowed; versioned or
        /// versionless) exempt from the `--validate-cds` start-codon check —
        /// transcripts with a legitimate non-`ATG` start codon.
        #[arg(long, value_name = "FILE")]
        cds_allowlist: Option<PathBuf>,

        /// Compute and write the content identity into the manifest without a
        /// full re-prepare (#1001). Refuses to overwrite a differing existing
        /// stamp unless `--force`.
        #[arg(long)]
        write_identity: bool,

        /// Allow `--write-identity` to overwrite an existing, differing stamp.
        /// Only meaningful with `--write-identity`, so clap requires it — alone
        /// it would be silently ignored.
        #[arg(long, requires = "write_identity")]
        force: bool,
    },

    /// Build a transcripts.json from a FASTA + CDS coordinates (single-exon).
    ///
    /// Useful for synthetic constructs (plasmids, reporter genes, custom amplicons)
    /// where the user already knows the CDS bounds and does not need a GFF3.
    BuildTranscript {
        /// Path to the FASTA file (indexed or plain; index will be built on the fly if absent).
        #[arg(long)]
        fasta: PathBuf,

        /// CDS start position (1-based inclusive, in transcript coordinates).
        ///
        /// For minus-strand transcripts the sequence is reverse-complemented before
        /// emission, so the position is relative to the reverse-complemented sequence.
        #[arg(long)]
        cds_start: u64,

        /// CDS end position (1-based inclusive, in transcript coordinates).
        ///
        /// For minus-strand transcripts the sequence is reverse-complemented before
        /// emission, so the position is relative to the reverse-complemented sequence.
        #[arg(long)]
        cds_end: u64,

        /// Output path for transcripts.json.
        #[arg(long, short = 'o')]
        output: PathBuf,

        /// Transcript ID (default: FASTA contig name).
        #[arg(long)]
        id: Option<String>,

        /// Strand: + or -.
        #[arg(long, default_value = "+")]
        strand: String,

        /// Contig name to use when the FASTA has multiple contigs.
        #[arg(long)]
        contig: Option<String>,

        /// Optional gene symbol to embed in the transcript record.
        #[arg(long)]
        gene: Option<String>,

        /// Genome build name embedded in the output (default: GRCh38).
        #[arg(long, default_value = "GRCh38")]
        genome_build: String,

        /// Also emit a top-level `genomic_sequences` map (the contig's forward bytes,
        /// keyed by chromosome) so the resulting transcripts.json is genome-capable:
        /// `Normalizer(reference_json=...)` can then run the genome-aware
        /// normalization rules that need genomic sequence (#1026).
        #[arg(long)]
        emit_genomic_sequences: bool,
    },
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cli = Cli::parse();

    // Before any input is read or normalized: this build may have been asked for
    // a partitioner it does not carry. A library cannot refuse that from
    // `canonicalize_from_sequence` -- it is infallible -- and ignoring it would
    // serve the shipped `live` rule under a candidate's name, which is a
    // bake-off that reports the candidate changes nothing. A binary has
    // somewhere to fail to, so it fails here.
    //
    // After `Cli::parse()` on purpose: clap answers `--help` and `--version` by
    // exiting from inside `parse`, and those must keep working for somebody who
    // has a stale `FERRO_PARTITION` exported -- reading the help is how they
    // find out what the arms are. Nothing has been read or normalized yet
    // either way, so the refusal still precedes any work.
    if let Some(message) = ferro_hgvs::normalize::partition_switch_startup_error() {
        return Err(message.into());
    }

    match cli.command {
        Commands::AnnotateVcf {
            input,
            output,
            gff,
            fasta: _,
            build,
            ann_format,
            all_transcripts,
            workers,
        } => run_annotate_vcf(
            &input,
            output.as_ref(),
            gff.as_ref(),
            build,
            ann_format,
            all_transcripts,
            workers,
        ),
        Commands::Liftover {
            position,
            input,
            chain,
            reverse_chain,
            from,
            to,
            format,
        } => run_liftover(
            position.as_deref(),
            input.as_ref(),
            &chain,
            reverse_chain.as_ref(),
            from,
            to,
            &format,
        ),
        Commands::Describe {
            reference,
            observed,
            accession,
            input,
            format,
            detect_duplications,
            detect_inversions,
        } => run_describe(
            reference.as_deref(),
            observed.as_deref(),
            accession.as_deref(),
            input.as_ref(),
            &format,
            detect_duplications,
            detect_inversions,
        ),
        Commands::Effect {
            variant,
            input,
            format,
        } => run_effect(variant.as_deref(), input.as_ref(), &format),
        Commands::Backtranslate {
            variant,
            ref_aa,
            alt_aa,
            input,
            format,
        } => run_backtranslate(
            variant.as_deref(),
            ref_aa.as_deref(),
            alt_aa.as_deref(),
            input.as_ref(),
            &format,
        ),
        Commands::VcfToHgvs {
            input,
            format,
            gff,
            build,
        } => run_vcf_to_hgvs(&input, &format, gff.as_ref(), build),
        Commands::HgvsToVcf {
            variant,
            input,
            format,
            reference,
        } => run_hgvs_to_vcf(
            variant.as_deref(),
            input.as_ref(),
            &format,
            reference.as_ref(),
        ),
        Commands::Normalize {
            variant,
            input,
            output,
            format,
            reference,
            error_mode,
            ignore,
            reject,
            timing,
            workers,
            strict_reference,
        } => {
            let config = build_error_config(&error_mode, &ignore, &reject);
            run_normalize(
                variant.as_deref(),
                input.as_ref(),
                output.as_ref(),
                &format,
                reference.as_ref(),
                timing.as_ref(),
                workers,
                &config,
                strict_reference,
            )
        }
        Commands::Project {
            variant,
            axis,
            transcript,
            input,
            output,
            format,
            reference,
            strict_reference,
            error_mode,
            ignore,
            reject,
        } => {
            let config = build_error_config(&error_mode, &ignore, &reject);
            run_project(
                variant.as_deref(),
                &axis,
                transcript.as_deref(),
                input.as_ref(),
                output.as_ref(),
                &format,
                &reference,
                strict_reference,
                &config,
            )
        }
        Commands::Mutalyzer {
            variant,
            transcript,
            input,
            output,
            format,
            reference,
            strict_reference,
            error_mode,
            ignore,
            reject,
        } => {
            let config = build_error_config(&error_mode, &ignore, &reject);
            run_mutalyzer(
                variant.as_deref(),
                transcript.as_deref(),
                input.as_ref(),
                output.as_ref(),
                &format,
                &reference,
                strict_reference,
                &config,
            )
        }
        Commands::Parse {
            variant,
            input,
            output,
            format,
            error_mode,
            ignore,
            reject,
            timing,
            workers,
        } => {
            let config = build_error_config(&error_mode, &ignore, &reject);
            run_parse(
                variant.as_deref(),
                input.as_ref(),
                output.as_ref(),
                &format,
                timing.as_ref(),
                workers,
                &config,
            )
        }
        Commands::Explain {
            code,
            list,
            errors_only,
            warnings_only,
            format,
        } => run_explain(code.as_deref(), list, errors_only, warnings_only, &format),
        Commands::ConvertGff {
            gff,
            fasta,
            output,
            build,
            mane_only,
            transcripts,
            genes,
            strict,
            silent,
            no_validate_fasta,
            emit_genomic_sequences,
            diagnostics_json,
        } => run_convert_gff(
            &gff,
            fasta.as_ref(),
            output.as_ref(),
            build,
            mane_only,
            transcripts.as_deref(),
            genes.as_deref(),
            strict,
            silent,
            no_validate_fasta,
            emit_genomic_sequences,
            diagnostics_json.as_ref(),
        ),
        Commands::Generate {
            accession,
            coord,
            variant_type,
            pos,
            end,
            ref_base,
            alt_base,
            offset,
            repeat_count,
            ref_aa,
            alt_aa,
            format,
            validate,
        } => run_generate(
            &accession,
            &coord,
            &variant_type,
            pos,
            end,
            ref_base.as_deref(),
            alt_base.as_deref(),
            offset,
            repeat_count,
            ref_aa.as_deref(),
            alt_aa.as_deref(),
            &format,
            validate,
        ),
        Commands::ExtractHgvs {
            input,
            output,
            field,
            hgvsc_idx,
            hgvsp_idx,
            search,
        } => run_extract_hgvs(
            &input,
            &output,
            &field,
            hgvsc_idx,
            hgvsp_idx,
            search.as_deref(),
        ),
        Commands::Prepare {
            output_dir,
            genome,
            no_transcripts,
            proteins,
            no_cdot,
            no_refseqgene,
            no_lrg,
            force,
            patterns,
            clinvar,
            validate_canonical,
            ensembl,
            derive_ng_placements,
            backfill_transcripts,
            dry_run,
        } => run_prepare(
            &output_dir,
            &genome,
            no_transcripts,
            proteins,
            no_cdot,
            no_refseqgene,
            no_lrg,
            force,
            patterns.as_deref(),
            clinvar.as_deref(),
            validate_canonical.as_deref(),
            ensembl,
            derive_ng_placements,
            backfill_transcripts,
            dry_run,
        ),
        Commands::Check {
            reference,
            build_cache,
            validate_cds,
            cds_allowlist,
            write_identity,
            force,
        } => run_check(
            &reference,
            build_cache,
            validate_cds,
            cds_allowlist.as_deref(),
            write_identity,
            force,
        ),
        Commands::BuildTranscript {
            fasta,
            cds_start,
            cds_end,
            output,
            id,
            strand,
            contig,
            gene,
            genome_build,
            emit_genomic_sequences,
        } => run_build_transcript(
            &fasta,
            cds_start,
            cds_end,
            &output,
            id.as_deref(),
            &strand,
            contig.as_deref(),
            gene.as_deref(),
            &genome_build,
            emit_genomic_sequences,
        ),
    }
}

#[allow(clippy::too_many_arguments)]
fn run_annotate_vcf(
    input: &PathBuf,
    output: Option<&PathBuf>,
    gff: Option<&PathBuf>,
    build: Option<GenomeBuild>,
    ann_format: bool,
    all_transcripts: bool,
    workers: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let genome_build = build.unwrap_or(DEFAULT_VCF_BUILD);
    // Load transcript database
    let db = if let Some(gff_path) = gff {
        let cfg =
            ferro_hgvs::reference::annotation::LoaderConfig::new().with_genome_build(genome_build);
        let (db, report) = ferro_hgvs::reference::annotation::load_annotations(gff_path, &cfg)?;
        if !report.diagnostics_by_code.is_empty() {
            eprintln!("{}", report.summary_line());
        }
        db
    } else {
        // Create empty database
        TranscriptDb::with_build(genome_build)
    };
    let mut build_warning = DefaultedBuildWarning::new(build, OutputFormat::Vcf);

    // Create annotator
    let annotator = VcfAnnotator::new(&db)
        .use_ann_field(ann_format)
        .include_all_transcripts(all_transcripts);

    // Set up output. Wrap in a `BufWriter` so the per-record `writeln!`s don't
    // each cost a `write` syscall: annotating a 1M-record VCF previously spent
    // ~35% of its time in the kernel doing one unbuffered write per output line
    // (unlike `normalize`/`parse`, whose writers were already buffered).
    let mut writer: Box<dyn Write> = if let Some(out_path) = output {
        if out_path.to_string_lossy() == "-" {
            Box::new(BufWriter::new(io::stdout()))
        } else {
            Box::new(BufWriter::new(std::fs::File::create(out_path)?))
        }
    } else {
        Box::new(BufWriter::new(io::stdout()))
    };

    // Without a transcript database nothing is annotated, so there is nothing
    // to report per allele either.
    let mut diagnostics = AlleleDiagnostics::new(!db.is_empty());

    // Stdin and a file are read the same way, so they give byte-identical
    // output (#2300).
    let mut reader: Box<dyn BufRead> = if input.to_string_lossy() == "-" {
        Box::new(io::stdin().lock())
    } else {
        let file = File::open(input).map_err(|e| FerroError::Io {
            msg: format!("Failed to open --input VCF '{}': {}", input.display(), e),
        })?;
        Box::new(BufReader::new(file))
    };
    let result = annotate_vcf_lines(
        &mut reader,
        &mut writer,
        &annotator,
        genome_build,
        workers,
        &mut diagnostics,
        &mut build_warning,
    );

    // Flush the BufWriter explicitly so a write error surfaces here rather than
    // being silently swallowed by the drop-time flush.
    writer.flush()?;
    diagnostics.finish();
    result
}

/// One data line of `annotate-vcf`'s input, after annotation.
enum AnnotatedLine {
    /// A record: the line to write, and the record and allele failures to
    /// report.
    Record(Box<(String, VcfRecord, Vec<AlleleFailure>)>),
    /// A malformed line, retaining any padding already prepared for its columns.
    Unparsed {
        error: FerroError,
        padded: Option<String>,
    },
    /// A header line (`#...`) after the header, which is dropped.
    LateHeader,
}

/// Check GT syntax without typing or rewriting any sample values.
///
/// A first-allele phase marker is optional, as in VCF 4.4+. Missing trailing
/// sample subfields and wholly empty sample columns retain the line-preserving
/// policy; each present GT needs an allele after every separator, including a
/// leading marker.
fn validate_annotation_genotypes(line: &str) -> Result<(), FerroError> {
    let mut columns = line.split('\t').skip(8);
    let Some(format) = columns.next() else {
        return Ok(());
    };
    for sample in columns.filter(|sample| !sample.is_empty()) {
        for (key, gt) in format.split(':').zip(sample.split(':')) {
            if key != "GT" {
                continue;
            }
            let alleles = gt.strip_prefix(['|', '/']).unwrap_or(gt);
            if alleles.split(['|', '/']).any(|allele| {
                allele != "." && (allele.is_empty() || !allele.bytes().all(|b| b.is_ascii_digit()))
            }) {
                return Err(FerroError::Parse {
                    msg: "Invalid VCF genotype syntax".to_string(),
                    pos: 0,
                    diagnostic: None,
                });
            }
        }
    }
    Ok(())
}

/// Annotate one data line, keeping its text.
///
/// CHROM, POS, ID, REF and ALT are parsed for annotation; GT receives a syntax
/// check without conversion. The annotation is added to the INFO column and
/// the rest of the line is written back as read, but for what the output header
/// requires (see [`annotate_info_column_with_version`]). Typing the other columns
/// would change them: a value that does not match its header definition, a float
/// such as `0.1`, a list without a header.
fn annotate_vcf_line(
    annotator: &VcfAnnotator,
    line: &str,
    genome_build: GenomeBuild,
    input_version: (u32, u32),
    columns: Option<usize>,
) -> Result<AnnotatedLine, FerroError> {
    if line.starts_with('#') {
        return Ok(AnnotatedLine::LateHeader);
    }
    let prepared = prepare_vcf_annotation_line(line, input_version, columns.unwrap_or(8))?;
    let valid_line_ending = if line.contains('\r') {
        Err(FerroError::Parse {
            msg: "Invalid VCF line ending: stray carriage return".to_string(),
            pos: 0,
            diagnostic: None,
        })
    } else {
        Ok(())
    };
    match valid_line_ending
        .and_then(|()| validate_vcf_header_width(line, columns))
        .and_then(|()| validate_annotation_genotypes(line))
        .and_then(|()| parse_vcf_line_with_build(line, genome_build))
        .and_then(|record| validate_vcf_required_fields(line).map(|()| record))
    {
        Ok(mut record) => {
            let failures = annotator.annotate_into_with_failures(&mut record)?;
            Ok(AnnotatedLine::Record(Box::new((
                annotate_info_column_with_version(&prepared, &record.info, input_version),
                record,
                failures,
            ))))
        }
        Err(error) => {
            let padded = if line.split('\t').take(5).count() == 5 {
                match prepared {
                    Cow::Owned(text) => Some(text),
                    Cow::Borrowed(_) => None,
                }
            } else {
                None
            };
            Ok(AnnotatedLine::Unparsed { error, padded })
        }
    }
}

/// `annotate-vcf`'s main loop: read the header lines and the data lines from
/// `reader`, and write the annotated VCF to `writer`.
///
/// The header is read by [`read_header_lines_with_eof`] and written by
/// [`write_annotated_vcf_header`]. Each data line is annotated by
/// [`annotate_vcf_line`]. Exactly one LF or CRLF terminator is removed from each
/// line, and blank lines are skipped, as htslib skips them. A remaining CR is
/// malformed data. A line that does not parse is passed through unannotated. Rows retaining at least the five
/// identity columns receive padding and the output-header-required INFO changes
/// (see [`annotate_info_column_with_version`]); shorter fragments remain as read.
/// Stderr distinguishes unannotated rows from records with no overlap. A header
/// line after the header is not a header line: it is dropped, since writing
/// it would put it among the data lines, and counts as an input failure. Its
/// diagnostic omits the header text, which can contain sample identifiers. The
/// warnings give the 1-based input line, blank lines counted. Empty CHROM, REF or ALT
/// members, malformed GT syntax and rows wider than an explicit `#CHROM` header
/// also count as unparsed; headerless
/// input may have variable widths. Unparsed records cause failure only after
/// later records have been processed and output flushed.
///
/// Annotation is independent per line, so with `workers > 1` fixed-size
/// chunks are annotated across a rayon pool and written in input order: the
/// output is byte-identical to the serial path. The first annotation error is
/// propagated.
fn annotate_vcf_lines(
    reader: &mut dyn BufRead,
    writer: &mut dyn Write,
    annotator: &VcfAnnotator,
    genome_build: GenomeBuild,
    workers: usize,
    diagnostics: &mut AlleleDiagnostics,
    build_warning: &mut DefaultedBuildWarning,
) -> Result<(), Box<dyn std::error::Error>> {
    let (header_lines, lines_read, mut at_eof) = read_header_lines_with_eof(reader)?;
    let input_version = input_vcf_version(&header_lines);
    let columns = header_lines
        .iter()
        .find(|line| line.starts_with("#CHROM\t"))
        .map(|line| line.split('\t').count());
    write_annotated_vcf_header(writer, &header_lines)?;

    let pool = if workers > 1 {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()?,
        )
    } else {
        None
    };
    let chunk_size = if pool.is_some() { BATCH_CHUNK_LINES } else { 1 };

    // 1-based input line numbers, for the diagnostics.
    let mut lines = (lines_read + 1..).zip(reader.lines());
    let mut chunk: Vec<(usize, String)> = Vec::with_capacity(chunk_size);
    let mut annotated: Vec<Result<AnnotatedLine, FerroError>> = Vec::with_capacity(chunk_size);
    let mut input_failures = 0;
    while !at_eof {
        chunk.clear();
        // Set unless the chunk fills, so the reader is not read again after
        // it reported end of input (a second Ctrl-D on a terminal).
        at_eof = true;
        let mut input_error = None;
        for (line_num, line) in lines.by_ref() {
            let line = match line {
                Ok(line) => line,
                Err(error) => {
                    input_error = Some(error);
                    break;
                }
            };
            if line.is_empty() {
                continue;
            }
            chunk.push((line_num, line));
            if chunk.len() >= chunk_size {
                at_eof = false;
                break;
            }
        }
        let annotate = |(_, line): &(usize, String)| {
            annotate_vcf_line(annotator, line, genome_build, input_version, columns)
        };
        match &pool {
            Some(pool) => pool.install(|| {
                chunk
                    .par_iter()
                    .map(annotate)
                    .collect_into_vec(&mut annotated)
            }),
            None => {
                annotated.clear();
                annotated.extend(chunk.iter().map(annotate));
            }
        }
        for ((line_num, line), result) in chunk.iter().zip(annotated.drain(..)) {
            // Written through `diagnostics` so the warnings stay in order with
            // the per-allele ones.
            match result? {
                AnnotatedLine::Record(annotated) => {
                    let (text, record, failures) = *annotated;
                    diagnostics.record(&record, &failures, &[]);
                    build_warning.note_annotated_record(&mut diagnostics.stderr, &record);
                    writeln!(writer, "{}", text)?;
                }
                AnnotatedLine::Unparsed { error: e, padded } => {
                    input_failures += 1;
                    let _ = writeln!(
                        diagnostics.stderr,
                        "WARNING (line {}): passed through unannotated: {}",
                        line_num, e
                    );
                    // Retained identity columns still sit under the output header;
                    // isolated fragments remain unchanged for diagnosis.
                    if line.split('\t').take(5).count() == 5 {
                        writeln!(
                            writer,
                            "{}",
                            annotate_info_column_with_version(
                                padded.as_deref().unwrap_or(line),
                                &HashMap::new(),
                                input_version
                            )
                        )?;
                    } else {
                        writeln!(writer, "{}", line)?;
                    }
                }
                AnnotatedLine::LateHeader => {
                    input_failures += 1;
                    let _ = writeln!(
                        diagnostics.stderr,
                        "WARNING (line {}): dropped a header line after the first data line",
                        line_num
                    );
                }
            }
        }
        if let Some(error) = input_error {
            writer.flush()?;
            return Err(error.into());
        }
    }
    writer.flush()?;
    if input_failures > 0 {
        return Err(format!("{input_failures} invalid VCF input line(s) encountered").into());
    }
    Ok(())
}

/// Reports, on stderr, the alternate alleles `annotate-vcf` and `vcf-to-hgvs`
/// did not annotate (#2292).
///
/// A record's other alleles are still annotated, so none of this is an error
/// and none of it changes the exit status. Two kinds are told apart:
///
/// - A **reserved** ALT (`*`, `<NON_REF>`, any `<...>`, a breakend; see
///   [`is_reserved_allele`]) is not a sequence and is routine in gVCF and
///   joint-called data, so it is only counted. A missing ALT `.` is not an
///   allele at all and is not counted.
/// - A **literal** ALT that fails to convert gets one `WARNING:` line per
///   record and (allele, error): an allele that fails the same way on several
///   overlapping transcripts names them all on one line. It is counted only
///   when no transcript annotated it: an allele annotated on another
///   transcript is still in the output. `vcf-to-hgvs` also counts an allele
///   its genomic conversion rejects, after an `ERROR:` line from
///   [`genomic_failure`](Self::genomic_failure).
///
/// [`finish`](Self::finish) prints one summary line with both counts, only
/// when either is nonzero. Writes are buffered for the run and their errors
/// ignored, so a closed stderr cannot abort or truncate the VCF output.
struct AlleleDiagnostics {
    /// Off for `annotate-vcf` without a transcript database: then no allele
    /// is annotated and per-allele counts would only restate that.
    /// `vcf-to-hgvs` is always on, since its genomic conversion skips
    /// reserved ALTs too.
    active: bool,
    stderr: BufWriter<io::Stderr>,
    reserved: u64,
    failed: u64,
}

/// One `WARNING:` line: an (ALT, error) and every transcript it failed on.
struct FailureGroup<'a> {
    failure: &'a AlleleFailure,
    transcripts: Vec<&'a str>,
}

impl AlleleDiagnostics {
    fn new(active: bool) -> Self {
        Self {
            active,
            stderr: BufWriter::new(io::stderr()),
            reserved: 0,
            failed: 0,
        }
    }

    /// Report an ALT that `vcf-to-hgvs`'s genomic conversion rejected. Written
    /// here rather than to stdout so stdout carries only results (a stray line
    /// there breaks `--format json`), and in order with the other lines.
    fn genomic_failure(&mut self, record: &VcfRecord, error: &impl std::fmt::Display) {
        let _ = writeln!(
            self.stderr,
            "ERROR: {}:{} - {}",
            record.chrom, record.pos, error
        );
    }

    /// Count `record`'s reserved ALTs and warn about its `failures`.
    ///
    /// `genomic_failed` holds the indices of the ALTs the genomic conversion
    /// rejected (`vcf-to-hgvs` only). An ALT is counted as failed once, if
    /// either the genomic conversion rejected it or no transcript annotated it.
    fn record(&mut self, record: &VcfRecord, failures: &[AlleleFailure], genomic_failed: &[usize]) {
        if !self.active {
            return;
        }
        self.reserved += record
            .alternate
            .iter()
            .filter(|alt| alt.as_str() != "." && is_reserved_allele(alt))
            .count() as u64;

        // Group in first-seen order, so the lines are deterministic and follow
        // the order the annotator reported them in.
        let mut groups: Vec<FailureGroup> = Vec::new();
        for f in failures {
            match groups
                .iter_mut()
                .find(|g| g.failure.alt_index == f.alt_index && g.failure.error == f.error)
            {
                Some(group) => group.transcripts.push(&f.transcript),
                None => groups.push(FailureGroup {
                    failure: f,
                    transcripts: vec![&f.transcript],
                }),
            }
        }

        let mut failed_alts: Vec<usize> = failures
            .iter()
            .filter(|f| !f.annotated_elsewhere)
            .map(|f| f.alt_index)
            .chain(genomic_failed.iter().copied())
            .collect();
        failed_alts.sort_unstable();
        failed_alts.dedup();
        self.failed += failed_alts.len() as u64;

        let note = if record.alternate.len() > 1 {
            "; the record's other ALTs are annotated independently"
        } else {
            ""
        };
        for group in groups {
            // Render through `AlleleFailure`'s `Display`, so the CLI line and
            // the library's `warnings` entry cannot drift apart.
            let mut merged = group.failure.clone();
            merged.transcript = group.transcripts.join(",");
            let _ = writeln!(
                self.stderr,
                "WARNING: {}:{} {}{}",
                record.chrom, record.pos, merged, note
            );
        }
    }

    /// Print the run's summary line (when anything was not annotated) and
    /// flush.
    fn finish(mut self) {
        let total = self.reserved + self.failed;
        if total > 0 {
            let _ = writeln!(
                self.stderr,
                "Alleles not annotated: {} ({} reserved ALTs skipped, {} failed to convert)",
                total, self.reserved, self.failed
            );
        }
        let _ = self.stderr.flush();
    }
}

/// The genome build `annotate-vcf` and `vcf-to-hgvs` assume when `--build`
/// is not given.
const DEFAULT_VCF_BUILD: GenomeBuild = GenomeBuild::GRCh38;

/// Warns once per run, on stderr, that `--build` was not given and the
/// default build named a genomic accession in the output (#2302).
///
/// A `chr1`/`1`-style contig name has a different `NC_` accession on each
/// build, so with the default an intronic `c.`/`n.` wrapper, or a `g.`
/// description, on GRCh37 data would silently name the GRCh38 accession. The
/// warning fires on the first output that names the default build's
/// accession of a record's contig. The record's contig is the one to check: a
/// transcript annotates a record only when their contig names agree, up to a
/// `chr` prefix, so a transcript contig resolved on the build is one the
/// record shares. Contigs that are already `NC_`/`NT_`/`NW_` accessions, and
/// `chrM`/`MT` (one accession on both builds), resolve the same on either
/// build and never warn.
struct DefaultedBuildWarning {
    /// The build that was assumed; `None` when `--build` was given or the
    /// warning was already printed.
    assumed: Option<GenomeBuild>,
    format: OutputFormat,
    aliases: ContigAliases,
    /// The last record contig looked up and its build-dependent accession, so
    /// a run of records on one contig resolves it once.
    last_record: Option<(String, Option<String>)>,
}

impl DefaultedBuildWarning {
    /// `given` is the `--build` value, if any; `format` controls the diagnostic.
    fn new(given: Option<GenomeBuild>, format: OutputFormat) -> Self {
        let assumed = given.is_none().then_some(DEFAULT_VCF_BUILD);
        Self {
            assumed,
            format,
            aliases: if assumed.is_some() {
                ContigAliases::default_human()
            } else {
                ContigAliases::new()
            },
            last_record: None,
        }
    }

    /// The assumed build's accession for a record's `chrom`, when the
    /// contig's accession differs between GRCh37 and GRCh38. Cached for the
    /// last contig.
    fn record_accession(&mut self, chrom: &str) -> Option<String> {
        let assumed = self.assumed?;
        if let Some((last, accession)) = &self.last_record {
            if last == chrom {
                return accession.clone();
            }
        }
        let resolve = |build| self.aliases.resolve_to_refseq(chrom, build);
        let accession = match (resolve(GenomeBuild::GRCh37), resolve(GenomeBuild::GRCh38)) {
            (Some(grch37), Some(grch38)) if grch37 != grch38 => {
                resolve(assumed).map(str::to_string)
            }
            _ => None,
        };
        self.last_record = Some((chrom.to_string(), accession.clone()));
        accession
    }

    /// Note output text for a record on `chrom` (an HGVS description, or an
    /// INFO value holding several), and warn if it names the accession the
    /// assumed build resolved `chrom` to.
    fn note(&mut self, stderr: &mut impl Write, chrom: &str, text: &str) {
        let Some(accession) = self.record_accession(chrom) else {
            return;
        };
        if !text.contains(&accession) {
            return;
        }
        let Some(assumed) = self.assumed.take() else {
            return;
        };
        let message = format!(
            "--build was not given, so contig '{chrom}' was named by its \
             {assumed} accession {accession}; pass --build GRCh37 for GRCh37 data, or \
             --build GRCh38 to confirm (this warning is printed once)"
        );
        if self.format == OutputFormat::Json {
            let _ = writeln!(
                stderr,
                "{}",
                serde_json::json!({"input": chrom, "warning": message, "status": "warning"})
            );
        } else {
            let _ = writeln!(stderr, "WARNING: {message}");
        }
    }

    /// Note the annotations `annotate-vcf` wrote into `record`: its `HGVS_C`
    /// and `ANN` INFO values. Other columns are the input's, passed through.
    fn note_annotated_record(&mut self, stderr: &mut impl Write, record: &VcfRecord) {
        if self.record_accession(&record.chrom).is_none() {
            return;
        }
        for key in [INFO_HGVS_C, INFO_ANN] {
            if let Some(value) = record.info.get(key) {
                self.note(stderr, &record.chrom, &value.to_string());
            }
        }
    }
}

fn run_vcf_to_hgvs(
    input: &PathBuf,
    format: &str,
    gff: Option<&PathBuf>,
    build: Option<GenomeBuild>,
) -> Result<(), Box<dyn std::error::Error>> {
    let genome_build = build.unwrap_or(DEFAULT_VCF_BUILD);
    // Load transcript database
    let db = if let Some(gff_path) = gff {
        let cfg =
            ferro_hgvs::reference::annotation::LoaderConfig::new().with_genome_build(genome_build);
        let (db, report) = ferro_hgvs::reference::annotation::load_annotations(gff_path, &cfg)?;
        if !report.diagnostics_by_code.is_empty() {
            eprintln!("{}", report.summary_line());
        }
        db
    } else {
        TranscriptDb::with_build(genome_build)
    };
    let mut build_warning = DefaultedBuildWarning::new(build, format.parse().unwrap_or_default());

    // Read VCF
    let stdout = io::stdout();
    let mut handle = stdout.lock();
    // Reserved ALTs are skipped by the genomic conversion too, so they are
    // counted with or without a transcript database.
    let mut diagnostics = AlleleDiagnostics::new(true);

    // Lines on stdin that do not parse as a VCF record used to be dropped with no
    // diagnostic and exit 0. They are reported the way `hgvs-to-vcf`, `normalize`,
    // `parse` and `project` report a per-record failure: continue, write the
    // diagnostic to stderr with the 1-based input line, and fail the run at the end.
    let mut skipped = 0usize;

    if input.to_string_lossy() == "-" {
        // `--format` is clap-pinned to text/json, both of which `OutputFormat` parses.
        let out_format: OutputFormat = format.parse().unwrap_or_default();
        let stdin = io::stdin();
        for (line_num, line) in stdin.lock().lines().enumerate() {
            let line = line?;
            if !line.starts_with('#') && !line.is_empty() {
                match parse_vcf_line_with_build(&line, genome_build) {
                    Ok(record) => output_vcf_hgvs(
                        &record,
                        &db,
                        format,
                        &mut handle,
                        &mut diagnostics,
                        &mut build_warning,
                    )?,
                    Err(e) => {
                        // Through `diagnostics`, so it stays in order with the
                        // per-allele `ERROR:`/`WARNING:` lines.
                        let _ = cli_output_error_with_context(
                            &mut diagnostics.stderr,
                            &line,
                            &e,
                            out_format,
                            Some(line_num + 1),
                        );
                        skipped += 1;
                    }
                }
            }
        }
    } else {
        let reader = open_vcf(input)?.with_genome_build(genome_build);
        for record in reader.records() {
            let record = record?;
            output_vcf_hgvs(
                &record,
                &db,
                format,
                &mut handle,
                &mut diagnostics,
                &mut build_warning,
            )?;
        }
    }

    diagnostics.finish();
    if skipped > 0 {
        Err(format!("{skipped} VCF line(s) failed to parse").into())
    } else {
        Ok(())
    }
}

/// `s` as a JSON string literal, quotes included. The `vcf-to-hgvs` JSON lines
/// keep their hand-written layout so ordinary output is unchanged, but every
/// string value goes through here: a `"` or `\` from the VCF or the annotation
/// file used to produce a line that was not JSON (#2321).
fn json_string(s: &str) -> String {
    serde_json::Value::from(s).to_string()
}

fn output_vcf_hgvs(
    record: &VcfRecord,
    db: &TranscriptDb,
    format: &str,
    handle: &mut impl Write,
    diagnostics: &mut AlleleDiagnostics,
    build_warning: &mut DefaultedBuildWarning,
) -> io::Result<()> {
    use ferro_hgvs::vcf::vcf_to_genomic_hgvs;

    // Convert to genomic HGVS. A reserved ALT (`*`, `<NON_REF>`, ...) is not a
    // sequence: skip it rather than report an error, and let `diagnostics`
    // count it below.
    let mut genomic_failed: Vec<usize> = Vec::new();
    for (i, alt) in record.alternate.iter().enumerate() {
        if is_reserved_allele(alt) {
            continue;
        }
        match vcf_to_genomic_hgvs(record, i) {
            Ok(variant) => {
                let hgvs = variant.to_string();
                build_warning.note(&mut diagnostics.stderr, &record.chrom, &hgvs);
                match format {
                    "json" => {
                        writeln!(
                            handle,
                            r#"{{"chrom": {}, "pos": {}, "ref": {}, "alt": {}, "hgvs": {}}}"#,
                            json_string(&record.chrom),
                            record.pos,
                            json_string(&record.reference),
                            json_string(alt),
                            json_string(&hgvs)
                        )?;
                    }
                    _ => {
                        writeln!(
                            handle,
                            "{}:{} {}/{} -> {}",
                            record.chrom, record.pos, record.reference, alt, hgvs
                        )?;
                    }
                }
            }
            Err(e) => {
                diagnostics.genomic_failure(record, &e);
                genomic_failed.push(i);
            }
        }
    }

    // Also try transcript-specific conversion if DB is available
    if db.is_empty() {
        diagnostics.record(record, &[], &genomic_failed);
    } else {
        use ferro_hgvs::vcf::MultiIsoformAnnotator;
        let annotator = MultiIsoformAnnotator::new(db);
        let annotated = annotator.annotate_with_failures(record);
        let failures = annotated.as_ref().map_or(&[][..], |(_, f)| f.as_slice());
        diagnostics.record(record, failures, &genomic_failed);
        if let Ok((result, _)) = &annotated {
            for ann in &result.annotations {
                let hgvs = ann.hgvs_string();
                build_warning.note(&mut diagnostics.stderr, &record.chrom, &hgvs);
                match format {
                    "json" => {
                        writeln!(
                            handle,
                            r#"{{"transcript": {}, "gene": {}, "hgvs": {}}}"#,
                            json_string(ann.transcript_accession.as_deref().unwrap_or("")),
                            json_string(ann.gene_symbol.as_deref().unwrap_or("")),
                            json_string(&hgvs)
                        )?;
                    }
                    _ => {
                        writeln!(
                            handle,
                            "  {} ({}) -> {}",
                            ann.transcript_accession.as_deref().unwrap_or("unknown"),
                            ann.gene_symbol.as_deref().unwrap_or(""),
                            hgvs
                        )?;
                    }
                }
            }
        }
    }

    Ok(())
}

fn run_hgvs_to_vcf(
    variant: Option<&str>,
    input: Option<&PathBuf>,
    format: &str,
    _reference: Option<&PathBuf>,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::hgvs::variant::HgvsVariant;
    use ferro_hgvs::vcf::genomic_hgvs_to_vcf;

    // OutputFormat: FromStr is Infallible, so the never-taken error arm falls
    // back to the default (Text) — same idiom as `run_project`. Parsed once and
    // used for every decision below, rather than re-matching the `&str` in
    // parallel: one value read two ways is one of them going stale later.
    let out_format: OutputFormat = format.parse().unwrap_or_default();

    let stdout = io::stdout();
    let mut handle = stdout.lock();

    // Print VCF header if outputting VCF format
    if out_format == OutputFormat::Vcf {
        writeln!(handle, "##fileformat=VCFv4.2")?;
        writeln!(handle, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
    }

    // Convert one description. Returns that record's own failure instead of
    // propagating it out of the command (#1764): a description the converter
    // declines is a property of the *record*, not of the run, so it must not
    // discard the input lines that follow. The set of declined descriptions is
    // growing — #1734 correctly refuses `g.10+2del` and `g.pter_4del`, and the
    // provider-less path declines insertions and deletions by design — so an
    // abort turns one wrong row into a truncated VCF for anyone processing a
    // file.
    //
    // The reporting contract this returns into is the one `run_normalize`,
    // `run_parse` and `run_project` already share: continue, format the
    // diagnostic to stderr with the input line number, count it, and fail the
    // run at the end. `hgvs-to-vcf` was the only batch driver here that did not.
    let convert = |v: &str, handle: &mut io::StdoutLock| -> Result<(), FerroError> {
        let parsed = parse_hgvs(v)?;

        // Only genomic descriptions convert. This used to write an `ERROR: …`
        // line to *stdout*, i.e. into the VCF body, which corrupts a downstream
        // parse — and the run still exited 0, so the failure was invisible. It
        // is a per-record decline like any other and is reported like one.
        let HgvsVariant::Genome(ref gv) = parsed else {
            return Err(FerroError::UnsupportedVariant {
                variant_type: "only genomic (g.) descriptions convert to VCF".to_string(),
            });
        };

        let vcf = genomic_hgvs_to_vcf(gv)?;
        // A failed write to the result stream must not be reported as success:
        // count it so the exit status reflects the truncated output. Same
        // reasoning as `run_project`'s write-failure arm.
        let io_err = |e: io::Error| FerroError::Io { msg: e.to_string() };
        match out_format {
            OutputFormat::Vcf => writeln!(handle, "{}", vcf).map_err(io_err),
            OutputFormat::Json => writeln!(
                handle,
                r#"{{"hgvs": "{}", "chrom": "{}", "pos": {}, "ref": "{}", "alt": "{}"}}"#,
                v,
                vcf.chrom,
                vcf.pos,
                vcf.reference,
                vcf.alternate.first().unwrap_or(&String::new())
            )
            .map_err(io_err),
            OutputFormat::Text => writeln!(
                handle,
                "{} -> {}:{}:{}/{}",
                v,
                vcf.chrom,
                vcf.pos,
                vcf.reference,
                vcf.alternate.first().unwrap_or(&String::new())
            )
            .map_err(io_err),
        }
    };

    // Diagnostics go to stderr, never to the result stream, and carry the
    // 1-based input line so the caller can tell *which* row was declined.
    // Format-aware (`--format json` stays parseable) because it routes through
    // the same helper the sibling drivers use.
    let report = |v: &str, e: &FerroError, line: Option<usize>| {
        let _ = cli_output_error_with_context(&mut io::stderr(), v, e, out_format, line);
    };

    let mut error_count = 0usize;

    if let Some(v) = variant {
        // Single-variant path: no line number, there being no file to number
        // lines in. Mirrors `run_normalize`/`run_project`, which special-case it
        // the same way.
        if let Err(e) = convert(v, &mut handle) {
            report(v, &e, None);
            error_count += 1;
        }
    } else if let Some(input_path) = input {
        let file = std::fs::File::open(input_path)?;
        let reader = io::BufReader::new(file);
        for (line_num, line) in reader.lines().enumerate() {
            let line = line?;
            // `process_input_line` in place of the ad-hoc trim/`#` test this
            // used to do: it is what the three sibling drivers use, and it also
            // strips a UTF-8 BOM on the first line and trailing inline comments.
            if let Some(v) = process_input_line(&line, line_num == 0) {
                if let Err(e) = convert(v, &mut handle) {
                    report(v, &e, Some(line_num + 1));
                    error_count += 1;
                }
            }
        }
    } else {
        let stdin = io::stdin();
        for (line_num, line) in stdin.lock().lines().enumerate() {
            let line = line?;
            if let Some(v) = process_input_line(&line, line_num == 0) {
                if let Err(e) = convert(v, &mut handle) {
                    report(v, &e, Some(line_num + 1));
                    error_count += 1;
                }
            }
        }
    }

    // A run that declined some records is a failure: the caller must be able to
    // tell a complete conversion from a partial one. Same terminal shape as the
    // three sibling drivers, so `hgvs-to-vcf` reports partial failure exactly
    // the way `normalize`, `parse` and `project` already do.
    if error_count > 0 {
        Err(format!("{} variant(s) failed to convert", error_count).into())
    } else {
        Ok(())
    }
}

/// Outcome of processing one input line in the batch normalize/parse driver.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LineStatus {
    /// Line was blank/comment and produced no output (not counted).
    Skipped,
    /// Variant processed successfully.
    Ok,
    /// Variant failed (error already formatted into `stderr`).
    Err,
}

/// One input line's fully-formatted output, captured into per-line buffers so
/// the batch driver can write results in input order regardless of whether they
/// were produced serially or in parallel.
struct LineResult {
    /// Bytes destined for the order-critical stdout/file stream.
    stdout: Vec<u8>,
    /// Bytes destined for stderr (warnings and/or error diagnostics).
    stderr: Vec<u8>,
    status: LineStatus,
}

impl LineResult {
    fn skipped() -> Self {
        LineResult {
            stdout: Vec::new(),
            stderr: Vec::new(),
            status: LineStatus::Skipped,
        }
    }
}

/// Write the `normalize --format tsv` header row, when that is the format.
///
/// Deliberately called only once the run's input is known to be readable: writing
/// it while opening the output stream made `--input missing.txt` leave behind a
/// header-only artifact byte-identical to the one a *successful* empty-input run
/// produces, with nothing on the output stream to tell the two apart.
fn write_tsv_header<W: Write>(writer: &mut W, tsv: bool) -> io::Result<()> {
    if tsv {
        writeln!(writer, "{}", NORMALIZE_TSV_HEADER)?;
    }
    Ok(())
}

/// Number of input lines processed per batch before their results are written.
/// Bounds memory (only one chunk is in flight) while giving rayon enough work
/// per fan-out to amortize scheduling overhead.
///
/// Re-exported from the library rather than defined twice: #975 built the
/// streaming batch API on this same engine, and two copies of the number would
/// have been two things to drift apart.
const BATCH_CHUNK_LINES: usize = ferro_hgvs::batch::BATCH_CHUNK_ITEMS;

/// Drive a batch of input lines through `item`, writing each line's output in
/// input order. With `workers <= 1` the work runs serially; with `workers > 1`
/// each chunk is mapped across a dedicated rayon pool (order preserved by
/// `par_iter().collect()`), then drained serially. Returns
/// `(total, success, error)` counts (skipped lines are not counted).
fn run_batch<I, F>(
    lines: I,
    writer: &mut dyn Write,
    workers: usize,
    item: &F,
) -> io::Result<(usize, usize, usize)>
where
    I: Iterator<Item = io::Result<String>>,
    F: Fn(usize, &str) -> LineResult + Sync,
{
    let pool = if workers > 1 {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .map_err(|e| io::Error::other(e.to_string()))?,
        )
    } else {
        None
    };
    let stderr = io::stderr();

    let mut counts = (0usize, 0usize, 0usize);
    let mut chunk: Vec<(usize, String)> = Vec::with_capacity(BATCH_CHUNK_LINES);
    for (line_num, line) in lines.enumerate() {
        chunk.push((line_num, line?));
        if chunk.len() >= BATCH_CHUNK_LINES {
            flush_chunk(&chunk, pool.as_ref(), item, writer, &stderr, &mut counts)?;
            chunk.clear();
        }
    }
    flush_chunk(&chunk, pool.as_ref(), item, writer, &stderr, &mut counts)?;
    Ok(counts)
}

/// Process one chunk (in parallel when `pool` is `Some`, else serially) and
/// write its results to `writer`/`stderr` in input order, updating
/// `(total, success, error)`.
fn flush_chunk<F>(
    chunk: &[(usize, String)],
    pool: Option<&rayon::ThreadPool>,
    item: &F,
    writer: &mut dyn Write,
    stderr: &io::Stderr,
    counts: &mut (usize, usize, usize),
) -> io::Result<()>
where
    F: Fn(usize, &str) -> LineResult + Sync,
{
    if chunk.is_empty() {
        return Ok(());
    }
    let results: Vec<LineResult> = match pool {
        Some(p) => p.install(|| chunk.par_iter().map(|(ln, l)| item(*ln, l)).collect()),
        None => chunk.iter().map(|(ln, l)| item(*ln, l)).collect(),
    };
    let mut err_handle = stderr.lock();
    for r in &results {
        match r.status {
            LineStatus::Skipped => continue,
            LineStatus::Ok => {
                counts.0 += 1;
                counts.1 += 1;
            }
            LineStatus::Err => {
                counts.0 += 1;
                counts.2 += 1;
            }
        }
        if !r.stdout.is_empty() {
            writer.write_all(&r.stdout)?;
        }
        if !r.stderr.is_empty() {
            err_handle.write_all(&r.stderr)?;
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn run_normalize(
    variant: Option<&str>,
    input: Option<&PathBuf>,
    output: Option<&PathBuf>,
    format: &str,
    reference: Option<&PathBuf>,
    timing: Option<&PathBuf>,
    workers: usize,
    error_config: &ErrorConfig,
    strict_reference: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::commands::create_reference_provider;
    use std::time::Instant;

    let preprocessor = error_config.preprocessor();
    // #1181: the error configuration must reach the *normalizer*, not just the
    // preprocessor, or every `--error-mode` (and every `--ignore`/`--reject`
    // override, which `build_error_config` folds into the same `ErrorConfig`)
    // is silently discarded and all modes behave as lenient.
    // `for_entry_point` takes the error configuration as a required argument,
    // so the omission cannot recur at this call site (#1197). It is not a
    // whole-crate guarantee — see the constructor's docs and the entry-point
    // scan in `tests/it/issue_1197_required_error_config.rs`.
    // 3' is the only direction ferro shifts (`normalization-rules.md` rule 6); naming it
    // explicitly here rather than relying on `Default` matches how `project`
    // has always done it below.
    let config = NormalizeConfig::for_entry_point(
        ferro_hgvs::normalize::ShuffleDirection::ThreePrime,
        error_config.clone(),
    );

    // Create reference provider from directory
    let provider = create_reference_provider(reference.map(|p| p.as_path()), strict_reference)?;
    let normalizer = Normalizer::with_config(provider, config);

    // Print capability summary
    print_normalize_capabilities_dir(reference);

    // Create output writer - either file or stdout. Both are wrapped in a
    // `BufWriter`. Output is written a record at a time (one `write_all`/`writeln!`
    // per line), and bare `io::stdout()` is a `LineWriter` that issues a syscall
    // for every newline-terminated line — roughly one write per record on a large
    // run. Batching into 8 KiB blocks cuts that to one syscall per block; the file
    // path was already buffered this way. The `BufWriter` flushes on the explicit
    // `flush()`/drop the file path already relied on, so output is unaffected.
    let mut writer: Box<dyn Write> = match output {
        Some(path) => Box::new(BufWriter::new(File::create(path)?)),
        None => Box::new(BufWriter::new(io::stdout())),
    };
    let mut error_count = 0usize;
    let mut success_count = 0usize;
    let mut total_count = 0usize;
    let start = Instant::now();

    // TSV is a *reporting* format rather than a per-variant rendering: every
    // input becomes exactly one row (failures included), so it needs its own
    // per-variant path and a header written before any row. Keeping it entirely
    // out of `process` below is what guarantees `text` and `json` output is
    // byte-for-byte unchanged.
    let tsv = format == "tsv";
    // Counted separately from success/error because only TSV reports it, and the
    // batch driver's per-line closure must be `Sync` (it may run on a rayon
    // pool), so the counter cannot be a captured `&mut usize`.
    let changed_count = AtomicUsize::new(0);

    // Render one input variant as a TSV row, classifying a failure by the phase
    // it happened in. `line` is the 1-based input line number, or `None` for a
    // single positional variant, which has no line context. Warnings go to `err`
    // in the same shape as the text format *and* into the row's `detail`, so a
    // lenient-mode correction is both greppable where it always was and
    // correlatable to the row it explains.
    let tsv_row = |line: Option<usize>, v: &str, err: &mut dyn Write| -> (String, LineStatus) {
        use ferro_hgvs::cli::{NormalizeTsvFailure, NormalizeTsvOutcome};

        let failed = |phase: NormalizeTsvFailure, detail: &str| -> (String, LineStatus) {
            (
                normalize_tsv_row(line, v, NormalizeTsvOutcome::Failed(phase, detail)).row,
                LineStatus::Err,
            )
        };

        let mut preprocess_result = preprocessor.preprocess(v);
        if let Some(rejection) = preprocess_result.take_rejection_error() {
            return failed(NormalizeTsvFailure::Preprocess, &rejection.to_string());
        }
        // Owned rather than borrowed from `preprocess_result`, because the
        // normalizer's warnings are rendered on demand (`Display`) and so have
        // nothing to borrow from. Both phases end up in one list; the code
        // namespaces keep them apart (`W1001` vs `MEMBERS_COALESCED_…`).
        let mut corrections: Vec<(String, String)> = preprocess_result
            .warnings
            .iter()
            .map(|w| (w.error_type.code().to_string(), w.message.clone()))
            .collect();
        for warning in &preprocess_result.warnings {
            let _ = writeln!(
                err,
                "warning[{}]: {}",
                warning.error_type.code(),
                warning.message
            );
        }
        let parsed = match parse_hgvs(&preprocess_result.preprocessed) {
            Ok(parsed) => parsed,
            Err(e) => return failed(NormalizeTsvFailure::Parse, &e.to_string()),
        };
        // `normalize_with_diagnostics`, not `normalize`: the latter discards the
        // normalizer's warnings (see its doc comment), which left every
        // normalizer-generated diagnostic — W5005 coalescing, ins-payload
        // expansion, W5001 lenient reference correction — unreachable from
        // `ferro normalize` in every format and every error mode. The normalized
        // variant is the same one either way; both exits share
        // `normalize_core_checked`.
        match normalizer.normalize_with_diagnostics(&parsed) {
            Ok(diagnosed) => {
                let normalized = diagnosed.result;
                for warning in &diagnosed.warnings {
                    let _ = writeln!(err, "warning[{}]: {}", warning.code(), warning);
                    corrections.push((warning.code().to_string(), warning.to_string()));
                }
                let normalized_str = normalized.to_string();
                let corrections_view: Vec<(&str, &str)> = corrections
                    .iter()
                    .map(|(code, message)| (code.as_str(), message.as_str()))
                    .collect();
                let row = normalize_tsv_row(
                    line,
                    v,
                    NormalizeTsvOutcome::Normalized {
                        normalized: normalized_str.as_str(),
                        corrections: &corrections_view,
                    },
                );
                // The verdict comes back from the renderer rather than being
                // recomputed here, so the summary's `changed` count and the
                // column cannot drift apart.
                if row.changed {
                    changed_count.fetch_add(1, Ordering::Relaxed);
                }
                (row.row, LineStatus::Ok)
            }
            Err(e) => failed(NormalizeTsvFailure::Normalize, &e.to_string()),
        }
    };

    // Per-line work, factored so it can run serially or in parallel: `out`
    // receives the success output (the order-critical stdout/file stream) and
    // `err` receives text-mode warnings. Both are written into per-line buffers
    // by the batch driver, so parallel output is byte-identical to serial.
    let process = |v: &str, out: &mut dyn Write, err: &mut dyn Write| -> Result<(), FerroError> {
        // Preprocess input according to error mode
        let mut preprocess_result = preprocessor.preprocess(v);
        if let Some(rejection) = preprocess_result.take_rejection_error() {
            // Preprocessing rejected the input: surface the phase's own
            // diagnosis (message, span, and structured code), not a summary
            // built from the — deliberately empty — warning list (#1162).
            return Err(rejection);
        }

        let parsed = parse_hgvs(&preprocess_result.preprocessed)?;
        // `normalize_with_diagnostics`, not `normalize` — see the comment on the
        // TSV path above. Same normalized variant, plus the warnings the quiet
        // exit throws away.
        let diagnosed = normalizer.normalize_with_diagnostics(&parsed)?;
        let normalized = diagnosed.result;
        match format {
            "json" => {
                let corrections: Vec<String> = preprocess_result
                    .warnings
                    .iter()
                    .map(|w| {
                        format!(
                            r#"{{"code":"{}","message":"{}"}}"#,
                            w.error_type.code(),
                            w.message.replace('"', "\\\"")
                        )
                    })
                    .collect();
                // A separate key from `corrections`, which is the preprocessor's
                // population: these are raised by the normalizer and carry its
                // own code namespace. Always emitted, `[]` included, so a
                // consumer can index `.warnings` unconditionally — matching what
                // `ferro project --format json` does (#1182).
                let warnings: Vec<String> = diagnosed
                    .warnings
                    .iter()
                    .map(|w| {
                        format!(
                            r#"{{"code":"{}","message":"{}"}}"#,
                            w.code(),
                            w.to_string().replace('"', "\\\"")
                        )
                    })
                    .collect();
                writeln!(
                    out,
                    r#"{{"input": "{}", "output": "{}", "status": "ok", "corrections": [{}], "warnings": [{}]}}"#,
                    v,
                    normalized,
                    corrections.join(","),
                    warnings.join(",")
                )
                .map_err(|e| FerroError::Io { msg: e.to_string() })?;
            }
            _ => {
                // Emit warnings to the stderr buffer if any
                for warning in &preprocess_result.warnings {
                    writeln!(
                        err,
                        "warning[{}]: {}",
                        warning.error_type.code(),
                        warning.message
                    )
                    .map_err(|e| FerroError::Io { msg: e.to_string() })?;
                }
                // Then the normalizer's own, in the same shape. The two phases
                // stay distinguishable by code namespace: the preprocessor's are
                // `W`-numbered SVA codes, the normalizer's are the stable
                // SCREAMING_SNAKE names (`MEMBERS_COALESCED_FROM_REPORTED_FORM`,
                // `INSERTED_SEQUENCE_EXPANDED`, `REFSEQ_MISMATCH`, …).
                for warning in &diagnosed.warnings {
                    writeln!(err, "warning[{}]: {}", warning.code(), warning)
                        .map_err(|e| FerroError::Io { msg: e.to_string() })?;
                }
                // Format the normalized variant once and reuse it for both the
                // unchanged-vs-changed comparison and the written output. The
                // previous code called `normalized.to_string()` for the compare
                // and then formatted `normalized` again in `writeln!`, paying
                // the `Display` cost twice per line (~8% of a batch run).
                let normalized_str = normalized.to_string();
                if v == normalized_str {
                    writeln!(out, "{}", normalized_str)
                        .map_err(|e| FerroError::Io { msg: e.to_string() })?;
                } else {
                    writeln!(out, "{} -> {}", v, normalized_str)
                        .map_err(|e| FerroError::Io { msg: e.to_string() })?;
                }
            }
        }
        Ok(())
    };

    if let Some(v) = variant {
        // Single-variant path: unchanged (no line context, errors via
        // `output_error`). Warnings go straight to the live stderr.
        total_count += 1;
        let mut stderr = io::stderr();
        if tsv {
            // A failure is a row here too, so `--format tsv` on one positional
            // variant reports the same way as a one-line `--input` file — except
            // for the `line` column, which is empty because there is no file to
            // number lines in.
            write_tsv_header(&mut writer, tsv)?;
            let (row, status) = tsv_row(None, v, &mut stderr);
            writeln!(writer, "{}", row)?;
            if status == LineStatus::Ok {
                success_count += 1;
            } else {
                error_count += 1;
            }
        } else if let Err(e) = process(v, &mut writer, &mut stderr) {
            output_error(v, &e, format)?;
            error_count += 1;
        } else {
            success_count += 1;
        }
    } else {
        // Batch path (file or stdin): each input line is turned into a
        // `LineResult` (success output + warnings/error pre-formatted into
        // per-line buffers) by `item`, then `run_batch` writes them in input
        // order — serially or, when `workers > 1`, across a rayon pool. Because
        // every line is formatted into its own buffers with the exact same
        // code, parallel output is byte-identical to serial.
        let format_owned: OutputFormat = format.parse().unwrap_or_default();
        let item = |line_num: usize, line: &str| -> LineResult {
            let is_first = line_num == 0;
            let Some(variant_str) = process_input_line(line, is_first) else {
                return LineResult::skipped();
            };
            if tsv {
                // One row per line, failures included: the row *is* the error
                // report, so nothing goes to the per-line stderr buffer except
                // preprocessing warnings.
                let mut err = Vec::new();
                let (row, status) = tsv_row(Some(line_num + 1), variant_str, &mut err);
                let mut out = Vec::new();
                let _ = writeln!(out, "{}", row);
                return LineResult {
                    stdout: out,
                    stderr: err,
                    status,
                };
            }
            let mut out = Vec::new();
            let mut err = Vec::new();
            let status = match process(variant_str, &mut out, &mut err) {
                Ok(()) => LineStatus::Ok,
                Err(e) => {
                    // Mirror `output_error_with_line`: format the error (with
                    // 1-based line number) into the per-line stderr buffer.
                    let _ = cli_output_error_with_context(
                        &mut err,
                        variant_str,
                        &e,
                        format_owned,
                        Some(line_num + 1),
                    );
                    LineStatus::Err
                }
            };
            LineResult {
                stdout: out,
                stderr: err,
                status,
            }
        };

        let (t, s, er) = if let Some(input_path) = input {
            // Open before the header is written: a missing input file must not
            // leave a header-only artifact behind (see `write_tsv_header`).
            let file = std::fs::File::open(input_path)?;
            write_tsv_header(&mut writer, tsv)?;
            run_batch(
                io::BufReader::new(file).lines(),
                &mut writer,
                workers,
                &item,
            )?
        } else {
            let stdin = io::stdin();
            let reader = stdin.lock();
            write_tsv_header(&mut writer, tsv)?;
            run_batch(reader.lines(), &mut writer, workers, &item)?
        };
        total_count += t;
        success_count += s;
        error_count += er;
    }

    // The reference provider (cdot maps + FASTA index, ~1.4 GB) is owned by
    // `normalizer`. Running its destructor here only frees memory the OS
    // reclaims at process exit anyway — on a batch run ~10% of wall time is
    // spent walking the millions of map entries to drop them. Both `process` and
    // `tsv_row` borrowed `normalizer`, but the last use of either is above, so
    // those borrows have already ended; leak `normalizer` so the process can exit
    // without the teardown. `writer` is independent (output is passed in, not
    // captured) and still flushes on its own drop, so this does not affect output.
    std::mem::forget(normalizer);

    // Flush the output writer before returning, for every format — not just TSV.
    // Both arms are now `BufWriter`s (file and stdout), and a `BufWriter`'s `Drop`
    // swallows a write error, so an explicit flush is what turns a failed write
    // (broken pipe, ENOSPC, `--output` to a full disk) into a reported failure
    // rather than a silent exit-0 with truncated output. It must also precede the
    // TSV summary below, which otherwise asserts rows that a failed write dropped.
    writer.flush()?;

    // The run summary answers "how many of my variants changed?" without the
    // caller having to re-read the table. It goes to stderr so the output stream
    // stays a table whose every line is a row.
    if tsv {
        eprintln!(
            "{}",
            normalize_tsv_summary(
                total_count,
                changed_count.load(Ordering::Relaxed),
                error_count
            )
        );
    }

    let elapsed = start.elapsed();

    // Write timing info if requested
    if let Some(timing_path) = timing {
        let timing_info =
            ferro_hgvs::commands::TimingInfo::new(total_count, success_count, elapsed);
        ferro_hgvs::commands::write_timing(&timing_info, timing_path)?;
    }

    if error_count > 0 {
        Err(format!("{} variant(s) failed to normalize", error_count).into())
    } else {
        Ok(())
    }
}

#[allow(clippy::too_many_arguments)]
fn run_project(
    variant: Option<&str>,
    axis: &str,
    transcript: Option<&str>,
    input: Option<&PathBuf>,
    output: Option<&PathBuf>,
    format: &str,
    reference: &Path,
    strict_reference: bool,
    error_config: &ErrorConfig,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::cli::format::{output_project_error, output_projection};
    use ferro_hgvs::cli::project::AxisOutcome;
    use ferro_hgvs::cli::{project_axis, Axis, OutputFormat};
    use ferro_hgvs::data::cdot::CdotMapper;
    use ferro_hgvs::data::projection::Projector;
    use ferro_hgvs::project::VariantProjector;
    use ferro_hgvs::reference::multi_fasta::{LoadOptions, MultiFastaProvider};
    use std::sync::Arc;

    let axis = Axis::parse(axis).expect("clap value_parser guarantees a valid axis");
    // OutputFormat: FromStr (Infallible) — use the inherent str::parse so no
    // `use std::str::FromStr` is needed; Default = Text covers the never-taken err arm.
    let out_format: OutputFormat = format.parse().unwrap_or_default();

    // Build the projector. The Box<dyn ReferenceProvider> from
    // create_reference_provider is not Clone, and VariantProjector requires
    // P: Clone. MultiFastaProvider is itself NOT Clone, but `Arc<T>` has a
    // blanket `impl ReferenceProvider` (reference/provider.rs) and is Clone, so
    // build the concrete provider, extract the owned cdot, then project through
    // an Arc.
    let manifest_path = reference.join("manifest.json");
    let provider = MultiFastaProvider::from_manifest_with_options(
        &manifest_path,
        LoadOptions {
            strict_identity: strict_reference,
            ..Default::default()
        },
    )?;
    // Extract owned cdot BEFORE moving the provider into the Arc.
    let cdot = provider
        .cdot_mapper()
        .cloned()
        .unwrap_or_else(CdotMapper::new);
    let provider = Arc::new(provider);
    // #1182: `project` normalizes its input before projecting, so the error
    // configuration has to reach that normalizer or every normalizer-level
    // diagnostic (W4004 among them) is unreachable — the same defect #1181
    // fixed on `normalize`. This is what makes `--error-mode strict` reach the
    // normalizer here.
    //
    // It does *not* make the whole `ErrorConfig` effective on `project`:
    // unlike `run_normalize` and `run_parse`, this path never builds
    // `error_config.preprocessor()`, so the preprocessing half of `--ignore` /
    // `--reject` is still discarded. That is a pre-existing gap of the same
    // family as #1181, out of scope here; noted so the line above is not read
    // as a stronger claim than it makes.
    //
    // No subcommand has a direction flag any more; naming the 3' default explicitly is the
    // price of a constructor that cannot silently default the error
    // configuration (#1197), and it documents the choice at the call site.
    let projector = VariantProjector::new(Projector::new(cdot), provider).with_normalize_config(
        ferro_hgvs::normalize::NormalizeConfig::for_entry_point(
            ferro_hgvs::normalize::ShuffleDirection::ThreePrime,
            error_config.clone(),
        ),
    );

    // Both arms are buffered: output is written a record at a time and bare
    // `io::stdout()` is a `LineWriter` that syscalls per line — see `run_normalize`.
    let mut writer: Box<dyn Write> = match output {
        Some(path) => Box::new(BufWriter::new(File::create(path)?)),
        None => Box::new(BufWriter::new(io::stdout())),
    };
    let mut error_count = 0usize;

    let process = |v: &str, writer: &mut dyn Write, line: Option<usize>| -> bool {
        let parsed = match parse_hgvs(v) {
            Ok(p) => p,
            Err(e) => {
                let _ = cli_output_error_with_context(&mut io::stderr(), v, &e, out_format, line);
                return false;
            }
        };
        match project_axis(&projector, &parsed, axis, transcript) {
            Ok(outcome) => {
                // #1182: surface the normalization warnings the projection
                // carried. Text mode sends them to stderr so the result stream
                // stays one line per variant and pipelines are unaffected —
                // matching how `run_normalize` reports its warnings. JSON mode
                // carries them inside the object instead (see
                // `output_projection`), so emitting them here too would
                // duplicate them.
                if out_format != OutputFormat::Json {
                    let warnings = match &outcome {
                        AxisOutcome::Rendered { warnings, .. } => warnings,
                        AxisOutcome::Unavailable { warnings, .. } => warnings,
                    };
                    for w in warnings {
                        let _ = writeln!(io::stderr(), "warning[{}]: {}", w.code, w.message);
                    }
                }
                // A failed write to the result stream (e.g. a full or unwritable
                // --output file) must not be reported as success; count it so the
                // exit code reflects the truncated output. (A broken pipe from a
                // downstream `| head` lands here too and exits nonzero, which is
                // acceptable — the output was genuinely truncated.)
                if let Err(e) = output_projection(writer, v, axis, &outcome, out_format, line) {
                    let _ = writeln!(
                        io::stderr(),
                        "ERROR: failed writing output for {}: {}",
                        v,
                        e
                    );
                    return false;
                }
                true
            }
            Err(e) => {
                // Format-aware so `--format json` stays parseable (parity with the
                // parse-error path above, which uses cli_output_error_with_context).
                let _ = output_project_error(&mut io::stderr(), v, &e.0, out_format, line);
                false
            }
        }
    };

    if let Some(v) = variant {
        if !process(v, &mut writer, None) {
            error_count += 1;
        }
    } else if let Some(input_path) = input {
        let file = std::fs::File::open(input_path)?;
        let reader = io::BufReader::new(file);
        for (line_num, line) in reader.lines().enumerate() {
            let line = line?;
            if let Some(vs) = process_input_line(&line, line_num == 0) {
                if !process(vs, &mut writer, Some(line_num + 1)) {
                    error_count += 1;
                }
            }
        }
    } else {
        let stdin = io::stdin();
        for (line_num, line) in stdin.lock().lines().enumerate() {
            let line = line?;
            if let Some(vs) = process_input_line(&line, line_num == 0) {
                if !process(vs, &mut writer, Some(line_num + 1)) {
                    error_count += 1;
                }
            }
        }
    }

    // Flush the BufWriter explicitly so a write error surfaces here rather than
    // being silently swallowed by the drop-time flush (parity with run_parse).
    writer.flush()?;

    if error_count > 0 {
        Err(format!("{} variant(s) failed to project", error_count).into())
    } else {
        Ok(())
    }
}

/// Resolve the transcript a `ferro mutalyzer` view is computed against.
///
/// `--transcript` wins when given. Otherwise a transcript-coordinate input
/// (`c.`/`n.`/`r.`) carries its transcript in its own accession; a genomic (or
/// any other) input names none, so `--transcript` is required — returned as the
/// `Err` message to print, so the common mistake earns a clear diagnosis rather
/// than an obscure projection failure against a chromosome accession.
fn resolve_mutalyzer_transcript(
    parsed: &ferro_hgvs::HgvsVariant,
    transcript: Option<&str>,
) -> Result<String, String> {
    use ferro_hgvs::CoordinateAxis;
    if let Some(t) = transcript {
        return Ok(t.to_string());
    }
    // A transcript-coordinate input names its own transcript. Use the BARE
    // accession: the projector looks the transcript up by id, and a compound
    // input's genomic-context wrapper (`NC_…(NM_…)`) is not one.
    let axis = match parsed.coordinate_axis() {
        Some(CoordinateAxis::Coding | CoordinateAxis::NonCoding | CoordinateAxis::Rna) => {
            return parsed
                .accession()
                .map(|accession| accession.transcript_accession())
                .ok_or_else(|| "--transcript is required".to_string());
        }
        Some(
            CoordinateAxis::Genomic | CoordinateAxis::Mitochondrial | CoordinateAxis::Circular,
        ) => "genomic",
        Some(CoordinateAxis::Protein) => "protein",
        None => return Err("--transcript is required".to_string()),
    };
    Err(format!("--transcript is required for a {axis} input"))
}

/// `ferro mutalyzer`: a Mutalyzer-style multi-axis view of each input, computed
/// by ferro. Interface-compatible with Mutalyzer's `/normalize` (one object with
/// the normalized form plus the equivalent axes and warnings); the values are
/// ferro's own conformant output. Reuses `run_project`'s reference-loading path.
#[allow(clippy::too_many_arguments)]
fn run_mutalyzer(
    variant: Option<&str>,
    transcript: Option<&str>,
    input: Option<&PathBuf>,
    output: Option<&PathBuf>,
    format: &str,
    reference: &Path,
    strict_reference: bool,
    error_config: &ErrorConfig,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::data::cdot::CdotMapper;
    use ferro_hgvs::data::projection::Projector;
    use ferro_hgvs::project::VariantProjector;
    use ferro_hgvs::reference::multi_fasta::{LoadOptions, MultiFastaProvider};
    use std::sync::Arc;

    // Parse once so errors can be reported in the requested format (parity with
    // `run_project`, whose error stream stays parseable under `--format json`).
    let out_format: OutputFormat = format.parse().unwrap_or_default();
    let want_json = out_format == OutputFormat::Json;

    // Build the projector (same reference-loading path as `run_project`).
    let manifest_path = reference.join("manifest.json");
    let provider = MultiFastaProvider::from_manifest_with_options(
        &manifest_path,
        LoadOptions {
            strict_identity: strict_reference,
            ..Default::default()
        },
    )?;
    let cdot = provider
        .cdot_mapper()
        .cloned()
        .unwrap_or_else(CdotMapper::new);
    let provider = Arc::new(provider);
    let projector = VariantProjector::new(Projector::new(cdot), provider).with_normalize_config(
        ferro_hgvs::normalize::NormalizeConfig::for_entry_point(
            ferro_hgvs::normalize::ShuffleDirection::ThreePrime,
            error_config.clone(),
        ),
    );

    // The `--ignore`/`--reject` preprocessing stage, same as `run_normalize` and
    // `run_parse` build it (#1181 family): `--reject` rejects the input here and
    // `--ignore` suppresses preprocessing warnings. The normalizer-directed half
    // of the same `ErrorConfig` reaches projection via `for_entry_point` above,
    // so this closes the gap `run_project` still carries.
    let preprocessor = error_config.preprocessor();

    let mut writer: Box<dyn Write> = match output {
        Some(path) => Box::new(BufWriter::new(File::create(path)?)),
        None => Box::new(io::stdout()),
    };
    let mut error_count = 0usize;

    let process = |v: &str, writer: &mut dyn Write, line: Option<usize>| -> bool {
        // Preprocess first so `--reject`/`--ignore` take effect. Errors echo the
        // raw `v`; parsing and projection use the (possibly corrected) result,
        // and `MutalyzerResult.input` echoes what was actually resolved.
        let mut pre = preprocessor.preprocess(v);
        if let Some(rejection) = pre.take_rejection_error() {
            let _ =
                cli_output_error_with_context(&mut io::stderr(), v, &rejection, out_format, line);
            return false;
        }
        let parsed = match parse_hgvs(&pre.preprocessed) {
            Ok(p) => p,
            Err(e) => {
                let _ = cli_output_error_with_context(&mut io::stderr(), v, &e, out_format, line);
                return false;
            }
        };
        let tx = match resolve_mutalyzer_transcript(&parsed, transcript) {
            Ok(tx) => tx,
            Err(msg) => {
                // Route through the same format-aware diagnostic stream the parse
                // and projection branches use, so `--format json` keeps a
                // parseable error object instead of this one plain-text line.
                let err = FerroError::UnsupportedProjection { reason: msg };
                let _ = cli_output_error_with_context(&mut io::stderr(), v, &err, out_format, line);
                return false;
            }
        };
        match projector.mutalyzer(
            &pre.preprocessed,
            &tx,
            ferro_hgvs::ProteinRenderStyle::default(),
        ) {
            Ok(mut result) => {
                // Preserve the `--ignore`/`--reject` preprocessor's correction
                // warnings: `projector.mutalyzer` only sees `pre.preprocessed`,
                // so it cannot reconstruct these. The view carries its warnings
                // inline (JSON `warnings` and the text `Warnings:` block alike),
                // so folding them into `result.warnings` surfaces them in both
                // formats — the same list `--ignore` empties, so it stays
                // consistent with `ferro normalize`. Codes namespace-distinguish
                // the preprocessor's `W####` from the normalizer's.
                for w in &pre.warnings {
                    result.warnings.push(ferro_hgvs::project::MutalyzerWarning {
                        code: w.error_type.code().to_string(),
                        message: w.message.clone(),
                    });
                }
                let rendered = if want_json {
                    serde_json::to_writer(&mut *writer, &result)
                        .map_err(|e| e.to_string())
                        .and_then(|()| writeln!(writer).map_err(|e| e.to_string()))
                } else {
                    // `Display` does not end in a newline, so a single trailing
                    // blank line separates records consistently in text mode.
                    write!(writer, "{result}\n\n").map_err(|e| e.to_string())
                };
                if let Err(e) = rendered {
                    let _ = writeln!(io::stderr(), "ERROR: failed writing output for {v}: {e}");
                    return false;
                }
                true
            }
            Err(e) => {
                let _ = cli_output_error_with_context(&mut io::stderr(), v, &e, out_format, line);
                false
            }
        }
    };

    if let Some(v) = variant {
        if !process(v, &mut writer, None) {
            error_count += 1;
        }
    } else if let Some(input_path) = input {
        let file = std::fs::File::open(input_path)?;
        let reader = io::BufReader::new(file);
        for (line_num, line) in reader.lines().enumerate() {
            let line = line?;
            if let Some(vs) = process_input_line(&line, line_num == 0) {
                if !process(vs, &mut writer, Some(line_num + 1)) {
                    error_count += 1;
                }
            }
        }
    } else {
        let stdin = io::stdin();
        for (line_num, line) in stdin.lock().lines().enumerate() {
            let line = line?;
            if let Some(vs) = process_input_line(&line, line_num == 0) {
                if !process(vs, &mut writer, Some(line_num + 1)) {
                    error_count += 1;
                }
            }
        }
    }

    writer.flush()?;

    if error_count > 0 {
        Err(format!("{} variant(s) failed", error_count).into())
    } else {
        Ok(())
    }
}

#[allow(clippy::too_many_arguments)]
fn run_parse(
    variant: Option<&str>,
    input: Option<&PathBuf>,
    output: Option<&PathBuf>,
    format: &str,
    timing: Option<&PathBuf>,
    workers: usize,
    error_config: &ErrorConfig,
) -> Result<(), Box<dyn std::error::Error>> {
    use std::time::Instant;

    let preprocessor = error_config.preprocessor();

    // Create output writer - either file or stdout, both buffered — see
    // `run_normalize` for why stdout is wrapped in a `BufWriter`.
    let mut writer: Box<dyn Write> = match output {
        Some(path) => Box::new(BufWriter::new(File::create(path)?)),
        None => Box::new(BufWriter::new(io::stdout())),
    };
    let mut error_count = 0usize;
    let mut success_count = 0usize;
    let mut total_count = 0usize;
    let start = Instant::now();

    // Per-line work, factored so it can run serially or in parallel: `out`
    // receives the success output (the order-critical stdout/file stream) and
    // `err` receives text-mode warnings. Mirrors `run_normalize`'s `process`.
    let process = |v: &str, out: &mut dyn Write, err: &mut dyn Write| -> Result<(), FerroError> {
        // Preprocess input according to error mode
        let mut preprocess_result = preprocessor.preprocess(v);
        if let Some(rejection) = preprocess_result.take_rejection_error() {
            // Preprocessing rejected the input: surface the phase's own
            // diagnosis (message, span, and structured code), not a summary
            // built from the — deliberately empty — warning list (#1162).
            return Err(rejection);
        }

        let parsed = parse_hgvs(&preprocess_result.preprocessed)?;
        match format {
            "json" => {
                let corrections: Vec<String> = preprocess_result
                    .warnings
                    .iter()
                    .map(|w| {
                        format!(
                            r#"{{"code":"{}","message":"{}"}}"#,
                            w.error_type.code(),
                            w.message.replace('"', "\\\"")
                        )
                    })
                    .collect();
                writeln!(
                    out,
                    r#"{{"input": "{}", "parsed": "{}", "status": "ok", "corrections": [{}]}}"#,
                    v,
                    parsed,
                    corrections.join(",")
                )
                .map_err(|e| FerroError::Io { msg: e.to_string() })?;
            }
            _ => {
                // Emit warnings to the stderr buffer if any
                for warning in &preprocess_result.warnings {
                    writeln!(
                        err,
                        "warning[{}]: {}",
                        warning.error_type.code(),
                        warning.message
                    )
                    .map_err(|e| FerroError::Io { msg: e.to_string() })?;
                }
                writeln!(out, "{} -> {}", v, parsed)
                    .map_err(|e| FerroError::Io { msg: e.to_string() })?;
            }
        }
        Ok(())
    };

    if let Some(v) = variant {
        // Single-variant path: unchanged (no line context, errors via
        // `output_error`). Warnings go straight to the live stderr.
        total_count += 1;
        let mut stderr = io::stderr();
        if let Err(e) = process(v, &mut writer, &mut stderr) {
            output_error(v, &e, format)?;
            error_count += 1;
        } else {
            success_count += 1;
        }
    } else {
        // Batch path (file or stdin): same order-preserving, optionally parallel
        // driver as `run_normalize`, producing byte-identical output to serial.
        let format_owned: OutputFormat = format.parse().unwrap_or_default();
        let item = |line_num: usize, line: &str| -> LineResult {
            let is_first = line_num == 0;
            let Some(variant_str) = process_input_line(line, is_first) else {
                return LineResult::skipped();
            };
            let mut out = Vec::new();
            let mut err = Vec::new();
            let status = match process(variant_str, &mut out, &mut err) {
                Ok(()) => LineStatus::Ok,
                Err(e) => {
                    let _ = cli_output_error_with_context(
                        &mut err,
                        variant_str,
                        &e,
                        format_owned,
                        Some(line_num + 1),
                    );
                    LineStatus::Err
                }
            };
            LineResult {
                stdout: out,
                stderr: err,
                status,
            }
        };

        let (t, s, er) = if let Some(input_path) = input {
            let file = std::fs::File::open(input_path)?;
            run_batch(
                io::BufReader::new(file).lines(),
                &mut writer,
                workers,
                &item,
            )?
        } else {
            let stdin = io::stdin();
            let reader = stdin.lock();
            run_batch(reader.lines(), &mut writer, workers, &item)?
        };
        total_count += t;
        success_count += s;
        error_count += er;
    }

    // Flush the BufWriter explicitly so a write error surfaces here rather than
    // being swallowed by the drop-time flush.
    writer.flush()?;

    let elapsed = start.elapsed();

    // Write timing info if requested
    if let Some(timing_path) = timing {
        let timing_info =
            ferro_hgvs::commands::TimingInfo::new(total_count, success_count, elapsed);
        ferro_hgvs::commands::write_timing(&timing_info, timing_path)?;
    }

    if error_count > 0 {
        Err(format!("{} variant(s) failed to parse", error_count).into())
    } else {
        Ok(())
    }
}

/// Byte threshold above which embedding genomic sequence into a `transcripts.json`
/// is flagged as heavy — the file becomes large to store and parse, and a
/// genome-scale reference is better served by `ferro prepare` + `from_manifest`.
/// Warn on stderr when `--emit-genomic-sequences` embeds a large amount of
/// genomic sequence, so a user does not silently produce a multi-hundred-MB
/// `transcripts.json` from whole-chromosome (or whole-genome) coordinates.
fn warn_if_genomic_sequences_large(total_bytes: u64) {
    use ferro_hgvs::reference::annotation::convert::LARGE_GENOMIC_SEQUENCES_WARN_BYTES;
    if total_bytes > LARGE_GENOMIC_SEQUENCES_WARN_BYTES {
        eprintln!(
            "warning: --emit-genomic-sequences embedded {:.1} MB of genomic sequence; the \
             transcripts.json will be large to store and slow to parse. For a genome-scale \
             reference prefer `ferro prepare` + `Normalizer.from_manifest(...)`.",
            total_bytes as f64 / 1_000_000.0
        );
    }
}

/// Split a comma-separated CLI filter value (`--transcripts`, `--genes`) into
/// trimmed items. Empty items are preserved so the behavior matches the
/// previous inline split; [`convert_gff`](ferro_hgvs::reference::annotation::convert_gff)
/// trims again defensively.
fn split_comma_list(s: &str) -> Vec<String> {
    s.split(',').map(|t| t.trim().to_string()).collect()
}

#[allow(clippy::too_many_arguments)]
fn run_convert_gff(
    gff: &Path,
    fasta: Option<&PathBuf>,
    output: Option<&PathBuf>,
    build: GenomeBuild,
    mane_only: bool,
    transcripts: Option<&str>,
    genes: Option<&str>,
    strict: bool,
    silent: bool,
    no_validate_fasta: bool,
    emit_genomic_sequences: bool,
    diagnostics_json: Option<&PathBuf>,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::reference::annotation::{convert_gff, ConvertGffConfig};

    // Build the conversion config, mirroring the CLI flags one-to-one. The
    // serialization itself lives in `ferro_hgvs::reference::annotation::convert_gff`
    // so this command and the Python binding produce byte-identical output.
    let config = ConvertGffConfig {
        genome_build: build,
        mane_only,
        transcripts: transcripts.map(split_comma_list),
        genes: genes.map(split_comma_list),
        strict,
        silent,
        no_validate_fasta,
        emit_genomic_sequences,
    };

    let outcome = convert_gff(gff, fasta.map(PathBuf::as_path), &config)?;

    // Surface the loader summary line, as before.
    eprintln!("{}", outcome.report.summary_line());

    // Write diagnostics JSON if requested.
    if let Some(path) = diagnostics_json {
        let json = serde_json::to_string_pretty(&outcome.report.sample_diagnostics)
            .map_err(|e| format!("serialize diagnostics: {}", e))?;
        std::fs::write(path, json).map_err(|e| format!("write {}: {}", path.display(), e))?;
    }

    // Reproduce the --emit-genomic-sequences stderr warnings from the outcome.
    if outcome.emit_requested_no_placement {
        eprintln!(
            "warning: --emit-genomic-sequences was set but no emitted transcript has a \
             genomic placement; genomic_sequences not written (reference stays \
             transcript-only)"
        );
    }
    warn_if_genomic_sequences_large(outcome.emitted_genomic_bytes);

    // Write output.
    let mut writer: Box<dyn Write> = if let Some(out_path) = output {
        Box::new(std::fs::File::create(out_path)?)
    } else {
        Box::new(io::stdout())
    };

    writeln!(writer, "{}", serde_json::to_string_pretty(&outcome.json)?)?;

    Ok(())
}

fn run_liftover(
    position: Option<&str>,
    input: Option<&PathBuf>,
    chain: &PathBuf,
    reverse_chain: Option<&PathBuf>,
    source_build: GenomeBuild,
    target_build: GenomeBuild,
    format: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::liftover::{ChainFile, Liftover};

    // Load chain files
    let forward_chain = ChainFile::from_file(chain)?;
    let reverse_chain_file = if let Some(rev_path) = reverse_chain {
        ChainFile::from_file(rev_path)?
    } else {
        // Create empty chain for one-way liftover
        ChainFile::new()
    };

    let liftover = Liftover::new(forward_chain, reverse_chain_file);

    let stdout = io::stdout();
    let mut handle = stdout.lock();

    let process_position =
        |pos_str: &str, handle: &mut io::StdoutLock| -> Result<(), Box<dyn std::error::Error>> {
            // Parse position: chr1:12345 or just chr1 12345 in file
            let (contig, pos) = if pos_str.contains(':') {
                // Try HGVS format first: NC_000001.10:g.12345A>G
                if pos_str.contains(":g.") || pos_str.contains(":m.") {
                    // Parse as HGVS
                    let parts: Vec<&str> = pos_str.split(':').collect();
                    if parts.len() >= 2 {
                        let accession = parts[0];
                        let coord_part = parts[1];
                        // Extract position from g.12345...
                        if let Some(pos_start) = coord_part.find(|c: char| c.is_ascii_digit()) {
                            let pos_end = coord_part[pos_start..]
                                .find(|c: char| !c.is_ascii_digit())
                                .map(|i| pos_start + i)
                                .unwrap_or(coord_part.len());
                            let pos: u64 = coord_part[pos_start..pos_end].parse()?;
                            (accession.to_string(), pos)
                        } else {
                            return Err(format!("Invalid HGVS position: {}", pos_str).into());
                        }
                    } else {
                        return Err(format!("Invalid position format: {}", pos_str).into());
                    }
                } else {
                    // Simple chr:pos format
                    let parts: Vec<&str> = pos_str.split(':').collect();
                    if parts.len() == 2 {
                        (parts[0].to_string(), parts[1].parse()?)
                    } else {
                        return Err(format!("Invalid position format: {}", pos_str).into());
                    }
                }
            } else {
                return Err(format!("Invalid position format: {}", pos_str).into());
            };

            // Perform liftover
            match liftover.lift(source_build, target_build, &contig, pos) {
                Ok(result) => match format {
                    "json" => {
                        writeln!(
                            handle,
                            r#"{{"source": "{}:{}", "target": "{}:{}", "chain_id": {}}}"#,
                            contig, pos, result.target_contig, result.target_pos, result.chain_id
                        )?;
                    }
                    _ => {
                        writeln!(
                            handle,
                            "{}:{} -> {}:{}",
                            contig, pos, result.target_contig, result.target_pos
                        )?;
                    }
                },
                Err(e) => match format {
                    "json" => {
                        writeln!(
                            handle,
                            r#"{{"source": "{}:{}", "error": "{}"}}"#,
                            contig, pos, e
                        )?;
                    }
                    _ => {
                        writeln!(handle, "{}:{} -> ERROR: {}", contig, pos, e)?;
                    }
                },
            }
            Ok(())
        };

    if let Some(pos) = position {
        process_position(pos, &mut handle)?;
    } else if let Some(input_path) = input {
        let file = std::fs::File::open(input_path)?;
        let reader = io::BufReader::new(file);
        for line in reader.lines() {
            let line = line?;
            let trimmed = line.trim();
            if !trimmed.is_empty() && !trimmed.starts_with('#') {
                process_position(trimmed, &mut handle)?;
            }
        }
    } else {
        let stdin = io::stdin();
        for line in stdin.lock().lines() {
            let line = line?;
            let trimmed = line.trim();
            if !trimmed.is_empty() && !trimmed.starts_with('#') {
                process_position(trimmed, &mut handle)?;
            }
        }
    }

    Ok(())
}

fn run_describe(
    reference: Option<&str>,
    observed: Option<&str>,
    accession: Option<&str>,
    input: Option<&PathBuf>,
    format: &str,
    detect_duplications: bool,
    detect_inversions: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::extractor::{DescriptionExtractor, ExtractorConfig};

    let config = ExtractorConfig {
        detect_duplications,
        detect_inversions,
        ..Default::default()
    };
    let extractor = DescriptionExtractor::new(config);

    let stdout = io::stdout();
    let mut handle = stdout.lock();

    let process_seqs = |ref_seq: &str,
                        obs_seq: &str,
                        accession: Option<&str>,
                        handle: &mut io::StdoutLock|
     -> Result<(), Box<dyn std::error::Error>> {
        let result = if let Some(acc) = accession {
            extractor.extract_with_accession(acc, ref_seq, obs_seq)?
        } else {
            extractor.extract(ref_seq, obs_seq)?
        };

        if result.variants.is_empty() {
            match format {
                "json" => {
                    writeln!(
                        handle,
                        r#"{{"reference": "{}", "observed": "{}", "hgvs": [], "message": "No variants detected"}}"#,
                        ref_seq, obs_seq
                    )?;
                }
                _ => {
                    writeln!(handle, "No variants detected (sequences are identical)")?;
                }
            }
        } else {
            match format {
                "json" => {
                    let hgvs_array: Vec<String> = result
                        .hgvs_strings
                        .iter()
                        .map(|s| format!("\"{}\"", s))
                        .collect();
                    writeln!(
                        handle,
                        r#"{{"reference_length": {}, "observed_length": {}, "variants": {}, "hgvs": [{}]}}"#,
                        result.reference_length,
                        result.observed_length,
                        result.variants.len(),
                        hgvs_array.join(", ")
                    )?;
                }
                _ => {
                    for hgvs in &result.hgvs_strings {
                        writeln!(handle, "{}", hgvs)?;
                    }
                }
            }
        }
        Ok(())
    };

    if let (Some(ref_seq), Some(obs_seq)) = (reference, observed) {
        process_seqs(ref_seq, obs_seq, accession, &mut handle)?;
    } else if let Some(input_path) = input {
        let file = std::fs::File::open(input_path)?;
        let reader = io::BufReader::new(file);
        for line in reader.lines() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            // Tab-separated: accession\treference\tobserved or just reference\tobserved
            let parts: Vec<&str> = trimmed.split('\t').collect();
            match parts.len() {
                2 => process_seqs(parts[0], parts[1], None, &mut handle)?,
                3 => process_seqs(parts[1], parts[2], Some(parts[0]), &mut handle)?,
                _ => {
                    writeln!(
                        handle,
                        "ERROR: Invalid line format (expected 2 or 3 tab-separated fields): {}",
                        trimmed
                    )?;
                }
            }
        }
    } else {
        return Err("Either --reference and --observed or --input must be provided".into());
    }

    Ok(())
}

fn run_effect(
    variant: Option<&str>,
    input: Option<&PathBuf>,
    format: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::effect::{Consequence, EffectPredictor, Impact, ProteinEffect};

    let predictor = EffectPredictor::new();
    let stdout = io::stdout();
    let mut handle = stdout.lock();

    let process_variant = |v: &str,
                           handle: &mut io::StdoutLock|
     -> Result<(), Box<dyn std::error::Error>> {
        // Try parsing as simple protein shorthand first: V600E or Val600Glu
        let effect = if let Some((ref_aa, pos, alt_aa)) = parse_simple_protein_variant(v) {
            predictor.classify_amino_acid_change(&ref_aa, &alt_aa, pos)
        } else if let Ok((ref_aa, pos, alt_aa)) = parse_protein_change(v) {
            predictor.classify_amino_acid_change(&ref_aa, &alt_aa, pos)
        } else if let Ok(parsed) = parse_hgvs(v) {
            // Try HGVS parsing
            match &parsed {
                ferro_hgvs::HgvsVariant::Protein(pv) => {
                    if let Some(edit) = pv.loc_edit.edit.inner() {
                        match edit {
                            ferro_hgvs::hgvs::edit::ProteinEdit::Substitution {
                                reference,
                                alternative,
                            } => {
                                let pos = pv
                                    .loc_edit
                                    .location
                                    .start
                                    .inner()
                                    .map(|s| s.number)
                                    .unwrap_or(1);
                                predictor.classify_amino_acid_change(reference, alternative, pos)
                            }
                            ferro_hgvs::hgvs::edit::ProteinEdit::Frameshift { .. } => {
                                predictor.classify_indel(1, 0)
                            }
                            ferro_hgvs::hgvs::edit::ProteinEdit::Deletion { .. } => {
                                predictor.classify_indel(3, 0)
                            }
                            ferro_hgvs::hgvs::edit::ProteinEdit::Insertion { sequence }
                                if sequence.introduces_stop() =>
                            {
                                // `insTer<n>` / `ins*<n>` (or a literal ending in
                                // `Ter`) introduces a premature stop.
                                ProteinEffect {
                                    consequences: vec![Consequence::StopGained],
                                    impact: Consequence::StopGained.impact(),
                                    amino_acid_change: None,
                                    intronic_offset: None,
                                }
                            }
                            ferro_hgvs::hgvs::edit::ProteinEdit::Insertion { .. } => {
                                predictor.classify_indel(0, 3)
                            }
                            ferro_hgvs::hgvs::edit::ProteinEdit::Delins { sequence }
                                if sequence.ends_with_stop() =>
                            {
                                // A delins whose inserted sequence ends in `Ter`
                                // (`delinsLeuTer`) truncates the protein — a
                                // premature stop, mirroring the insertion arm.
                                ProteinEffect {
                                    consequences: vec![Consequence::StopGained],
                                    impact: Consequence::StopGained.impact(),
                                    amino_acid_change: None,
                                    intronic_offset: None,
                                }
                            }
                            _ => ProteinEffect {
                                consequences: vec![Consequence::ProteinAlteringVariant],
                                impact: Impact::Moderate,
                                amino_acid_change: None,
                                intronic_offset: None,
                            },
                        }
                    } else {
                        ProteinEffect {
                            consequences: vec![Consequence::ProteinAlteringVariant],
                            impact: Impact::Moderate,
                            amino_acid_change: None,
                            intronic_offset: None,
                        }
                    }
                }
                ferro_hgvs::HgvsVariant::Cds(cv) => {
                    // Check for intronic offsets
                    if let Some(start_pos) = cv.loc_edit.location.start.inner() {
                        if let Some(offset) = start_pos.offset {
                            // `classify_splice_variant` declines an unknown
                            // offset (`c.100-?`), whose whole content is that
                            // the distance is not stated (#1841). Refuse the
                            // description rather than print a consequence, in
                            // the same register as the unsupported-type arm
                            // below — printing `intron_variant`/MODIFIER, which
                            // is what this arm did before, reads as a
                            // prediction to anything parsing the output.
                            //
                            // This is a CLI output change, so state what it
                            // does to each consumer. Single-variant mode:
                            // stdout gains no line (for `-f json`, no JSON
                            // object at all) and the process exits non-zero,
                            // where it previously printed
                            // `intron_variant (MODIFIER)` and exited 0. Batch
                            // mode (`--input` / stdin): the two loops below
                            // already catch a per-line `Err`, report it to
                            // **stderr** as `ERROR: <line> - <e>` and continue,
                            // so one such line does not truncate the stream —
                            // the #1764 failure mode is not reintroduced here.
                            match predictor.classify_splice_variant(offset) {
                                Some(effect) => effect,
                                None => {
                                    return Err(format!(
                                        "Cannot predict an effect for an unknown intronic \
                                         offset (`+?`/`-?`), which states no distance from \
                                         the splice site: {}",
                                        v
                                    )
                                    .into());
                                }
                            }
                        } else {
                            ProteinEffect {
                                consequences: vec![Consequence::CodingSequenceVariant],
                                impact: Impact::Modifier,
                                amino_acid_change: None,
                                intronic_offset: None,
                            }
                        }
                    } else {
                        ProteinEffect {
                            consequences: vec![Consequence::CodingSequenceVariant],
                            impact: Impact::Modifier,
                            amino_acid_change: None,
                            intronic_offset: None,
                        }
                    }
                }
                _ => {
                    return Err(
                        format!("Variant type not supported for effect prediction: {}", v).into(),
                    );
                }
            }
        } else {
            return Err(format!("Could not parse variant: {}", v).into());
        };

        match format {
            "json" => {
                let consequences: Vec<String> = effect
                    .consequences
                    .iter()
                    .map(|c| format!("\"{}\"", c.so_term()))
                    .collect();
                writeln!(
                    handle,
                    r#"{{"variant": "{}", "consequences": [{}], "impact": "{}", "is_high_impact": {}}}"#,
                    v,
                    consequences.join(", "),
                    effect.impact,
                    effect.is_high_impact()
                )?;
            }
            _ => {
                let consequences: Vec<String> = effect
                    .consequences
                    .iter()
                    .map(|c| c.so_term().to_string())
                    .collect();
                writeln!(
                    handle,
                    "{}: {} ({})",
                    v,
                    consequences.join(", "),
                    effect.impact
                )?;
            }
        }
        Ok(())
    };

    if let Some(v) = variant {
        process_variant(v, &mut handle)?;
    } else if let Some(input_path) = input {
        let file = std::fs::File::open(input_path)?;
        let reader = io::BufReader::new(file);
        for line in reader.lines() {
            let line = line?;
            let trimmed = line.trim();
            if !trimmed.is_empty() && !trimmed.starts_with('#') {
                if let Err(e) = process_variant(trimmed, &mut handle) {
                    eprintln!("ERROR: {} - {}", trimmed, e);
                }
            }
        }
    } else {
        let stdin = io::stdin();
        for line in stdin.lock().lines() {
            let line = line?;
            let trimmed = line.trim();
            if !trimmed.is_empty() && !trimmed.starts_with('#') {
                if let Err(e) = process_variant(trimmed, &mut handle) {
                    eprintln!("ERROR: {} - {}", trimmed, e);
                }
            }
        }
    }

    Ok(())
}

/// Parse simple protein variant like V600E or Val600Glu
fn parse_simple_protein_variant(
    v: &str,
) -> Option<(
    ferro_hgvs::hgvs::location::AminoAcid,
    u64,
    ferro_hgvs::hgvs::location::AminoAcid,
)> {
    use ferro_hgvs::hgvs::location::AminoAcid;

    // Try single-letter: V600E
    if v.len() >= 3 {
        let first_char = v.chars().next()?;
        if let Some(ref_aa) = AminoAcid::from_one_letter(first_char) {
            // Find number
            let num_start = 1;
            let num_end = v[1..].find(|c: char| !c.is_ascii_digit())? + 1;
            let pos: u64 = v[num_start..num_end].parse().ok()?;

            let last_char = v.chars().last()?;
            if let Some(alt_aa) = AminoAcid::from_one_letter(last_char) {
                return Some((ref_aa, pos, alt_aa));
            }
        }
    }

    None
}

fn run_backtranslate(
    variant: Option<&str>,
    ref_aa: Option<&str>,
    alt_aa: Option<&str>,
    input: Option<&PathBuf>,
    format: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::backtranslate::Backtranslator;
    use ferro_hgvs::hgvs::location::AminoAcid;

    let bt = Backtranslator::standard();
    let stdout = io::stdout();
    let mut handle = stdout.lock();

    let process_change = |ref_aa: &AminoAcid,
                          alt_aa: &AminoAcid,
                          label: &str,
                          handle: &mut io::StdoutLock|
     -> Result<(), Box<dyn std::error::Error>> {
        let changes = if *alt_aa == AminoAcid::Ter {
            bt.backtranslate_to_stop(ref_aa)
        } else if *ref_aa == AminoAcid::Ter {
            bt.backtranslate_stop_loss(alt_aa)
        } else {
            bt.backtranslate_substitution(ref_aa, alt_aa)
        };

        match format {
            "json" => {
                let codon_changes: Vec<String> = changes
                    .iter()
                    .map(|c| {
                        format!(
                            r#"{{"ref_codon": "{}", "alt_codon": "{}", "position": {}}}"#,
                            c.ref_codon,
                            c.alt_codon,
                            c.changed_positions.first().unwrap_or(&0)
                        )
                    })
                    .collect();
                writeln!(
                    handle,
                    r#"{{"variant": "{}", "ref_aa": "{}", "alt_aa": "{}", "codon_changes": [{}]}}"#,
                    label,
                    ref_aa,
                    alt_aa,
                    codon_changes.join(", ")
                )?;
            }
            _ => {
                writeln!(handle, "{} ({} -> {}):", label, ref_aa, alt_aa)?;
                for change in &changes {
                    writeln!(
                        handle,
                        "  {} -> {} (position {})",
                        change.ref_codon,
                        change.alt_codon,
                        change
                            .changed_positions
                            .iter()
                            .map(|p| p.to_string())
                            .collect::<Vec<_>>()
                            .join(",")
                    )?;
                }
                if changes.is_empty() {
                    writeln!(handle, "  (no single-nucleotide changes possible)")?;
                }
            }
        }
        Ok(())
    };

    // If explicit amino acids provided
    if let (Some(ref_str), Some(alt_str)) = (ref_aa, alt_aa) {
        let ref_aa = AminoAcid::from_one_letter(ref_str.chars().next().ok_or("Empty ref_aa")?)
            .or_else(|| parse_three_letter_aa(ref_str))
            .ok_or_else(|| format!("Invalid amino acid: {}", ref_str))?;
        let alt_aa = AminoAcid::from_one_letter(alt_str.chars().next().ok_or("Empty alt_aa")?)
            .or_else(|| parse_three_letter_aa(alt_str))
            .ok_or_else(|| format!("Invalid amino acid: {}", alt_str))?;
        process_change(
            &ref_aa,
            &alt_aa,
            &format!("{}->{}", ref_str, alt_str),
            &mut handle,
        )?;
    } else if let Some(v) = variant {
        // Parse variant like p.Val600Glu or V600E
        let (ref_aa, _pos, alt_aa) = parse_protein_change(v)?;
        process_change(&ref_aa, &alt_aa, v, &mut handle)?;
    } else if let Some(input_path) = input {
        let file = std::fs::File::open(input_path)?;
        let reader = io::BufReader::new(file);
        for line in reader.lines() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            match parse_protein_change(trimmed) {
                Ok((ref_aa, _pos, alt_aa)) => {
                    process_change(&ref_aa, &alt_aa, trimmed, &mut handle)?;
                }
                Err(e) => {
                    eprintln!("ERROR: {} - {}", trimmed, e);
                }
            }
        }
    } else {
        return Err(
            "Either --variant, (--ref-aa and --alt-aa), or --input must be provided".into(),
        );
    }

    Ok(())
}

/// Parse 3-letter amino acid code
fn parse_three_letter_aa(s: &str) -> Option<ferro_hgvs::hgvs::location::AminoAcid> {
    use ferro_hgvs::hgvs::location::AminoAcid;

    let normalized: String = s
        .chars()
        .enumerate()
        .map(|(i, c)| {
            if i == 0 {
                c.to_ascii_uppercase()
            } else {
                c.to_ascii_lowercase()
            }
        })
        .collect();

    match normalized.as_str() {
        "Ala" => Some(AminoAcid::Ala),
        "Arg" => Some(AminoAcid::Arg),
        "Asn" => Some(AminoAcid::Asn),
        "Asp" => Some(AminoAcid::Asp),
        "Cys" => Some(AminoAcid::Cys),
        "Gln" => Some(AminoAcid::Gln),
        "Glu" => Some(AminoAcid::Glu),
        "Gly" => Some(AminoAcid::Gly),
        "His" => Some(AminoAcid::His),
        "Ile" => Some(AminoAcid::Ile),
        "Leu" => Some(AminoAcid::Leu),
        "Lys" => Some(AminoAcid::Lys),
        "Met" => Some(AminoAcid::Met),
        "Phe" => Some(AminoAcid::Phe),
        "Pro" => Some(AminoAcid::Pro),
        "Ser" => Some(AminoAcid::Ser),
        "Thr" => Some(AminoAcid::Thr),
        "Trp" => Some(AminoAcid::Trp),
        "Tyr" => Some(AminoAcid::Tyr),
        "Val" => Some(AminoAcid::Val),
        "Ter" | "*" => Some(AminoAcid::Ter),
        "Sec" => Some(AminoAcid::Sec),
        "Xaa" | "X" => Some(AminoAcid::Xaa),
        _ => None,
    }
}

/// Parse protein change like p.Val600Glu or V600E
fn parse_protein_change(
    v: &str,
) -> Result<
    (
        ferro_hgvs::hgvs::location::AminoAcid,
        u64,
        ferro_hgvs::hgvs::location::AminoAcid,
    ),
    Box<dyn std::error::Error>,
> {
    use ferro_hgvs::hgvs::location::AminoAcid;

    // Remove p. prefix if present
    let v = v.strip_prefix("p.").unwrap_or(v);

    // Try 3-letter code first: Val600Glu
    if v.len() >= 7 {
        if let Some(ref_aa) = parse_three_letter_aa(&v[..3]) {
            let rest = &v[3..];
            let num_end = rest
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(rest.len());
            if num_end > 0 {
                let pos: u64 = rest[..num_end].parse()?;
                let alt_part = &rest[num_end..];
                if alt_part.len() >= 3 {
                    if let Some(alt_aa) = parse_three_letter_aa(&alt_part[..3]) {
                        return Ok((ref_aa, pos, alt_aa));
                    }
                } else if alt_part == "*" {
                    return Ok((ref_aa, pos, AminoAcid::Ter));
                }
            }
        }
    }

    // Try single-letter: V600E
    if v.len() >= 3 {
        let first = v.chars().next().ok_or("Empty variant")?;
        if let Some(ref_aa) = AminoAcid::from_one_letter(first) {
            let rest = &v[1..];
            let num_end = rest
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(rest.len());
            if num_end > 0 {
                let pos: u64 = rest[..num_end].parse()?;
                let alt_char = rest[num_end..].chars().next().ok_or("No alt amino acid")?;
                if let Some(alt_aa) = AminoAcid::from_one_letter(alt_char) {
                    return Ok((ref_aa, pos, alt_aa));
                }
            }
        }
    }

    Err(format!("Could not parse protein change: {}", v).into())
}

#[allow(clippy::too_many_arguments)]
fn run_generate(
    accession: &str,
    coord: &str,
    variant_type: &str,
    pos: i64,
    end: Option<i64>,
    ref_base: Option<&str>,
    alt_base: Option<&str>,
    offset: Option<i64>,
    repeat_count: Option<u32>,
    ref_aa: Option<&str>,
    alt_aa: Option<&str>,
    format: &str,
    validate: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let stdout = io::stdout();
    let mut handle = stdout.lock();

    // Build position string
    let position_str = if let Some(off) = offset {
        if off >= 0 {
            format!("{}+{}", pos, off)
        } else {
            format!("{}{}", pos, off)
        }
    } else {
        pos.to_string()
    };

    // Build interval if end position provided
    let interval_str = if let Some(e) = end {
        let end_str = if let Some(off) = offset {
            if off >= 0 {
                format!("{}+{}", e, off)
            } else {
                format!("{}{}", e, off)
            }
        } else {
            e.to_string()
        };
        format!("{}_{}", position_str, end_str)
    } else {
        position_str
    };

    // Build the HGVS description based on variant type and coordinate system
    let hgvs = if coord == "p" {
        // Protein variant
        let ref_aa_str = ref_aa.unwrap_or("?");
        let alt_aa_str = alt_aa.unwrap_or("?");

        match variant_type {
            "sub" => format!("{}:p.{}{}{}", accession, ref_aa_str, pos, alt_aa_str),
            "del" => {
                if let Some(e) = end {
                    format!(
                        "{}:p.{}{}_{}{}del",
                        accession, ref_aa_str, pos, alt_aa_str, e
                    )
                } else {
                    format!("{}:p.{}{}del", accession, ref_aa_str, pos)
                }
            }
            "ins" => {
                let end_pos = end.unwrap_or(pos + 1);
                format!(
                    "{}:p.{}{}_{}{}ins{}",
                    accession, ref_aa_str, pos, ref_aa_str, end_pos, alt_aa_str
                )
            }
            "dup" => {
                if let Some(e) = end {
                    format!(
                        "{}:p.{}{}_{}{}dup",
                        accession, ref_aa_str, pos, alt_aa_str, e
                    )
                } else {
                    format!("{}:p.{}{}dup", accession, ref_aa_str, pos)
                }
            }
            "delins" => {
                if let Some(e) = end {
                    format!(
                        "{}:p.{}{}_{}{}delins{}",
                        accession, ref_aa_str, pos, ref_aa_str, e, alt_aa_str
                    )
                } else {
                    format!("{}:p.{}{}delins{}", accession, ref_aa_str, pos, alt_aa_str)
                }
            }
            _ => return Err(format!("Unsupported protein variant type: {}", variant_type).into()),
        }
    } else {
        // Nucleotide variant (g, c, n, r, m)
        let ref_str = ref_base.unwrap_or("");
        let alt_str = alt_base.unwrap_or("");

        match variant_type {
            "sub" => {
                if ref_str.is_empty() || alt_str.is_empty() {
                    return Err("Substitution requires --ref-base and --alt-base".into());
                }
                format!(
                    "{}:{}.{}{}>{}",
                    accession, coord, interval_str, ref_str, alt_str
                )
            }
            "del" => {
                if ref_str.is_empty() {
                    format!("{}:{}.{}del", accession, coord, interval_str)
                } else {
                    format!("{}:{}.{}del{}", accession, coord, interval_str, ref_str)
                }
            }
            "ins" => {
                if alt_str.is_empty() {
                    return Err("Insertion requires --alt-base".into());
                }
                // Insertion needs two flanking positions
                let end_pos = end.unwrap_or(pos + 1);
                format!("{}:{}.{}_{}ins{}", accession, coord, pos, end_pos, alt_str)
            }
            "dup" => {
                if ref_str.is_empty() {
                    format!("{}:{}.{}dup", accession, coord, interval_str)
                } else {
                    format!("{}:{}.{}dup{}", accession, coord, interval_str, ref_str)
                }
            }
            "delins" => {
                if alt_str.is_empty() {
                    return Err("Delins requires --alt-base".into());
                }
                format!("{}:{}.{}delins{}", accession, coord, interval_str, alt_str)
            }
            "inv" => {
                format!("{}:{}.{}inv", accession, coord, interval_str)
            }
            "repeat" => {
                let count = repeat_count.unwrap_or(2);
                if ref_str.is_empty() {
                    format!("{}:{}.{}[{}]", accession, coord, interval_str, count)
                } else {
                    format!(
                        "{}:{}.{}{}[{}]",
                        accession, coord, interval_str, ref_str, count
                    )
                }
            }
            _ => return Err(format!("Unsupported variant type: {}", variant_type).into()),
        }
    };

    // Optionally validate by parsing
    let is_valid = if validate {
        match parse_hgvs(&hgvs) {
            Ok(_) => true,
            Err(e) => {
                eprintln!("Warning: Generated HGVS failed validation: {}", e);
                false
            }
        }
    } else {
        true
    };

    // Output the result
    match format {
        "json" => {
            writeln!(
                handle,
                r#"{{"hgvs": "{}", "accession": "{}", "coord": "{}", "type": "{}", "position": {}, "valid": {}}}"#,
                hgvs, accession, coord, variant_type, pos, is_valid
            )?;
        }
        _ => {
            if is_valid {
                writeln!(handle, "{}", hgvs)?;
            } else {
                writeln!(handle, "{} (validation failed)", hgvs)?;
            }
        }
    }

    Ok(())
}

fn run_extract_hgvs(
    input_path: &PathBuf,
    output_path: &PathBuf,
    field_name: &str,
    hgvsc_idx: usize,
    hgvsp_idx: usize,
    search_prefix: Option<&str>,
) -> Result<(), Box<dyn std::error::Error>> {
    eprintln!("Reading {}...", input_path.display());
    eprintln!(
        "Looking for {} field, HGVSc at index {}, HGVSp at index {}",
        field_name, hgvsc_idx, hgvsp_idx
    );
    if let Some(prefix) = search_prefix {
        eprintln!("Filtering to patterns starting with: {}", prefix);
    }

    let mut seen: HashSet<String> = HashSet::with_capacity(50_000_000);
    let field_prefix = format!("{}=", field_name);

    // Open input
    let file = File::open(input_path)?;
    let input_str = input_path.to_string_lossy();
    let reader: Box<dyn BufRead> = if input_str.ends_with(".gz") || input_str.ends_with(".bgz") {
        Box::new(BufReader::with_capacity(
            1024 * 1024,
            MultiGzDecoder::new(file),
        ))
    } else {
        Box::new(BufReader::with_capacity(1024 * 1024, file))
    };

    // Open output
    let out_file = File::create(output_path)?;
    let mut writer = BufWriter::with_capacity(1024 * 1024, out_file);

    let mut lines_processed: u64 = 0;
    let mut patterns_written: usize = 0;

    for line in reader.lines() {
        let line = match line {
            Ok(l) => l,
            Err(_) => continue,
        };

        // Skip headers
        if line.starts_with('#') {
            if line.contains(&format!("ID={}", field_name)) {
                eprintln!(
                    "Found {} header: {}...",
                    field_name,
                    &line[..line.len().min(150)]
                );
            }
            continue;
        }

        lines_processed += 1;
        #[allow(clippy::manual_is_multiple_of)]
        if lines_processed % 500_000 == 0 {
            eprintln!(
                "  Processed {} lines, written {} unique patterns...",
                lines_processed, patterns_written
            );
        }

        // Parse variant line - find INFO field (column 8, 0-indexed 7)
        let mut field_count = 0;
        let mut info_start = 0;
        let mut info_end = line.len();

        for (i, c) in line.char_indices() {
            if c == '\t' {
                field_count += 1;
                if field_count == 7 {
                    info_start = i + 1;
                } else if field_count == 8 {
                    info_end = i;
                    break;
                }
            }
        }

        if field_count < 7 {
            continue;
        }

        let info = &line[info_start..info_end];

        // Find the VEP/CSQ field
        for item in info.split(';') {
            if item.starts_with(&field_prefix) {
                let data = &item[field_prefix.len()..];

                // Process each transcript annotation
                for transcript in data.split(',') {
                    let values: Vec<&str> = transcript.split('|').collect();

                    // Extract HGVSc
                    if values.len() > hgvsc_idx {
                        // Decode before the `:` check: a VCF 4.3 writer may encode
                        // it as `%3A` (ferro leaves it literal).
                        let hgvsc_decoded = percent_decode_info_value(values[hgvsc_idx]);
                        let hgvsc = hgvsc_decoded.as_str();
                        if !hgvsc.is_empty() && hgvsc.contains(':') {
                            // Strip VEP's appended protein consequence (p.=), (p.?)
                            let clean = if let Some(pos) = hgvsc.find("(p.") {
                                &hgvsc[..pos]
                            } else {
                                hgvsc
                            };

                            // Check search prefix
                            let matches = search_prefix
                                .map(|p| matches_search_prefix(clean, p))
                                .unwrap_or(true);

                            if matches && !seen.contains(clean) {
                                seen.insert(clean.to_string());
                                writeln!(writer, "{}", clean)?;
                                patterns_written += 1;
                            }
                        }
                    }

                    // Extract HGVSp
                    if values.len() > hgvsp_idx {
                        // Decode every `%XX` escape (VEP's `%3D` and `%3E`, and
                        // the VCF 4.3 reserved set), before the `:` check.
                        let hgvsp_decoded = percent_decode_info_value(values[hgvsp_idx]);
                        if !hgvsp_decoded.is_empty() && hgvsp_decoded.contains(':') {
                            // Strip VEP's appended protein consequence (p.=), (p.?)
                            let hgvsp = if let Some(pos) = hgvsp_decoded.find("(p.") {
                                &hgvsp_decoded[..pos]
                            } else {
                                &hgvsp_decoded
                            };

                            // Check search prefix
                            let matches =
                                search_prefix.map(|p| hgvsp.starts_with(p)).unwrap_or(true);

                            if matches && !seen.contains(hgvsp) {
                                seen.insert(hgvsp.to_string());
                                writeln!(writer, "{}", hgvsp)?;
                                patterns_written += 1;
                            }
                        }
                    }
                }
                break;
            }
        }
    }

    writer.flush()?;
    eprintln!("Done! Extracted {} unique HGVS patterns", patterns_written);

    Ok(())
}

/// Whether an extracted HGVSc value matches `extract-hgvs --search`: the value
/// as written starts with `prefix`, or the value is on a compound reference
/// (`NC_000017.11(NM_000088.3):c.51+1A>G`, as `annotate-vcf` writes an intronic
/// position) and the value with the wrapper removed (`NM_000088.3:c.51+1A>G`)
/// starts with `prefix`. So any prefix matches a wrapped value exactly as it
/// matches the bare one, including one that runs past the accession
/// (`NM_000088.3:` or `NM_000088.3:c.`). Whether the value is compound is
/// decided by ferro's accession parser: a gene symbol in parentheses
/// (`NM_000088.3(COL1A1):c.`) is a selector, not a transcript, and does not
/// match.
fn matches_search_prefix(hgvs: &str, prefix: &str) -> bool {
    if hgvs.starts_with(prefix) {
        return true;
    }
    without_compound_wrapper(hgvs).is_some_and(|bare| bare.starts_with(prefix))
}

/// `hgvs` with its compound reference's outer accession removed
/// (`NC_…(ACC):rest` as `ACC:rest`), or `None` when its reference is not a
/// compound one. The inner accession and the rest are kept as written.
fn without_compound_wrapper(hgvs: &str) -> Option<String> {
    use ferro_hgvs::hgvs::parser::accession::parse_accession;
    let (rest, accession) = parse_accession(hgvs).ok()?;
    accession.genomic_context.as_ref()?;
    // The outer may be an assembly reference such as `GRCh38(chr1)`;
    // the transcript follows the final opening parenthesis.
    let reference = &hgvs[..hgvs.len() - rest.len()];
    let inner = reference.rsplit_once('(')?.1.strip_suffix(')')?;
    Some(format!("{inner}{rest}"))
}

/// Build an ErrorConfig from CLI flags, with optional config file loading.
///
/// Config file priority:
/// 1. CLI flags (highest priority)
/// 2. `.ferro.toml` in current directory
/// 3. `~/.config/ferro/config.toml`
/// 4. Built-in defaults (Strict mode)
fn build_error_config(mode: &str, ignore: &[String], reject: &[String]) -> ErrorConfig {
    use ferro_hgvs::error_handling::ErrorOverride;

    // Try to load config file
    if let Some(file_config) = FerroConfig::load() {
        // Merge file config with CLI args (CLI takes precedence)
        // Only use CLI mode if it's not the default "strict"
        let cli_mode = if mode != "strict" { Some(mode) } else { None };
        return file_config.merge_with_cli(cli_mode, ignore, reject);
    }

    // No config file found, use CLI flags only
    let base_mode = match mode {
        "lenient" => ErrorMode::Lenient,
        "silent" => ErrorMode::Silent,
        _ => ErrorMode::Strict,
    };

    let mut config = ErrorConfig::new(base_mode);

    // Apply ignore overrides (silent correct)
    for code in ignore {
        apply_override(
            &mut config,
            code,
            ErrorOverride::SilentCorrect,
            "ignore",
            OverrideSource::Cli,
        );
    }

    // Apply reject overrides
    for code in reject {
        apply_override(
            &mut config,
            code,
            ErrorOverride::Reject,
            "reject",
            OverrideSource::Cli,
        );
    }

    config
}

// `code_to_error_type` was replaced by `ErrorType::from_code`
// (`src/error_handling/types.rs`) so the CLI's `--ignore` / `--reject`
// parser cannot drift away from the registered W-code set the way an
// independent hard-coded table did.

/// The normalizer codes that have a `CodeInfo` of their own — i.e. those that
/// do not alias a `W`-code already present in [`list_all_codes`].
fn normalizer_only_entries() -> Vec<&'static CodeInfo> {
    ferro_hgvs::error_handling::list_normalizer_codes()
        .into_iter()
        .filter(|(code, info)| *code == info.code)
        .map(|(_, info)| info)
        .collect()
}

/// The normalizer's SCREAMING_SNAKE codes, appended to the `--list` table as
/// their own section (#2092).
///
/// A separate section rather than extra rows in the table above, because most
/// of these resolve to a `W`-code that is already listed: merging them would
/// print the same condition twice under two names with nothing saying they are
/// one. The `Documented as` column is what carries that.
fn print_normalizer_code_table() {
    let normalizer_codes = ferro_hgvs::error_handling::list_normalizer_codes();
    if normalizer_codes.is_empty() {
        return;
    }
    println!();
    println!("Normalizer codes (printed by `ferro normalize` as `warning[<CODE>]`):");
    println!("{:<38} {:<14} Summary", "Code", "Documented as");
    println!("{}", "-".repeat(78));
    for (code, info) in normalizer_codes {
        println!("{:<38} {:<14} {}", code, info.code, info.summary);
    }
}

/// The message for a code `explain` cannot resolve.
///
/// #2092: the old message was a single undifferentiated "Unknown code", so a
/// user who had just read a SCREAMING_SNAKE code out of `ferro normalize` could
/// not tell "no such code" from "explain does not cover that namespace" — which
/// was in fact the case. Naming both namespaces, with a real example of each,
/// makes the two distinguishable.
fn unknown_code_message(code_str: &str) -> String {
    let namespace_hint =
        if ferro_hgvs::error_handling::has_normalizer_code_shape(&code_str.to_uppercase()) {
            "That is shaped like a normalizer code, but it is not one ferro emits. \
         Normalizer codes are the SCREAMING_SNAKE names `ferro normalize` prints \
         (e.g. REFSEQ_MISMATCH)"
        } else {
            "ferro codes are either preprocessor codes, numbered E<n>/W<n> (e.g. W3003), \
         or the normalizer's SCREAMING_SNAKE names (e.g. REFSEQ_MISMATCH)"
        };
    format!(
        "Unknown code: {code_str}. {namespace_hint}. Use 'ferro explain --list' to see all codes."
    )
}

/// Run the explain command.
fn run_explain(
    code: Option<&str>,
    list: bool,
    errors_only: bool,
    warnings_only: bool,
    format: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    // Determine if terminal supports color
    let use_color = io::stdout().is_terminal();

    if list {
        // List codes
        let codes = if errors_only {
            list_error_codes()
        } else if warnings_only {
            list_warning_codes()
        } else {
            list_all_codes()
        };

        match format {
            "json" => {
                print!("[");
                // The normalizer-only codes are appended as ordinary entries:
                // they carry their own `CodeInfo` and appear nowhere else in
                // the array. The *aliased* normalizer codes are deliberately
                // not appended, because their entry is already in the array
                // under its `W`-code and emitting it twice would double-count
                // the condition for any consumer aggregating this output
                // (#2092). The text listing shows the full alias table.
                let extra: Vec<&'static CodeInfo> = if errors_only {
                    Vec::new()
                } else {
                    normalizer_only_entries()
                };
                for (i, code_info) in codes.iter().copied().chain(extra).enumerate() {
                    if i > 0 {
                        print!(",");
                    }
                    print!("{}", code_info.format_json());
                }
                println!("]");
            }
            "markdown" => {
                println!("# ferro-hgvs Error and Warning Codes\n");
                let extra: Vec<&'static CodeInfo> = if errors_only {
                    Vec::new()
                } else {
                    normalizer_only_entries()
                };
                for code_info in codes.into_iter().chain(extra) {
                    println!("{}", code_info.format_markdown());
                    println!("---\n");
                }
            }
            _ => {
                // Text format - table listing
                println!("{:<8} {:<30} Summary", "Code", "Name");
                println!("{}", "-".repeat(78));
                for code_info in codes {
                    println!(
                        "{:<8} {:<30} {}",
                        code_info.code, code_info.name, code_info.summary
                    );
                }
                if !errors_only {
                    print_normalizer_code_table();
                }
                println!();
                println!("Run 'ferro explain <CODE>' for detailed documentation and URLs.");
            }
        }
    } else if let Some(code_str) = code {
        // Explain a specific code
        if let Some(code_info) = get_code_info(code_str) {
            // The two namespaces name some conditions twice, so say which entry
            // answered when the user typed the other name (#2092). Without
            // this, `ferro explain REFSEQ_MISMATCH` heads its output `W5001`
            // with no stated connection to what was asked.
            if !code_str.eq_ignore_ascii_case(code_info.code) && format != "json" {
                println!(
                    "Note: {} is the normalizer's name for {}; both describe the same condition.\n",
                    code_str.to_uppercase(),
                    code_info.code,
                );
            }
            match format {
                "json" => println!("{}", code_info.format_json()),
                "markdown" => println!("{}", code_info.format_markdown()),
                _ => print!("{}", code_info.format_terminal(use_color)),
            }
        } else {
            return Err(unknown_code_message(code_str).into());
        }
    } else {
        return Err("Please provide a code to explain or use --list to see all codes.".into());
    }

    Ok(())
}

fn output_error(input: &str, error: &FerroError, format: &str) -> io::Result<()> {
    let stderr = io::stderr();
    let mut handle = stderr.lock();
    cli_output_error(
        &mut handle,
        input,
        error,
        format.parse().unwrap_or_default(),
    )
}

/// Print a simplified capability summary for directory-based reference.
fn print_normalize_capabilities_dir(reference: Option<&PathBuf>) {
    if reference.is_some() {
        return; // Assume directory has all needed reference data
    }

    eprintln!("No reference directory provided, using mock test data.");
    eprintln!("Run 'ferro prepare' to download reference data, then use '--reference <dir>'");
    eprintln!();
}

/// Prepare reference data for normalization.
#[allow(clippy::too_many_arguments)]
fn run_prepare(
    output_dir: &Path,
    genome: &str,
    no_transcripts: bool,
    proteins: bool,
    no_cdot: bool,
    no_refseqgene: bool,
    no_lrg: bool,
    force: bool,
    patterns: Option<&Path>,
    clinvar: Option<&Path>,
    validate_canonical: Option<&Path>,
    ensembl: bool,
    derive_ng_placements: Option<PathBuf>,
    backfill_transcripts: Option<PathBuf>,
    dry_run: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::prepare::{prepare_references, PrepareConfig};

    let config = PrepareConfig {
        output_dir: output_dir.to_path_buf(),
        download_transcripts: !no_transcripts,
        download_proteins: proteins,
        download_genome: genome == "grch38" || genome == "all",
        download_genome_grch37: genome == "grch37" || genome == "all",
        download_refseqgene: !no_refseqgene,
        download_lrg: !no_lrg,
        download_cdot: !no_cdot && (genome == "grch38" || genome == "all"),
        download_cdot_grch37: !no_cdot && (genome == "grch37" || genome == "all"),
        download_ensembl: ensembl,
        skip_existing: !force,
        clinvar_file: clinvar.map(|p| p.to_path_buf()),
        patterns_file: patterns.map(|p| p.to_path_buf()),
        validate_canonical_accessions: validate_canonical.map(|p| p.to_path_buf()),
        derive_ng_placements,
        backfill_transcripts,
        genome: genome.to_string(),
        dry_run,
    };

    prepare_references(&config)?;

    // Write the prepared 2-bit sequence store sidecar into the reference dir, so
    // `normalize`/`project` load it by convention and skip the per-access FASTA
    // decode (~76% of runtime). Identity-neutral (like `.fai`), best-effort: a
    // failure here does not fail `prepare`, since the text path still works.
    // Honours --force/--skip-existing (a fresh matching sidecar is kept) and is
    // announced under --dry-run like every other prepare step.
    let sidecar = output_dir.join("sequence_store.pac");
    if dry_run {
        eprintln!(
            "[dry-run] would build the 2-bit sequence store sidecar (after references): {}",
            sidecar.display()
        );
    } else {
        let manifest = output_dir.join("manifest.json");
        if manifest.exists() {
            use ferro_hgvs::reference::multi_fasta::{MultiFastaProvider, SidecarOutcome};
            eprintln!("Ensuring 2-bit sequence store sidecar...");
            match MultiFastaProvider::from_manifest(&manifest)
                .and_then(|p| p.write_sequence_store_sidecar(output_dir, force))
            {
                Ok(SidecarOutcome::Built(path)) => {
                    eprintln!("Wrote sequence store: {}", path.display())
                }
                Ok(SidecarOutcome::Kept(path)) => eprintln!(
                    "Sequence store already current: {} (use --force to rebuild)",
                    path.display()
                ),
                Err(e) => eprintln!(
                    "Warning: could not build sequence store {} ({e}); skipping",
                    sidecar.display()
                ),
            }
        }
    }
    Ok(())
}

/// Check reference data setup.
fn run_check(
    reference: &Path,
    build_cache: bool,
    validate_cds: bool,
    cds_allowlist: Option<&Path>,
    write_identity: bool,
    force: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::check::{
        check_reference, check_transcripts_json, print_check_summary,
        print_transcripts_json_failure, print_transcripts_json_summary,
    };
    use std::ffi::OsStr;

    // A path that doesn't exist is a user error (typically a typo) — say so, rather
    // than telling the user to run `ferro prepare` for a missing directory.
    if !reference.exists() {
        return Err(format!(
            "reference path does not exist: {} (pass a prepared reference directory or a \
             standalone transcripts.json file)",
            reference.display()
        )
        .into());
    }

    // A standalone `transcripts.json` file (the convert-gff/build-transcript output)
    // has no manifest; check it directly instead of reporting it as missing
    // reference data (#1012 comment 2). A `manifest.json` file is really the
    // prepared-reference directory case, so route it to its parent — users
    // naturally point at either. The manifest-only options (`--validate-cds`,
    // `--build-cache`, cdot cache source) do not apply to a standalone file.
    let is_manifest_file =
        reference.is_file() && reference.file_name() == Some(OsStr::new("manifest.json"));
    if reference.is_file() && !is_manifest_file {
        let ignored: Vec<&str> = [
            ("--validate-cds", validate_cds),
            ("--build-cache", build_cache),
            ("--cds-allowlist", cds_allowlist.is_some()),
            ("--write-identity", write_identity),
            ("--force", force),
        ]
        .iter()
        .filter(|(_, set)| *set)
        .map(|(name, _)| *name)
        .collect();
        if !ignored.is_empty() {
            eprintln!(
                "warning: {} do{} not apply to a standalone transcripts.json file and {} ignored",
                ignored.join(" / "),
                if ignored.len() == 1 { "es" } else { "" },
                if ignored.len() == 1 { "is" } else { "are" },
            );
        }
        return match check_transcripts_json(reference) {
            Ok(summary) => {
                print_transcripts_json_summary(&summary);
                Ok(())
            }
            Err(e) => {
                print_transcripts_json_failure(reference, &e);
                Err("Reference data check failed".into())
            }
        };
    }

    // Directory path (or a `manifest.json` file → its parent directory).
    let reference_dir: &Path = if is_manifest_file {
        // `Path::new("manifest.json").parent()` is `Some("")` (an empty path),
        // NOT `None` — so a bare relative `manifest.json` would otherwise resolve
        // the directory to "" and print an empty dir name. Map empty → ".".
        reference
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."))
    } else {
        reference
    };

    let result = check_reference(reference_dir);
    print_check_summary(&result, reference_dir);

    if !result.valid {
        return Err("Reference data check failed".into());
    }

    // Content-identity status (#1001): report drift/unstamped/verified, or
    // (with `--write-identity`) stamp the reference in place without a full
    // re-prepare.
    let manifest_path = reference_dir.join("manifest.json");
    if manifest_path.exists() {
        let v: serde_json::Value = serde_json::from_slice(&std::fs::read(&manifest_path)?)?;
        use ferro_hgvs::reference::multi_fasta::{verify_reference_identity, IdentityStatus};
        if write_identity {
            let computed = ferro_hgvs::prepare::identity::reference_identity(reference_dir, &v);
            if let Some(existing) = v.get("reference_identity").and_then(|x| x.as_str()) {
                if existing != computed && !force {
                    return Err(format!(
                        "reference already stamped {existing} but content computes to \
                         {computed} (drift). Re-run with --force to overwrite."
                    )
                    .into());
                }
            }
            // Load typed, set the directory, and save — `save()` recomputes
            // and writes the stamp from the artifacts under `reference_dir`.
            let mut m =
                ferro_hgvs::prepare::manifest::ReferenceManifest::load_or_default(reference_dir)?;
            m.reference_dir = reference_dir.to_path_buf();
            m.save()?;
            // Report exactly what `save()` persisted (it recomputes and writes its
            // own stamp), not the separately-computed drift-guard value above.
            println!(
                "Wrote reference identity: {}",
                m.reference_identity.as_deref().unwrap_or("<none>")
            );
        } else {
            match verify_reference_identity(&v, reference_dir)? {
                IdentityStatus::Verified => println!("Reference identity: verified"),
                IdentityStatus::Unstamped => println!(
                    "Reference identity: unstamped (run `--write-identity` to enable drift detection)"
                ),
                IdentityStatus::Mismatch { expected, actual } => {
                    return Err(format!(
                        "Reference identity: MISMATCH (recorded {expected}, computed {actual}) — \
                         reference drifted; re-prepare or `--write-identity` if intentional"
                    )
                    .into());
                }
            }
        }

        // Recorded cdot data-release provenance (#1001): surface which pinned
        // cdot release this reference's cdot artifacts came from. When it is
        // absent, distinguish the two very different reasons — a reference
        // legitimately prepared with no cdot at all (`--no-cdot`) is not an old
        // reference, and saying so would be a falsehood.
        for line in cdot_data_version_lines(&v) {
            println!("{line}");
        }
    }

    if validate_cds {
        run_cds_consistency_check(reference_dir, cds_allowlist)?;
    }

    if build_cache {
        // Load the reference once so the cdot bincode cache is built/refreshed
        // now (a stale cache self-heals on this load), keeping subsequent runs
        // on the fast path. The constructed provider is intentionally dropped.
        use ferro_hgvs::commands::create_reference_provider;
        eprintln!("Building/refreshing reference cache (one-time)...");
        let started = std::time::Instant::now();
        let _provider = create_reference_provider(Some(reference_dir), false)?;
        eprintln!("Reference cache ready in {:.1?}.", started.elapsed());
    }

    // Report which path the cdot cache loads from, so a silent fast-path →
    // JSON-fallback regression (the #585 class) is visible rather than only
    // showing up as a slow startup. The nightly perf gate parses this line as a
    // timing-free co-assertion that the prepared cache is on the fast path.
    // Printed after `--build-cache` so it reflects the freshly built cache.
    match ferro_hgvs::commands::cdot_cache_load_source(reference_dir) {
        Ok(Some(ferro_hgvs::data::CdotLoadSource::Archive)) => {
            println!("cdot cache: archive");
        }
        Ok(Some(ferro_hgvs::data::CdotLoadSource::JsonFallback)) => {
            println!("cdot cache: json-fallback");
        }
        Ok(None) => {} // No manifest or cdot entry — nothing to report.
        Err(e) => eprintln!("warning: could not determine cdot cache source: {}", e),
    }

    Ok(())
}

/// The `ferro check` line(s) reporting a reference's recorded cdot data-release
/// provenance (#1001). Split out of `run_check` so every branch is directly
/// testable.
///
/// Reports **per artifact**, because a reference can legitimately mix releases:
/// `ferro prepare --ensembl --no-cdot` on an existing reference refreshes only
/// the Ensembl cdot, leaving the RefSeq cdot at an older pin. A single line
/// could only name one release for both — or, if dropped, claim the reference
/// "predates tracking" when it does not.
///
/// An artifact wired but absent from the map is reported as `not recorded`,
/// without guessing why: it may have been inherited from a run whose build did
/// not track releases, or had its release discarded by a build that cleared the
/// old single-value field on a partial refresh. That is distinct from a
/// reference with no cdot at all, which has nothing to version.
fn cdot_data_version_lines(manifest: &serde_json::Value) -> Vec<String> {
    // The per-artifact map is authoritative whenever it has entries. `ferro
    // prepare` migrates the superseded scalar into it and retires the scalar,
    // so the two normally never coexist — but a hand-edited manifest could
    // carry both, and the scalar must not shadow the more precise map.
    let versions = manifest
        .get("cdot_data_versions")
        .filter(|v| v.as_object().is_some_and(|m| !m.is_empty()));

    // Legacy scalar only (a manifest written before per-artifact tracking and
    // not yet re-prepared): report exactly what it says, attributed to the
    // whole reference, rather than inventing per-artifact detail it lacks.
    if versions.is_none() {
        if let Some(ver) = manifest.get("cdot_data_version").and_then(|x| x.as_str()) {
            return vec![format!("cdot data version: {ver} (all cdot artifacts)")];
        }
    }

    let wired: Vec<&str> = ferro_hgvs::prepare::cdot_artifact_fields()
        .filter(|key| manifest.get(*key).is_some_and(|x| !x.is_null()))
        .collect();
    if wired.is_empty() {
        return vec!["cdot data version: n/a (no cdot artifacts in this reference)".to_string()];
    }

    wired
        .into_iter()
        .map(|key| {
            match versions
                .and_then(|v| v.get(key))
                .and_then(serde_json::Value::as_str)
            {
                Some(ver) => format!("cdot data version [{key}]: {ver}"),
                None => format!("cdot data version [{key}]: not recorded"),
            }
        })
        .collect()
}

/// Scan every coding transcript in the prepared reference set for CDS
/// start-codon consistency (issue #629) and print a summary.
///
/// Loads the full reference (FASTA index + cdot metadata), enumerates the
/// coding transcripts from the cdot mapper, and checks that each one's
/// `cds_start` lands on an `ATG` in the served FASTA. A non-`ATG` start is the
/// data-side signal that the cdot annotation release and the mRNA FASTA release
/// disagree — the root cause behind #625's runtime protein-prediction declines.
/// Inconsistencies are reported as warnings; this does not (yet) fail the check.
fn run_cds_consistency_check(
    reference: &Path,
    cds_allowlist: Option<&Path>,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::reference::multi_fasta::MultiFastaProvider;
    use ferro_hgvs::reference::validate::{load_cds_allowlist, scan_cds_start_codons};
    use indicatif::ProgressBar;

    let allowlist = match cds_allowlist {
        Some(path) => load_cds_allowlist(path)?,
        None => std::collections::BTreeSet::new(),
    };

    let manifest_path = reference.join("manifest.json");
    eprintln!();
    eprintln!("=== CDS start-codon consistency (#629) ===");
    let provider = MultiFastaProvider::from_manifest(&manifest_path)?;

    // Enumerate the coding transcripts from the cdot mapper (CDS bounds
    // populated). Without cdot metadata there are no CDS coordinates to check.
    let Some(cdot) = provider.cdot_mapper() else {
        eprintln!("  cdot metadata not available; nothing to validate.");
        return Ok(());
    };
    // Only check transcripts present in the FASTA at their EXACT version: a
    // cdot CDS coordinate is only meaningful against the matching-version
    // sequence. A cdot version absent from the FASTA is a version-coverage gap
    // (#645/#653), and checking it against a different version's bytes (which
    // the provider's normal version-flex resolution would do) is a false
    // positive, not a #629 CDS-frame inconsistency.
    let coding_ids: Vec<String> = cdot
        .transcript_ids()
        .filter(|id| {
            cdot.get_transcript(id)
                .is_some_and(|t| t.cds_start.is_some() && t.cds_end.is_some())
                && provider.contains_exact_sequence(id)
        })
        .map(str::to_string)
        .collect();

    eprintln!("  Scanning {} coding transcripts...", coding_ids.len());
    let pb = ProgressBar::new(coding_ids.len() as u64);
    let report = scan_cds_start_codons(
        &provider,
        coding_ids.iter().inspect(|_| pb.inc(1)),
        &allowlist,
    );
    pb.finish_and_clear();

    eprintln!("  Examined:      {}", report.coding_examined);
    eprintln!("  Inconsistent:  {}", report.inconsistent.len());
    if report.alternative_start > 0 {
        eprintln!(
            "  Alt start:     {} (recognized CTG/GTG/TTG initiators — legitimate)",
            report.alternative_start
        );
    }
    if report.allowlisted > 0 {
        eprintln!("  Allowlisted:   {}", report.allowlisted);
    }
    if report.ambiguous_skipped > 0 {
        eprintln!(
            "  Ambiguous:     {} (first codon contained N/IUPAC)",
            report.ambiguous_skipped
        );
    }
    if report.unresolved > 0 {
        eprintln!(
            "  Unresolved:    {} (no served sequence or CDS start out of range)",
            report.unresolved
        );
    }
    if report.load_errors > 0 {
        eprintln!(
            "  Load errors:   {} (transcript failed to load from the provider)",
            report.load_errors
        );
    }

    if report.has_inconsistencies() {
        // Cap the listed accessions so a badly-mismatched reference set does not
        // flood the terminal; the count above is the authoritative total.
        const MAX_LISTED: usize = 50;
        eprintln!();
        eprintln!(
            "  WARNING: {} coding transcript(s) have a non-initiator CDS start codon \
             (neither ATG nor CTG/GTG/TTG — cdot CDS coordinates inconsistent with \
             the transcript FASTA):",
            report.inconsistent.len()
        );
        for inc in report.inconsistent.iter().take(MAX_LISTED) {
            eprintln!(
                "    {} (starts with {})",
                inc.transcript_id, inc.observed_start_codon
            );
        }
        if report.inconsistent.len() > MAX_LISTED {
            eprintln!(
                "    ... and {} more",
                report.inconsistent.len() - MAX_LISTED
            );
        }
    } else {
        eprintln!("  All examined coding transcripts start with a recognized initiator.");
    }

    Ok(())
}

/// Build a transcripts.json from a FASTA file and CDS coordinates.
///
/// Creates a single-exon transcript record directly from a FASTA sequence and
/// user-supplied CDS start/end positions (in transcript coordinates), without
/// requiring a GFF3 intermediary. The exon spans the full contig. For plus-strand
/// transcripts, transcript coordinates equal genomic coordinates; for minus-strand
/// the sequence is reverse-complemented and the CDS positions are interpreted
/// against the reverse-complemented (transcript) sequence.
#[allow(clippy::too_many_arguments)]
fn run_build_transcript(
    fasta_path: &Path,
    cds_start: u64,
    cds_end: u64,
    output: &PathBuf,
    id: Option<&str>,
    strand: &str,
    contig: Option<&str>,
    gene: Option<&str>,
    genome_build: &str,
    emit_genomic_sequences: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    use ferro_hgvs::reference::annotation::{build_transcript, BuildTranscriptConfig};

    // Build the config, mirroring the CLI flags. The construction and
    // serialization live in `ferro_hgvs::reference::annotation::build_transcript`
    // so this command and the Python binding produce byte-identical output.
    let config = BuildTranscriptConfig {
        cds_start,
        cds_end,
        id: id.map(str::to_string),
        strand: strand.to_string(),
        contig: contig.map(str::to_string),
        gene: gene.map(str::to_string),
        genome_build: genome_build.to_string(),
        emit_genomic_sequences,
    };

    let outcome = build_transcript(fasta_path, &config)?;

    // Warn if a large genome was embedded (a no-op when nothing was emitted).
    warn_if_genomic_sequences_large(outcome.emitted_genomic_bytes);

    std::fs::write(output, serde_json::to_string_pretty(&outcome.json)?)?;
    eprintln!(
        "Wrote 1 transcript ({}) to {}",
        outcome.transcript_id,
        output.display()
    );

    Ok(())
}

#[cfg(test)]
mod tests {
    #[derive(Default)]
    struct FlushWriter {
        bytes: Vec<u8>,
        last_flush: Option<Vec<u8>>,
    }
    impl Write for FlushWriter {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.bytes.write(bytes)
        }
        fn flush(&mut self) -> io::Result<()> {
            self.last_flush = Some(self.bytes.clone());
            Ok(())
        }
    }

    /// Assembly-qualified genomic contexts contain an extra pair of
    /// parentheses before the transcript reference.
    #[test]
    fn search_prefix_matches_a_transcript_after_an_assembly_reference() {
        let hgvs = "GRCh38(chr1)(NM_000088.3):c.51+1A>G";
        assert_eq!(
            super::without_compound_wrapper(hgvs).as_deref(),
            Some("NM_000088.3:c.51+1A>G")
        );
        for prefix in ["NM_000088.3:", "NM_000088.3:c.51", "GRCh38(chr1)"] {
            assert!(super::matches_search_prefix(hgvs, prefix), "{prefix}");
        }
        assert!(!super::matches_search_prefix(hgvs, "chr1:"));
    }

    /// `--search` matches the leading accession, or the transcript inside a
    /// genomic-reference wrapper, but not a gene symbol (#2302).
    #[test]
    fn search_prefix_matches_the_transcript_inside_a_genomic_reference() {
        use super::matches_search_prefix as m;
        let wrapped = "NC_000001.11(NM_000088.3):c.51+1A>G";
        assert!(m(wrapped, "NC_000001"));
        assert!(m(wrapped, "NM_"));
        assert!(m(wrapped, "NM_000088.3"));
        assert!(!m(wrapped, "NR_"));
        assert!(!m(wrapped, "000088"));
        assert!(m("NG_012232.1(NM_004006.2):c.93+1G>T", "NM_004006"));
        assert!(m("NM_000088.3:c.2A>G", "NM_"));
        assert!(!m("NM_000088.3(COL1A1):c.2A>G", "COL1A1"));
    }

    /// A prefix that runs past the transcript accession matches a wrapped
    /// value exactly as it matches the bare one: the wrapped value is compared
    /// with the wrapper removed (`NC_…(ACC):rest` as `ACC:rest`), so pinning a
    /// version with `NM_000088.3:` does not drop the intronic rows (#2302).
    #[test]
    fn search_prefix_past_the_accession_matches_a_wrapped_value() {
        use super::matches_search_prefix as m;
        let wrapped = "NC_000017.11(NM_000088.3):c.51+1A>G";
        let bare = "NM_000088.3:c.51+1A>G";
        for prefix in [
            "NM_000088.3",
            "NM_000088.3:",
            "NM_000088.3:c.",
            "NM_000088.3:c.51",
            "NM_000088.3:c.51+1A>G",
        ] {
            assert!(m(bare, prefix), "bare {prefix}");
            assert!(m(wrapped, prefix), "wrapped {prefix}");
        }
        for prefix in [
            "NM_000088.30",
            "NM_000088.3:n.",
            "NM_000088.3:c.52",
            "NM_000088.3)",
            "NM_000088.3):",
        ] {
            assert!(!m(bare, prefix), "bare {prefix}");
            assert!(!m(wrapped, prefix), "wrapped {prefix}");
        }
        // The whole wrapped value still matches on its outer reference.
        assert!(m(wrapped, "NC_000017.11(NM_000088.3):c."));
        // A gene selector is not a transcript, even past the accession.
        assert!(!m("NC_000017.11(COL1A1):c.51+1A>G", "COL1A1:"));
    }

    #[test]
    fn review_round3_header_eof_is_not_read_again() {
        struct EofOnceReader {
            input: std::io::Cursor<Vec<u8>>,
            eof_reads: usize,
        }
        impl std::io::Read for EofOnceReader {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if buf.is_empty() {
                    return Ok(0);
                }
                let count = self.input.read(buf)?;
                if count != 0 {
                    return Ok(count);
                }
                self.eof_reads += 1;
                if self.eof_reads == 1 {
                    Ok(0)
                } else {
                    Err(io::Error::other("reader polled after EOF"))
                }
            }
        }
        let fixed = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        let cases = [
            String::new(),
            "\n\r\n".to_string(),
            format!("##fileformat=VCFv4.3\n{fixed}\n"),
            format!("\r\n##fileformat=VCFv4.3\r\n{fixed}\r\n\r\n"),
            format!("##fileformat=VCFv4.3\n{fixed}"),
        ];
        let db = TranscriptDb::new();
        let annotator = VcfAnnotator::new(&db);
        for input in cases {
            for workers in [1, 2] {
                for capacity in [1, input.len().max(1)] {
                    let mut reader = BufReader::with_capacity(
                        capacity,
                        EofOnceReader {
                            input: std::io::Cursor::new(input.as_bytes().to_vec()),
                            eof_reads: 0,
                        },
                    );
                    let mut output = Vec::new();
                    let result = annotate_vcf_lines(
                        &mut reader,
                        &mut output,
                        &annotator,
                        GenomeBuild::GRCh38,
                        workers,
                        &mut AlleleDiagnostics::new(false),
                        &mut DefaultedBuildWarning::new(
                            Some(GenomeBuild::GRCh38),
                            OutputFormat::Vcf,
                        ),
                    );
                    assert!(
                        result.is_ok(),
                        "input={input:?} workers={workers} capacity={capacity}: {result:?}"
                    );
                    assert_eq!(reader.get_ref().eof_reads, 1);
                    let output = String::from_utf8(output).unwrap();
                    assert!(output.starts_with("##fileformat=VCFv4.3\n"));
                    assert!(output.lines().all(|line| line.starts_with('#')));
                    assert_eq!(
                        output.lines().filter(|line| *line == fixed).count(),
                        usize::from(input.contains(fixed))
                    );
                }
            }
        }
    }

    #[test]
    fn review_input_error_drains_the_same_valid_prefix_in_parallel() {
        struct FailingReader(std::io::Cursor<Vec<u8>>);
        impl std::io::Read for FailingReader {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let count = self.0.read(buf)?;
                if count == 0 {
                    Err(io::Error::other("injected input failure"))
                } else {
                    Ok(count)
                }
            }
        }
        let db = TranscriptDb::new();
        let annotator = VcfAnnotator::new(&db);
        let mut outputs = Vec::new();
        let mut results = Vec::new();
        for workers in [1, 2] {
            let mut reader = BufReader::new(FailingReader(std::io::Cursor::new(
                b"chr1\t1\t.\tA\tG\t.\t.\t.\n".to_vec(),
            )));
            let mut output = FlushWriter::default();
            let result = annotate_vcf_lines(
                &mut reader,
                &mut output,
                &annotator,
                GenomeBuild::GRCh38,
                workers,
                &mut AlleleDiagnostics::new(false),
                &mut DefaultedBuildWarning::new(Some(GenomeBuild::GRCh38), OutputFormat::Vcf),
            );
            results.push((result, output));
        }
        for (result, output) in results {
            let error = result.unwrap_err();
            assert_eq!(error.to_string(), "injected input failure");
            assert_eq!(
                error.downcast_ref::<io::Error>().unwrap().kind(),
                io::ErrorKind::Other
            );
            assert_eq!(output.last_flush.as_deref(), Some(output.bytes.as_slice()));
            let output = String::from_utf8(output.bytes).unwrap();
            assert!(output.ends_with("chr1\t1\t.\tA\tG\t.\t.\t.\n"), "{output}");
            assert_eq!(
                output
                    .split_terminator('\n')
                    .filter(|line| !line.starts_with('#'))
                    .collect::<Vec<_>>(),
                ["chr1\t1\t.\tA\tG\t.\t.\t."]
            );
            outputs.push(output);
        }
        assert_eq!(outputs[0], outputs[1]);
    }

    #[test]
    fn review_round3_parse_failure_returns_only_after_flushing_later_rows() {
        let db = TranscriptDb::new();
        let annotator = VcfAnnotator::new(&db);
        for workers in [1, 2] {
            let mut reader = BufReader::new(&b"chr1\tabc\t.\tA\tG\nchr1\t1\t.\tA\tG\n"[..]);
            let mut writer = FlushWriter::default();
            let error = annotate_vcf_lines(
                &mut reader,
                &mut writer,
                &annotator,
                GenomeBuild::GRCh38,
                workers,
                &mut AlleleDiagnostics::new(false),
                &mut DefaultedBuildWarning::new(Some(GenomeBuild::GRCh38), OutputFormat::Vcf),
            )
            .unwrap_err();
            assert_eq!(error.to_string(), "1 invalid VCF input line(s) encountered");
            assert_eq!(writer.last_flush.as_deref(), Some(writer.bytes.as_slice()));
            assert!(String::from_utf8(writer.bytes)
                .unwrap()
                .ends_with("chr1\t1\t.\tA\tG\t.\t.\t.\n"));
        }
    }
    /// `json_string` escapes every character JSON requires and leaves the rest
    /// alone (#2321). This covers all the `vcf-to-hgvs` JSON fields at once;
    /// the CLI tests in `tests/it/issue_2321_vcf_json_escape.rs` can reach
    /// only the transcript line's fields with a hostile value, because CHROM,
    /// REF and ALT are validated before the genomic line is written.
    #[test]
    fn json_string_escapes_what_json_requires() {
        assert_eq!(super::json_string(""), r#""""#);
        assert_eq!(
            super::json_string("NM_000088.3:c.1A>G"),
            r#""NM_000088.3:c.1A>G""#
        );
        assert_eq!(super::json_string(r#"a"b\c"#), r#""a\"b\\c""#);
        assert_eq!(super::json_string("a\tb\nc"), r#""a\tb\nc""#);
        assert_eq!(super::json_string("\u{1}"), r#""\u0001""#);
        assert_eq!(super::json_string("é"), "\"é\"");
    }

    /// `normalize --help` must name every `FERRO_PARTITION` value the parser
    /// accepts.
    ///
    /// This documentation went stale within an hour of being written: the
    /// `canonical-coalesced` rule landed while the PR describing the switch was
    /// open, and nothing connected the two. That matters more than an ordinary
    /// doc drift, because the help text itself warns that an unrecognised value
    /// falls back to `live` with no CLI-visible signal — so a reader who does
    /// not find a value here reasonably concludes it does not exist.
    ///
    /// Pinned against the rendered help rather than the source string, so a
    /// clap attribute that silently stopped being applied would also fail.
    ///
    /// The help no longer carries the "confirm you see some differences"
    /// workaround, because an unrecognised value is now refused outright. It
    /// still has to name every arm: the arms are what the rejection offers.
    #[test]
    fn normalize_help_documents_every_partition_value() {
        use clap::CommandFactory;
        let mut command = super::Cli::command();
        let mut normalize = command
            .find_subcommand_mut("normalize")
            .expect("`normalize` subcommand")
            .clone();
        let help = normalize.render_long_help().to_string();
        for value in [
            "live",
            "shadow",
            "canonical",
            "canonical-coalesced",
            "ruled",
        ] {
            assert!(
                help.contains(value),
                "`normalize --help` does not mention the `{value}` partition rule; \
                 every value `partition_rule_from_env` accepts has to appear here, \
                 because an unrecognised one is refused and this list is how a \
                 reader learns which arms the build has"
            );
        }
        if cfg!(feature = "dev") {
            assert!(
                help.contains("op-extract"),
                "dev-only arm must be documented"
            );
        } else {
            assert!(
                !help.contains("op-extract"),
                "release help must not advertise the dev-only arm"
            );
        }
        assert!(
            !help.contains("Every arm is still honoured in every build"),
            "help must distinguish build-dependent arm availability"
        );
        assert!(
            help.contains("FERRO_PARTITION"),
            "the switch itself must be named in the help"
        );
    }

    #[test]
    fn mutalyzer_subcommand_parses_its_arguments() {
        use clap::Parser;
        let cli = super::Cli::try_parse_from([
            "ferro",
            "mutalyzer",
            "NM_000088.3:c.589G>T",
            "--transcript",
            "NM_000088.3",
            "--reference",
            "reference-dir",
            "--format",
            "json",
        ])
        .expect("`ferro mutalyzer` arguments should parse");
        match cli.command {
            super::Commands::Mutalyzer {
                variant,
                transcript,
                reference,
                format,
                ..
            } => {
                assert_eq!(variant.as_deref(), Some("NM_000088.3:c.589G>T"));
                assert_eq!(transcript.as_deref(), Some("NM_000088.3"));
                assert_eq!(reference, std::path::PathBuf::from("reference-dir"));
                assert_eq!(format, "json");
            }
            _ => panic!("expected Commands::Mutalyzer"),
        }
    }

    #[test]
    fn mutalyzer_transcript_resolution_prefers_the_flag_and_guards_genomic_input() {
        use super::resolve_mutalyzer_transcript;

        // An explicit --transcript always wins, whatever the input's own axis.
        let coding = parse_hgvs("NM_000059.4:c.6T>G").expect("valid coding HGVS");
        assert_eq!(
            resolve_mutalyzer_transcript(&coding, Some("NM_other.1")).unwrap(),
            "NM_other.1"
        );

        // A transcript-coordinate input falls back to its own accession.
        assert_eq!(
            resolve_mutalyzer_transcript(&coding, None).unwrap(),
            "NM_000059.4"
        );

        // A genomic input with no --transcript is a clear, specific error — not a
        // fall-through that later fails obscurely against a chromosome accession.
        let genomic = parse_hgvs("NC_000013.11:g.32316466T>G").expect("valid genomic HGVS");
        assert_eq!(
            resolve_mutalyzer_transcript(&genomic, None).unwrap_err(),
            "--transcript is required for a genomic input"
        );

        // ...but with --transcript the genomic input resolves.
        assert_eq!(
            resolve_mutalyzer_transcript(&genomic, Some("NM_000059.4")).unwrap(),
            "NM_000059.4"
        );

        // A compound input falls back to its BARE transcript accession: the
        // projector looks the transcript up by id, and the genomic-context wrapper
        // is not one.
        let compound = parse_hgvs("NC_000013.11(NM_000059.4):c.6T>G").expect("valid compound HGVS");
        assert_eq!(
            resolve_mutalyzer_transcript(&compound, None).unwrap(),
            "NM_000059.4"
        );

        // A protein input with no --transcript names its own axis, not "genomic".
        let protein = parse_hgvs("NP_000050.3:p.Arg2Ser").expect("valid protein HGVS");
        assert_eq!(
            resolve_mutalyzer_transcript(&protein, None).unwrap_err(),
            "--transcript is required for a protein input"
        );
    }

    use super::*;

    #[test]
    fn reports_no_cdot_reference_as_nothing_to_version() {
        // A reference prepared with `--no-cdot` is not an *old* reference, so
        // `ferro check` must not claim it predates version tracking (#1001).
        let manifest = serde_json::json!({ "prepared_at": "2026-07-23" });
        assert_eq!(
            cdot_data_version_lines(&manifest),
            vec!["cdot data version: n/a (no cdot artifacts in this reference)"]
        );
    }

    #[test]
    fn explicit_null_cdot_fields_do_not_count_as_wired() {
        let manifest = serde_json::json!({
            "cdot_json": serde_json::Value::Null,
            "ensembl_cdot_grch37_json": serde_json::Value::Null,
        });
        assert_eq!(
            cdot_data_version_lines(&manifest),
            vec!["cdot data version: n/a (no cdot artifacts in this reference)"]
        );
    }

    #[test]
    fn reports_a_release_per_wired_artifact() {
        let manifest = serde_json::json!({
            "cdot_json": "cdot/cdot-0.2.32.refseq.GRCh38.json.gz",
            "ensembl_cdot_json": "cdot/cdot-0.2.32.ensembl.GRCh38.json.gz",
            "cdot_data_versions": {
                "cdot_json": "data_v0.2.32",
                "ensembl_cdot_json": "data_v0.2.32",
            },
        });
        assert_eq!(
            cdot_data_version_lines(&manifest),
            vec![
                "cdot data version [cdot_json]: data_v0.2.32",
                "cdot data version [ensembl_cdot_json]: data_v0.2.32",
            ]
        );
    }

    #[test]
    fn reports_a_mixed_reference_honestly() {
        // The case that motivated per-artifact provenance: `--ensembl
        // --no-cdot` on an existing reference refreshes only the Ensembl cdot
        // (plain `--ensembl` also refreshes GRCh38 RefSeq). Each artifact is
        // reported with the release it actually came from — neither a single
        // wrong release, nor a bogus "predates tracking".
        let manifest = serde_json::json!({
            "cdot_json": "cdot/cdot-0.2.28.refseq.GRCh38.json.gz",
            "ensembl_cdot_json": "cdot/cdot-0.2.32.ensembl.GRCh38.json.gz",
            "cdot_data_versions": {
                "cdot_json": "data_v0.2.28",
                "ensembl_cdot_json": "data_v0.2.32",
            },
        });
        assert_eq!(
            cdot_data_version_lines(&manifest),
            vec![
                "cdot data version [cdot_json]: data_v0.2.28",
                "cdot data version [ensembl_cdot_json]: data_v0.2.32",
            ]
        );
    }

    #[test]
    fn reports_a_wired_but_unrecorded_artifact_as_not_recorded() {
        let manifest = serde_json::json!({ "cdot_json": "cdot/cdot-0.2.28.refseq.GRCh38.json.gz" });
        assert_eq!(
            cdot_data_version_lines(&manifest),
            vec!["cdot data version [cdot_json]: not recorded"]
        );
    }

    #[test]
    fn a_non_empty_map_wins_over_a_stale_legacy_scalar() {
        // The exact state the bug produced: a schema-3 reference re-prepared by
        // a build that stamped the map but left the scalar in place. Reporting
        // the scalar first suppressed every per-artifact line and named a
        // release older than the reference actually had. `ferro prepare` now
        // migrates and retires the scalar, but a hand-edited manifest can still
        // carry both, and the map must win.
        let manifest = serde_json::json!({
            "cdot_json": "cdot/cdot-0.2.28.refseq.GRCh38.json.gz",
            "ensembl_cdot_json": "cdot/cdot-0.2.32.ensembl.GRCh38.json.gz",
            "cdot_data_version": "data_v0.2.28",
            "cdot_data_versions": {
                "cdot_json": "data_v0.2.28",
                "ensembl_cdot_json": "data_v0.2.32",
            },
        });
        assert_eq!(
            cdot_data_version_lines(&manifest),
            vec![
                "cdot data version [cdot_json]: data_v0.2.28",
                "cdot data version [ensembl_cdot_json]: data_v0.2.32",
            ]
        );
    }

    #[test]
    fn an_empty_map_does_not_suppress_the_legacy_scalar() {
        // `skip_serializing_if` keeps an empty map out of the JSON, but a
        // hand-written `{}` must not shadow the scalar either.
        let manifest = serde_json::json!({
            "cdot_json": "cdot/cdot-0.2.32.refseq.GRCh38.json.gz",
            "cdot_data_version": "data_v0.2.32",
            "cdot_data_versions": {},
        });
        assert_eq!(
            cdot_data_version_lines(&manifest),
            vec!["cdot data version: data_v0.2.32 (all cdot artifacts)"]
        );
    }

    #[test]
    fn legacy_scalar_version_is_still_reported() {
        // A manifest written before per-artifact tracking carries the scalar.
        // Report what it says, scoped to the whole reference — it carries no
        // per-artifact detail to invent.
        let manifest = serde_json::json!({
            "cdot_json": "cdot/cdot-0.2.32.refseq.GRCh38.json.gz",
            "cdot_data_version": "data_v0.2.32",
        });
        assert_eq!(
            cdot_data_version_lines(&manifest),
            vec!["cdot data version: data_v0.2.32 (all cdot artifacts)"]
        );
    }

    #[test]
    fn every_cdot_field_is_reported_when_wired() {
        for key in ferro_hgvs::prepare::cdot_artifact_fields() {
            let manifest = serde_json::json!({ key: "cdot/some-cdot.json.gz" });
            let lines = cdot_data_version_lines(&manifest);
            assert_eq!(lines.len(), 1, "{key} should be reported");
            assert!(
                lines[0].contains(key),
                "{key} should name itself in its line, got: {}",
                lines[0]
            );
        }
    }
}
