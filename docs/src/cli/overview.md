# CLI reference

The `ferro` command groups its work into subcommands. Run `ferro <command> --help` for the full,
authoritative options of any one — this page is a map, not a substitute.

## Core

| Command | What it does |
|---|---|
| `parse` | Parse and validate an HGVS description (no reference needed). |
| `normalize` | Rewrite descriptions into canonical form (needs a reference). See [Normalize variants](../guide/normalize-variants.md). |
| `project` | Re-express a variant on a chosen output axis (`g` / `c` / `n` / `p` / `r`). |
| `mutalyzer` | Show a Mutalyzer-style view: the normalized form and every axis at once. See [A Mutalyzer-style multi-axis view](../guide/mutalyzer-view.md). |
| `explain` | Explain an error or warning code (e.g. `ferro explain W3003`). |

## Reference data

| Command | What it does |
|---|---|
| `prepare` | Download and assemble reference data. See [Reference data](../guide/reference-data.md). |
| `check` | Verify a reference directory is ready (optionally pre-build the cache). |
| `convert-gff` | Convert a GFF3/GTF annotation to `transcripts.json`. |
| `build-transcript` | Build a single-exon `transcripts.json` from a FASTA + CDS coordinates. |

## VCF and interchange

| Command | What it does |
|---|---|
| `annotate-vcf` | Annotate a VCF file with HGVS notation. |
| `vcf-to-hgvs` / `hgvs-to-vcf` | Convert between VCF and HGVS. |
| `extract-hgvs` | Extract HGVS patterns from VEP-annotated VCF files. |
| `liftover` | Lift genomic coordinates between genome builds. |

`annotate-vcf` and `vcf-to-hgvs --gff` write a `c.`/`n.` description with an intronic position on
the genomic sequence the transcript is placed on, for example `NC_000017.11(NM_000088.3):c.51+1A>G`,
because a transcript reference has no introns. The genomic accession comes from the transcript's
contig and the `--build` the annotation was loaded with, which defaults to GRCh38: pass
`--build GRCh37` for GRCh37 data on `chr1`/`1`-style contigs, or the intronic descriptions name the
GRCh38 accession. The same holds for the `g.` descriptions of `vcf-to-hgvs`, with or without `--gff`.
When `--build` is not given and the output names an accession the default resolved from such a
contig, both commands print one build warning on stderr per run; stdout is unchanged. The warning
is a `WARNING: --build was not given, ...` line in text mode and a JSON object with `status: "warning"`
under `vcf-to-hgvs --format json`. A contig that is already a versioned `NC_`/`NT_`/`NW_` accession is
used as is only when ferro's accession parser reads it back verbatim, on the `g.` path too
(`NG_` contigs are not accepted). A zero-padded version such as `NC_000001.011` fails this check,
so genomic conversion rejects it rather than renaming it `NC_000001.11`.
The description keeps the bare transcript reference
(`NM_000088.3:c.51+1A>G`) when the contig has no `NC_`/`NT_`/`NW_` accession (an alt or unplaced
UCSC name, for example), when the record's contig is not the transcript's sequence, and when the
transcript ID would read back as a gene symbol inside the parentheses (for example, an unversioned
custom ID). Recognized unversioned Ensembl transcript IDs can use the wrapper. LRG transcripts also stay bare (`LRG_199t1:c.357+1G>A`), since an LRG is its own genomic
reference. The library's strict parse configuration (`ErrorConfig::strict()`) accepts these LRG
transcript forms. Bare RefSeq forms in W4007's scope remain refused in strict mode and accepted in
lenient mode; `ferro parse` does not apply W4007. `extract-hgvs --search` matches a wrapped value when the value as written or the
value without the wrapper (`NM_000088.3:c.51+1A>G`) starts with the prefix, so `NM_000088.3:` selects
the transcript's exonic and intronic rows alike.

## Generation and prediction

| Command | What it does |
|---|---|
| `generate` | Generate an HGVS description from components. |
| `describe` | Generate a description from reference and observed sequences. |
| `effect` | Predict the protein effect of a variant. |
| `backtranslate` | Backtranslate a protein variant to possible DNA variants. |

## Common options

Most commands accept `-i/--input <file>` (one description per line) and `-o/--output <file>`. The
output format is set with `-f/--format`, and the accepted values depend on the command: `text|json`
for `parse` and `project`, `text|json|tsv` for `normalize`, and `text|json|markdown` for `explain`.
Commands that normalize also accept `--reference <dir>` and `--error-mode <strict|lenient|silent>`.
