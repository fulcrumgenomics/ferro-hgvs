# Reference data

Parsing needs no reference data. Normalization does — it must read the transcript and genome
sequences a description refers to. `ferro prepare` downloads and assembles them into a reference
directory.

## Prepare a reference

```bash
ferro prepare --output-dir ferro-reference
```

This downloads RefSeq transcripts, genome FASTAs, and cdot metadata, and writes them under
`ferro-reference/`. A bare `prepare` builds a **RefSeq-only** reference — accessions `NM_` / `NR_` /
`NP_` / `NG_`.

## Verify it

```bash
ferro check --reference ferro-reference
```

Optionally pre-build the on-disk cdot cache as a setup step, so the one-time cache build does not
slow the start of a real (or timed) run:

```bash
ferro check --reference ferro-reference --build-cache
```

A cdot cache (`.rkyv` or `.bin`) written by a ferro version with another cache format is refused
with a message to rebuild it: re-run `ferro prepare`, or delete the cache so it is regenerated from
the cdot JSON.

### Genome build of cdot rows

A cdot transcript normally nests its alignments under `genome_builds`, keyed by build, and each is
used only for its own build. A flat row (`contig`, `strand` and `exons` at the top level) may name
its build with `"genome_build"` (`GRCh37` or `GRCh38`; `hg19` and `hg38` are read as those). In the
primary cdot file, a flat row that does not name one is loaded under the loader's build, but that
build is a default, not evidence: the service maps such a row only when its `contig` is the exact
versioned `NC_` accession of the requested chromosome, and refuses a chromosome alias such as `chr7`
(the g. description is still returned). In a cdot file layered as a secondary build, whether
loaded at startup or deferred until first use, a flat row that does not name a build is on that
build; a row that names a build is on the build it names.

## Optional data

Two opt-in flags provision more than RefSeq. Pass them at prepare time; both are incremental, so
re-running `prepare` over an existing reference adds the requested data and preserves what is already
there.

**Ensembl support** (accessions `ENST` / `ENSG` / `ENSP`) — downloads Ensembl cdot metadata and cDNA
FASTAs (~1 GB+); off by default. Without it, an Ensembl input reports "Reference not found":

```bash
ferro prepare --output-dir ferro-reference --ensembl
```

**RefSeqGene placements** — derives version-independent `NG_` placements and the
`NG_`→transcript-version map, required to resolve legacy gene-symbol selectors (`NG_(GENE):c.…`) and
bare-`NG_` hosted lookups:

```bash
ferro prepare --output-dir ferro-reference \
  --derive-ng-placements path/to/ng_accessions.txt
```

A fully-provisioned reference combines both in one run:

```bash
ferro prepare --output-dir ferro-reference --ensembl \
  --derive-ng-placements path/to/ng_accessions.txt
```

## Genomic-parent placements

`ferro prepare` also downloads genomic-parent placement data used to project transcript-coordinate variants into a genomic parent's own frame (#480):
- **RefSeqGene→genome alignments** (`GCF_*_refseqgene_alignments.gff3`, from NCBI's archived `alignments/ARCHIVE/all/` — the feed stopped updating in 2024; latest GRCh38 is the RS-109/p13 snapshot, valid for p14 since primary `NC_` accessions are unchanged) → manifest `refseqgene_alignments`; parsed by `MultiFastaProvider` into per-`NG_` `GenomicPlacement`. The corresponding GRCh37 snapshot (`GCF_000001405.25_105.*`) → manifest `refseqgene_alignments_grch37`, merged with the GRCh38 file so an `NG_` resolves to its build-appropriate placement (#653/#713).
- **LRG XML** genomic mapping → per-`LRG_` `GenomicPlacement` (parsed on demand).

`ReferenceProvider::genomic_placement` exposes these; `VariantProjector::project_to_genomic` composes the `NM_`→`NC_` (cdot) step with the `NC_`→`NG_`/`LRG_` transform to re-express coordinates in the parent frame. With no placement it declines rather than emit chromosome coordinates under the parent accession. That transform is **affine only when the placement carries no alignment gaps** — an LRG record lists `<diff>` elements alongside its `<mapping_span>`, and since #1833 the indel ones are carried on the placement and honoured, so 46 of the prepared reference's 1294 LRG records map through a gap list rather than a pure offset (#1499).

## Using it

Point any normalizing command at the directory:

```bash
ferro normalize -i variants.txt --reference ferro-reference/
```

To guard against a reference that has drifted on disk, add `--strict-reference`, which hard-fails if
the reference's content no longer matches its recorded identity (the default warns and proceeds).

## Faster reads: the 2-bit sequence store

Normalization has to read reference bases constantly. Read straight from the FASTA text, every access
pays to strip newlines and upper-case the bytes — which profiling shows dominates the time `ferro
normalize` spends reading the reference. `ferro prepare` avoids that by doing the work **once**:
alongside the usual files it writes a `sequence_store.pac` sidecar — the reference sequences decoded
and packed two bits per base (the same idea as bwa's `.pac`). At run time `normalize` and `project`
memory-map that file and read bases directly, so the per-access decode disappears, with
**byte-for-byte identical output**. In our own runs — roughly 500,000 ClinVar variants, single-threaded,
with a warm page cache — this cut wall-clock time by about a third. Treat that as indicative rather than
a benchmark: the speedup depends on your corpus, CPU, and storage, so measure it on your own workload
(time the same `ferro normalize` run with and without a `sequence_store.pac` beside the reference).

The sidecar is written as part of the normal `prepare` step — there is no separate command:

```bash
# Writes ferro-reference/sequence_store.pac alongside the other files:
ferro prepare --output-dir ferro-reference

# --force rebuilds it even when a matching one is already present:
ferro prepare --output-dir ferro-reference --force
```

There is nothing to turn on:

- **It is built automatically** by `ferro prepare`, and rebuilt when you re-prepare. `--force` rebuilds
  it even if a matching one is already present; without `--force` a matching sidecar is kept and the
  one-time pack skipped.
- **It is loaded automatically** by `normalize` and `project` whenever a `sequence_store.pac` sits
  beside the reference. The one-time build cost is paid only by `prepare`, never by an ordinary run.
- **It fails safe.** If the sidecar is absent, was built for a different reference, or is unreadable,
  ferro silently falls back to reading the FASTA text — the result is the same either way. The
  sidecar's fingerprint includes a SHA-256 of every source FASTA and `.fai`, so an edited reference,
  or a store copied in from a different reference, is detected; the stale store is then ignored and
  rebuilt on your next `ferro prepare` — no `--force` needed. The store is a speed-up, never a source
  of different answers.
- **Moving the reference keeps the store.** Directory paths are not part of the fingerprint, so a
  renamed, moved or copied reference *directory* still uses its sidecar. Each source file's own name
  is part of it, though: renaming a FASTA (and its `.fai`) makes ferro ignore the existing sidecar
  and read the FASTA text until the next `ferro prepare`. To avoid rehashing the reference on
  every run, on Unix the digests are cached in `sequence_store.pac.digests` under each file's
  device, inode, size, modification time and change time (ctime). The path is not part of that key:
  a rename within the same filesystem keeps the file's state and reuses its digest, while a copy, a
  move to another filesystem or an edit gives a new state, which is hashed once. A digest is saved
  only once the file has been unchanged for a few seconds, and only if the cache file can be written.
  Where nothing is saved (other platforms, which have no inode numbers to key on, a read-only
  directory, or a cache that does not persist, as in some container images), every run that loads
  the store hashes the whole reference. The cache relies on the filesystem updating a file's ctime
  on every write; on filesystems that do not (FAT/exFAT, some network mounts), an in-place edit that
  keeps the size and restores the modification time can go unnoticed — run `ferro prepare --force`
  after editing a reference there, which ignores the cached digests and rehashes every file.

To point at a store in a non-default location — or to force one to be built on first use — set
`FERRO_SEQUENCE_STORE` to its path:

```bash
FERRO_SEQUENCE_STORE=/path/to/sequence_store.pac \
  ferro normalize -i variants.txt --reference ferro-reference/
```
