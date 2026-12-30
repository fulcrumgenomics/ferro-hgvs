//! cdot JSON parsing for transcript alignments.
//!
//! This module handles loading and parsing cdot JSON files which contain
//! transcript-to-genome alignments used for coordinate mapping.
//!
//! Supports both the real cdot format (with nested genome_builds) and
//! a simplified flat format for testing.
//!
//! # Coordinate Systems
//!
//! **IMPORTANT**: cdot uses MIXED coordinate systems!
//!
//! | Field | Basis | Format |
//! |-------|-------|--------|
//! | Genomic coordinates (`genome_start`, `genome_end`) | HGVS-value-based | Half-open `[start, end)` where `start` equals the numeric HGVS g. position of the first exonic base |
//! | Transcript coordinates (`tx_start`, `tx_end`) | 0-based | Half-open `[start, end)` |
//! | CDS coordinates (`cds_start`, `cds_end`) | 0-based | Half-open `[start, end)` |
//!
//! **Note on genomic coordinates**: `genome_start` stores the numeric value of the first HGVS
//! g. position in the exon (e.g., an exon starting at g.1000 has `genome_start = 1000`).
//! `genome_end` is one past the last HGVS g. position (exclusive). This differs from a
//! strict 0-based system: an exon at g.1000–g.1008 has `genome_start = 1000, genome_end = 1009`.
//!
//! For type-safe coordinate handling, see [`crate::coords`].

use crate::error::FerroError;
use crate::hgvs::accession_identity::{
    accession_base, ensembl_par_y_base_version, AccessionFallbackIndex, AccessionIdentity,
};
use crate::hgvs::location::CdsPos;
use crate::liftover::aliases::ContigAliases;
use crate::reference::transcript::GenomeBuild;
use crate::reference::Strand;
use bincode::Options;
use once_cell::sync::OnceCell;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use superintervals::IntervalMap;

/// rkyv-archivable mirror of the cdot cache. Kept fully separate from the
/// domain types (`CdotTranscript`, `Strand`, `CigarOp`) so the rkyv derives —
/// and the choice of an `i8` strand / flattened cigar encoding — stay contained
/// to the cache layer. `from_rkyv_file`/`to_rkyv_file` convert at the boundary.
mod rkyv_cache {
    use super::{AccessionFallbackIndex, CdotMapper, CdotTranscript, CigarOp};
    use crate::error::FerroError;
    use crate::reference::Strand;
    use rkyv::{Archive, Deserialize, Serialize};
    use rustc_hash::{FxHashMap, FxHashSet};
    use std::collections::HashMap;

    /// Bump whenever the layout below changes **or its coordinates change
    /// meaning**, so a stale archive is rejected by the version check (in
    /// addition to rkyv's own structural validation) and regenerated rather
    /// than mis-read.
    // v2 (#742): exon coordinates are now stored in the HGVS convention
    // (genome 1-based, tx 0-based half-open); a v1 cache holds the old raw
    // cdot convention and must be regenerated.
    // v3 (#972): `RkyvTx` gained `cds_start_incomplete`; a v2 cache has no such
    // field and would silently rehydrate every transcript as "complete".
    // v4 (#1619): `cds_start`/`cds_end` are now FLAT transcript offsets, mapped
    // out of cdot's gap-collapsed `start_codon`/`stop_codon` space. The layout
    // is unchanged, so rkyv's structural validation cannot see the difference —
    // a v3 cache would rehydrate the 58 gapped GRCh38 builds with a CDS short by
    // the enclosed gap, which is exactly the defect this bump exists to stop
    // surviving in a cache.
    // v5 (#2303): `RkyvSnapshot` gained `unestablished_primary`, the primary
    // accessions loaded from flat rows that did not name their genome build. A
    // v4 cache cannot say which rows those are, so it is rejected and rebuilt.
    // v6 (#2352): base_to_versioned retains the Ensembl PAR-Y discriminator,
    // stored as separate recognized-PAR-Y and legacy buckets that rank their
    // numeric versions independently.
    // v7: both of the above. A cache written as v5 lacks the PAR-Y buckets and
    // one written as v6 lacks `unestablished_primary`, so both are rebuilt.
    pub(super) const RKYV_FORMAT_VERSION: u32 = 7;

    #[derive(Archive, Serialize, Deserialize)]
    pub(super) struct RkyvCigar {
        /// 0 = Match, 1 = Insertion, 2 = Deletion.
        op: u8,
        len: u64,
    }

    #[derive(Archive, Serialize, Deserialize)]
    pub(super) struct RkyvTx {
        gene_name: Option<String>,
        contig: String,
        /// 1 = Plus, -1 = Minus, 0 = Unknown.
        strand: i8,
        exons: Vec<[u64; 4]>,
        cds_start: Option<u64>,
        cds_end: Option<u64>,
        exon_cigars: Vec<Option<Vec<RkyvCigar>>>,
        gene_id: Option<String>,
        protein: Option<String>,
        cds_start_incomplete: bool,
    }

    #[derive(Archive, Serialize, Deserialize)]
    pub(super) struct RkyvSnapshot {
        /// Format version — first field so a mismatch is a clean signal.
        pub(super) format_version: u32,
        pub(super) transcripts: HashMap<String, RkyvTx>,
        pub(super) contig_index: HashMap<String, Vec<String>>,
        pub(super) contig_alias_to_canonical: HashMap<String, String>,
        pub(super) legacy_base_to_versioned: HashMap<String, String>,
        pub(super) par_y_base_to_versioned: HashMap<String, String>,
        pub(super) lrg_to_refseq: HashMap<String, String>,
        pub(super) primary_build: Option<String>,
        pub(super) alt_build_transcripts: HashMap<String, HashMap<String, RkyvTx>>,
        /// See [`CdotMapper::unestablished_primary`]; sorted for a stable layout.
        pub(super) unestablished_primary: Vec<String>,
    }

    fn strand_to_i8(s: Strand) -> i8 {
        match s {
            Strand::Plus => 1,
            Strand::Minus => -1,
            Strand::Unknown => 0,
        }
    }
    /// Reject unknown tags rather than coercing them: a corrupt `.rkyv` whose
    /// strand byte is out of range must be regenerated, not silently read back
    /// as `Strand::Unknown`.
    fn strand_from_i8(v: i8) -> Result<Strand, FerroError> {
        match v {
            1 => Ok(Strand::Plus),
            -1 => Ok(Strand::Minus),
            0 => Ok(Strand::Unknown),
            other => Err(FerroError::Io {
                msg: format!("cdot rkyv archive has invalid strand tag {other}"),
            }),
        }
    }
    fn cigar_to_rkyv(c: &CigarOp) -> RkyvCigar {
        match *c {
            CigarOp::Match(n) => RkyvCigar { op: 0, len: n },
            CigarOp::Insertion(n) => RkyvCigar { op: 1, len: n },
            CigarOp::Deletion(n) => RkyvCigar { op: 2, len: n },
        }
    }

    pub(super) fn tx_to_rkyv(t: &CdotTranscript) -> RkyvTx {
        RkyvTx {
            gene_name: t.gene_name.clone(),
            contig: t.contig.clone(),
            strand: strand_to_i8(t.strand),
            exons: t.exons.clone(),
            cds_start: t.cds_start,
            cds_end: t.cds_end,
            exon_cigars: t
                .exon_cigars
                .iter()
                .map(|opt| opt.as_ref().map(|v| v.iter().map(cigar_to_rkyv).collect()))
                .collect(),
            gene_id: t.gene_id.clone(),
            protein: t.protein.clone(),
            cds_start_incomplete: t.cds_start_incomplete,
        }
    }

    /// Reject unknown op tags rather than coercing them to `Match`, for the same
    /// reason as [`strand_from_i8`].
    fn cigar_from_archived(a: &ArchivedRkyvCigar) -> Result<CigarOp, FerroError> {
        let len = a.len.to_native();
        match a.op {
            0 => Ok(CigarOp::Match(len)),
            1 => Ok(CigarOp::Insertion(len)),
            2 => Ok(CigarOp::Deletion(len)),
            other => Err(FerroError::Io {
                msg: format!("cdot rkyv archive has invalid cigar op tag {other}"),
            }),
        }
    }

    /// Build a `CdotTranscript` directly from the archived form — a single pass,
    /// avoiding an intermediate owned `RkyvTx`. Returns an error if any archived
    /// enum tag (strand, cigar op) is out of range, so a corrupt archive is
    /// rejected and regenerated rather than materialized with wrong data.
    fn tx_from_archived(a: &ArchivedRkyvTx) -> Result<CdotTranscript, FerroError> {
        Ok(CdotTranscript {
            gene_name: a.gene_name.as_ref().map(|s| s.as_str().to_string()),
            contig: a.contig.as_str().to_string(),
            strand: strand_from_i8(a.strand)?,
            exons: a
                .exons
                .iter()
                .map(|e| {
                    [
                        e[0].to_native(),
                        e[1].to_native(),
                        e[2].to_native(),
                        e[3].to_native(),
                    ]
                })
                .collect(),
            cds_start: a.cds_start.as_ref().map(|v| v.to_native()),
            cds_end: a.cds_end.as_ref().map(|v| v.to_native()),
            exon_cigars: a
                .exon_cigars
                .iter()
                .map(|opt| {
                    opt.as_ref()
                        .map(|v| {
                            v.iter()
                                .map(cigar_from_archived)
                                .collect::<Result<Vec<_>, _>>()
                        })
                        .transpose()
                })
                .collect::<Result<Vec<_>, _>>()?,
            gene_id: a.gene_id.as_ref().map(|s| s.as_str().to_string()),
            protein: a.protein.as_ref().map(|s| s.as_str().to_string()),
            // Plain `bool` in the archived form — no `.to_native()` needed.
            cds_start_incomplete: a.cds_start_incomplete,
        })
    }

    /// Owned cdot maps materialized directly from an archive (one pass).
    pub(super) struct CdotMaps {
        pub contig_index: FxHashMap<String, Vec<String>>,
        pub contig_alias_to_canonical: FxHashMap<String, String>,
        pub base_to_versioned: AccessionFallbackIndex,
        pub lrg_to_refseq: FxHashMap<String, String>,
        pub primary_build: Option<String>,
        pub alt_build_transcripts: FxHashMap<String, FxHashMap<String, CdotTranscript>>,
        pub unestablished_primary: FxHashSet<String>,
    }

    /// Materialize owned cdot maps from a validated archive in a single pass.
    /// Returns an error if any transcript carries an out-of-range enum tag.
    fn derived_maps_from_archived_inner(a: &ArchivedRkyvSnapshot) -> Result<CdotMaps, FerroError> {
        // Pre-size each runtime map to the archive's known entry count. The
        // `ArchivedHashMap` iterators do not report an exact `size_hint`, so a
        // plain `collect()` under-reserves and rehashes repeatedly while
        // rebuilding millions of entries; reserving up front removes that.
        let txs = |m: &rkyv::collections::swiss_table::ArchivedHashMap<
            rkyv::string::ArchivedString,
            ArchivedRkyvTx,
        >|
         -> Result<FxHashMap<String, CdotTranscript>, FerroError> {
            let mut out = FxHashMap::with_capacity_and_hasher(m.len(), Default::default());
            for (k, v) in m.iter() {
                out.insert(k.as_str().to_string(), tx_from_archived(v)?);
            }
            Ok(out)
        };
        let str_map = |m: &rkyv::collections::swiss_table::ArchivedHashMap<
            rkyv::string::ArchivedString,
            rkyv::string::ArchivedString,
        >|
         -> FxHashMap<String, String> {
            let mut out = FxHashMap::with_capacity_and_hasher(m.len(), Default::default());
            for (k, v) in m.iter() {
                out.insert(k.as_str().to_string(), v.as_str().to_string());
            }
            out
        };
        let mut contig_index =
            FxHashMap::with_capacity_and_hasher(a.contig_index.len(), Default::default());
        for (k, v) in a.contig_index.iter() {
            contig_index.insert(
                k.as_str().to_string(),
                v.iter().map(|s| s.as_str().to_string()).collect(),
            );
        }
        let mut alt_build_transcripts =
            FxHashMap::with_capacity_and_hasher(a.alt_build_transcripts.len(), Default::default());
        for (b, m) in a.alt_build_transcripts.iter() {
            alt_build_transcripts.insert(b.as_str().to_string(), txs(m)?);
        }
        Ok(CdotMaps {
            contig_index,
            contig_alias_to_canonical: str_map(&a.contig_alias_to_canonical),
            base_to_versioned: AccessionFallbackIndex::from_maps(
                str_map(&a.legacy_base_to_versioned),
                str_map(&a.par_y_base_to_versioned),
            ),
            lrg_to_refseq: str_map(&a.lrg_to_refseq),
            primary_build: a.primary_build.as_ref().map(|s| s.as_str().to_string()),
            alt_build_transcripts,
            unestablished_primary: a
                .unestablished_primary
                .iter()
                .map(|s| s.as_str().to_string())
                .collect(),
        })
    }

    /// A memory-mapped cdot archive that serves transcripts on demand (#974).
    ///
    /// The eager path (`maps_from_archived`) deep-copies every transcript into
    /// owned maps before the first lookup: measured at ~621 MB and ~207 ms for
    /// the production RefSeq GRCh38 archive, of which a typical CLI run touches
    /// a handful of records. This type keeps the mapping instead and
    /// materializes one transcript at a time, caching each in an append-only
    /// map so repeat lookups are free and the returned `&CdotTranscript` stays
    /// valid for the archive's lifetime.
    ///
    /// The cache is deliberately unbounded: it converges to the eager path's
    /// footprint in the worst case (a whole-corpus sweep), so this can never
    /// regress memory relative to the old behavior, and it avoids the
    /// borrow-invalidation that eviction would impose on the ~183 call sites
    /// that hold `&CdotTranscript`.
    pub(super) struct CdotArchive {
        /// Backing mapping. The archived root borrows from this, so the two are
        /// never stored together — see [`Self::root`].
        mmap: memmap2::Mmap,
        /// Transcripts materialized so far, keyed by accession. Append-only:
        /// entries are boxed (stable address) and never removed or mutated, so
        /// handing out `&CdotTranscript` that outlives the internal lock is
        /// sound. `elsa` encapsulates that reasoning.
        cache: elsa::sync::FrozenMap<String, Box<CdotTranscript>>,
        /// Accessions whose archived record failed tag validation. Prevents a
        /// corrupt record from being re-decoded (and re-warned) on every lookup.
        poisoned: std::sync::Mutex<std::collections::HashSet<String>>,
    }

    impl std::fmt::Debug for CdotArchive {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            f.debug_struct("CdotArchive")
                .field("bytes", &self.mmap.len())
                .finish_non_exhaustive()
        }
    }

    impl CdotArchive {
        /// Map `path` and accept it as a current, structurally valid archive.
        ///
        /// [`Self::validate`] runs rkyv's full checked whole-archive validation
        /// once here — every archived pointer and length across the buffer —
        /// which is what makes the unchecked re-access in [`Self::root`] sound.
        /// It rejects the failure modes that actually occur (truncation, schema
        /// drift, a stale format version) as well as a corrupt-but-plausible
        /// interior.
        ///
        /// What stays lazy is the per-record DESERIALIZE, not the validation:
        /// transcripts are decoded on first access rather than here, and
        /// per-transcript tag validation runs at that point, so a corrupt
        /// *record* is rejected at materialization rather than mis-read.
        pub(super) fn open(path: &std::path::Path) -> Result<Self, FerroError> {
            let file = std::fs::File::open(path).map_err(|e| FerroError::Io {
                msg: format!("Failed to open cdot rkyv file: {}", e),
            })?;
            // SAFETY: concurrent writers use `rename` (new inode) so an active
            // mapping is never invalidated by a parallel cache refresh; external
            // truncation of the file is not guarded against.
            let mmap = unsafe {
                memmap2::Mmap::map(&file).map_err(|e| FerroError::Io {
                    msg: format!("Failed to mmap cdot rkyv file: {}", e),
                })?
            };
            let archive = Self {
                mmap,
                cache: elsa::sync::FrozenMap::new(),
                poisoned: std::sync::Mutex::new(std::collections::HashSet::new()),
            };
            archive.validate()?;
            Ok(archive)
        }

        /// Reject an archive that is too small to hold a root, fails rkyv's
        /// structural validation, or carries a different `format_version`.
        ///
        /// This runs the FULL checked [`rkyv::access`] once — validating every
        /// archived pointer and length across the whole buffer — which is what
        /// makes the O(1) `access_unchecked` in [`Self::root`] (and the eager
        /// derived-map walk in `from_rkyv_file`) sound thereafter: a
        /// corrupt-but-plausible archive (right size, right version, garbage
        /// interior) is rejected here rather than driving an out-of-bounds read
        /// later. It is a one-time cost at open and touches the whole mapping, so
        /// it forgoes the "page in only what you look up" benefit of the lazy
        /// path — but it still avoids the ~621 MB eager DESERIALIZE (no
        /// allocation, just bounds checks), which was the larger win, and buys
        /// memory-safety against a corrupt cache in exchange.
        fn validate(&self) -> Result<(), FerroError> {
            // rkyv writes the root at the tail of the buffer; a file shorter
            // than the root record cannot be accessed at all.
            if self.mmap.len() < std::mem::size_of::<ArchivedRkyvSnapshot>() {
                return Err(FerroError::Io {
                    msg: format!(
                        "cdot rkyv archive is truncated ({} bytes); {}",
                        self.mmap.len(),
                        super::CDOT_CACHE_REBUILD_HINT
                    ),
                });
            }
            // Checked access validates the entire archive's structure; only after
            // it succeeds is the unchecked path in `root()` sound.
            let root = rkyv::access::<ArchivedRkyvSnapshot, rkyv::rancor::Error>(&self.mmap[..])
                .map_err(|e| FerroError::Io {
                    // An archive written by another cache format version
                    // usually fails here, before its version can be read.
                    msg: format!(
                        "cdot rkyv archive failed structural validation (corrupt, or written \
                         by another cache format version; expected schema \
                         {RKYV_FORMAT_VERSION}): {e}; {}",
                        super::CDOT_CACHE_REBUILD_HINT
                    ),
                })?;
            let version = root.format_version.to_native();
            if version != RKYV_FORMAT_VERSION {
                return Err(FerroError::Io {
                    msg: format!(
                        "cdot rkyv cache format version {} is not the current version {}; {}",
                        version,
                        RKYV_FORMAT_VERSION,
                        super::CDOT_CACHE_REBUILD_HINT
                    ),
                });
            }
            Ok(())
        }

        /// The archived root, re-derived per call.
        ///
        /// `access_unchecked` is an O(1) pointer computation at the buffer tail
        /// (measured at 0-42 ns), so re-deriving is cheaper than the
        /// self-referential machinery that storing the borrow would require.
        ///
        /// SAFETY: the buffer is a live mapping owned by `self` that outlives
        /// the returned borrow, and [`Self::validate`] has run the full checked
        /// `rkyv::access` over it, so the archive is structurally valid and this
        /// unchecked re-access cannot read out of bounds.
        pub(super) fn root(&self) -> &ArchivedRkyvSnapshot {
            unsafe { rkyv::access_unchecked::<ArchivedRkyvSnapshot>(&self.mmap[..]) }
        }

        /// Has `accession` been poisoned by a failed materialization?
        fn is_poisoned(&self, accession: &str) -> bool {
            self.poisoned
                .lock()
                .is_ok_and(|set| set.contains(accession))
        }

        /// A snapshot of the poisoned set, cloned under the lock so callers can
        /// filter a borrowed iterator without holding it.
        fn poisoned_snapshot(&self) -> std::collections::HashSet<String> {
            self.poisoned
                .lock()
                .map(|set| set.clone())
                .unwrap_or_default()
        }

        /// Is `accession` present, without materializing it?
        ///
        /// Excludes an accession that has been poisoned (its archived record
        /// failed tag validation on a prior [`Self::get`]), so presence stays
        /// consistent with the lookup: a poisoned accession reports absent here
        /// exactly as `get` returns `None`, rather than claiming a record the
        /// lookup then refuses to serve.
        pub(super) fn contains(&self, accession: &str) -> bool {
            !self.is_poisoned(accession) && self.root().transcripts.get(accession).is_some()
        }

        /// Number of transcripts in the primary build, excluding any poisoned
        /// records so the count matches what [`Self::accessions`] yields and
        /// what [`Self::get`] can actually serve. Poisoned accessions are always
        /// a subset of the archived transcripts, so the subtraction cannot
        /// under- or over-count.
        pub(super) fn len(&self) -> usize {
            self.root()
                .transcripts
                .len()
                .saturating_sub(self.poisoned.lock().map_or(0, |set| set.len()))
        }

        /// Every primary-build accession, borrowed from the archive, excluding
        /// poisoned records so presence and enumeration agree with the lookup.
        pub(super) fn accessions(&self) -> impl Iterator<Item = &str> {
            let poisoned = self.poisoned_snapshot();
            self.root()
                .transcripts
                .keys()
                .map(|k| k.as_str())
                .filter(move |k| !poisoned.contains(*k))
        }

        /// Fetch `accession`, materializing and caching it on first use.
        ///
        /// Returns `None` when absent, and also when the archived record fails
        /// tag validation — the accession is then poisoned so the failed decode
        /// is not retried on every subsequent lookup.
        pub(super) fn get(&self, accession: &str) -> Option<&CdotTranscript> {
            if let Some(hit) = self.cache.get(accession) {
                return Some(hit);
            }
            if self
                .poisoned
                .lock()
                .is_ok_and(|set| set.contains(accession))
            {
                return None;
            }
            let archived = self.root().transcripts.get(accession)?;
            match tx_from_archived(archived) {
                Ok(tx) => Some(self.cache.insert(accession.to_string(), Box::new(tx))),
                Err(e) => {
                    if let Ok(mut set) = self.poisoned.lock() {
                        // Warn once per accession, on the transition into the set.
                        if set.insert(accession.to_string()) {
                            log::warn!(
                                "cdot archive record for {} is invalid and was skipped: {}",
                                accession,
                                e
                            );
                        }
                    }
                    None
                }
            }
        }

        pub(super) fn get_with_key(&self, accession: &str) -> Option<(&str, &CdotTranscript)> {
            let (key, _) = self.root().transcripts.get_key_value(accession)?;
            Some((key.as_str(), self.get(accession)?))
        }

        /// Genomic extent `(min_exon_start, max_exon_end)` of `accession`, read
        /// straight from the archived exon table.
        ///
        /// This is what keeps the derived stab-query and genome-span indexes
        /// from defeating laziness: building them needs only each transcript's
        /// bounds, so they are folded from the archive without materializing
        /// (and permanently caching) every `CdotTranscript`.
        pub(super) fn exon_bounds(&self, accession: &str) -> Option<(u64, u64)> {
            let archived = self.root().transcripts.get(accession)?;
            bounds_of_archived(archived)
        }

        /// `(accession, min, max)` for every transcript that has exons.
        pub(super) fn iter_exon_bounds(&self) -> impl Iterator<Item = (&str, u64, u64)> {
            self.root()
                .transcripts
                .iter()
                .filter_map(|(k, v)| bounds_of_archived(v).map(|(lo, hi)| (k.as_str(), lo, hi)))
        }

        /// How many transcripts have been materialized so far. The laziness
        /// guarantee is only meaningful if it can be observed.
        #[cfg(test)]
        pub(super) fn materialized_len(&self) -> usize {
            self.cache.len()
        }

        /// Materialize every transcript, for the write paths that must observe
        /// the whole corpus (`to_rkyv_file`, `to_bincode_file`).
        pub(super) fn materialize_all(
            &self,
        ) -> Result<FxHashMap<String, CdotTranscript>, FerroError> {
            let root = self.root();
            let mut out =
                FxHashMap::with_capacity_and_hasher(root.transcripts.len(), Default::default());
            for (k, v) in root.transcripts.iter() {
                out.insert(k.as_str().to_string(), tx_from_archived(v)?);
            }
            Ok(out)
        }

        /// Decode every archived record WITHOUT caching it, skipping any record
        /// that fails tag validation (a warning per skipped accession, matching
        /// lazy [`Self::get`], which poisons-and-skips rather than failing the
        /// whole corpus like [`Self::materialize_all`]).
        ///
        /// For the merge paths, which move each decoded record straight into the
        /// destination map. Going through `get` there would cache the record into
        /// this archive's unbounded `cache` and then hand back a borrow to clone —
        /// holding the corpus twice at peak and deep-copying every record — for a
        /// cache that the merged-away source archive is about to drop.
        pub(super) fn materialize_lossy(
            &self,
        ) -> impl Iterator<Item = (String, CdotTranscript)> + '_ {
            self.root()
                .transcripts
                .iter()
                .filter_map(|(k, v)| match tx_from_archived(v) {
                    Ok(tx) => Some((k.as_str().to_string(), tx)),
                    Err(e) => {
                        log::warn!(
                            "cdot archive record for {} is invalid and was skipped: {}",
                            k.as_str(),
                            e
                        );
                        None
                    }
                })
        }
    }

    /// Exon-span bounds of an archived transcript, or `None` when it has no
    /// exons or the span is degenerate.
    fn bounds_of_archived(a: &ArchivedRkyvTx) -> Option<(u64, u64)> {
        let mut lo = u64::MAX;
        let mut hi = 0u64;
        for e in a.exons.iter() {
            lo = lo.min(e[0].to_native());
            hi = hi.max(e[1].to_native());
        }
        (hi > lo).then_some((lo, hi))
    }

    /// Build every owned map EXCEPT the primary transcripts, which the
    /// lazy path serves from the archive instead (#974).
    ///
    /// These derived maps are kept eager because they are cheap: measured at
    /// ~21 MB in total against ~621 MB for the transcripts they accompany. The
    /// simplicity of leaving them owned is worth 3% of the footprint.
    pub(super) fn derived_maps_from_archived(
        a: &ArchivedRkyvSnapshot,
    ) -> Result<CdotMaps, FerroError> {
        derived_maps_from_archived_inner(a)
    }

    /// Build the rkyv snapshot mirror from a populated mapper (serialize side).
    /// Fallible because an archive-backed mapper must materialize its corpus
    /// here, which can surface a corrupt archived record (#974).
    pub(super) fn snapshot_from_mapper(m: &CdotMapper) -> Result<RkyvSnapshot, FerroError> {
        let map = |src: &FxHashMap<String, CdotTranscript>| -> HashMap<String, RkyvTx> {
            src.iter()
                .map(|(k, v)| (k.clone(), tx_to_rkyv(v)))
                .collect()
        };
        let all_transcripts = m.all_primary_transcripts()?;
        Ok(RkyvSnapshot {
            format_version: RKYV_FORMAT_VERSION,
            transcripts: map(&all_transcripts),
            // Re-collect the runtime `FxHashMap`s into plain `HashMap`s so the
            // archived (on-disk) layout is unchanged by the runtime hasher swap.
            contig_index: m
                .contig_index
                .iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect(),
            contig_alias_to_canonical: m
                .contig_alias_to_canonical
                .iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect(),
            legacy_base_to_versioned: m
                .base_to_versioned
                .legacy()
                .iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect(),
            par_y_base_to_versioned: m
                .base_to_versioned
                .par_y()
                .iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect(),
            lrg_to_refseq: m
                .lrg_to_refseq
                .iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect(),
            primary_build: m.primary_build.clone(),
            alt_build_transcripts: m
                .alt_build_transcripts
                .iter()
                .map(|(b, txs)| (b.clone(), map(txs)))
                .collect(),
            unestablished_primary: {
                let mut accessions: Vec<String> = m.unestablished_primary.iter().cloned().collect();
                accessions.sort_unstable();
                accessions
            },
        })
    }

    /// Serialize a current-version archive carrying a single transcript whose
    /// `strand` / `cigar op` bytes are forced to the given (possibly invalid)
    /// raw tags. Lets tests exercise the archive-tag rejection path without
    /// going through `strand_to_i8` / `cigar_to_rkyv`, whose construction can
    /// only ever produce valid tags. The archive passes structural and version
    /// validation, so any rejection comes purely from tag checking.
    #[cfg(test)]
    pub(super) fn archive_bytes_with_tags(strand: i8, cigar_op: u8) -> Vec<u8> {
        let tx = RkyvTx {
            gene_name: None,
            contig: "NC_000017.11".to_string(),
            strand,
            exons: vec![[50184096, 50184169, 0, 73]],
            cds_start: Some(10),
            cds_end: Some(60),
            exon_cigars: vec![Some(vec![RkyvCigar {
                op: cigar_op,
                len: 73,
            }])],
            gene_id: None,
            protein: None,
            cds_start_incomplete: false,
        };
        let mut transcripts = HashMap::new();
        transcripts.insert("NM_000088.3".to_string(), tx);
        let snapshot = RkyvSnapshot {
            format_version: RKYV_FORMAT_VERSION,
            transcripts,
            contig_index: HashMap::new(),
            contig_alias_to_canonical: HashMap::new(),
            legacy_base_to_versioned: HashMap::new(),
            par_y_base_to_versioned: HashMap::new(),
            lrg_to_refseq: HashMap::new(),
            primary_build: None,
            alt_build_transcripts: HashMap::new(),
            unestablished_primary: Vec::new(),
        };
        rkyv::to_bytes::<rkyv::rancor::Error>(&snapshot)
            .expect("serialize test archive")
            .to_vec()
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        use crate::reference::Strand as DomainStrand;

        /// #972 round-trip: `cds_start_incomplete = true` must survive
        /// `tx_to_rkyv` -> (serialize/archive) -> `tx_from_archived`. Without
        /// this the field is silently dropped by the rkyv cache and every
        /// transcript rehydrates as "complete" regardless of the source JSON.
        #[test]
        fn cds_start_incomplete_round_trips_through_rkyv() {
            let cdot_tx = CdotTranscript {
                gene_name: Some("TEST".to_string()),
                contig: "NC_000001.11".to_string(),
                strand: DomainStrand::Plus,
                exons: vec![[1, 100, 0, 99]],
                cds_start: Some(0),
                cds_end: Some(99),
                exon_cigars: vec![None],
                gene_id: None,
                protein: None,
                cds_start_incomplete: true,
            };

            let rkyv_tx = tx_to_rkyv(&cdot_tx);
            let bytes = rkyv::to_bytes::<rkyv::rancor::Error>(&rkyv_tx).expect("serialize RkyvTx");
            let archived = rkyv::access::<ArchivedRkyvTx, rkyv::rancor::Error>(&bytes)
                .expect("access archived RkyvTx");

            let round_tripped = tx_from_archived(archived).expect("deserialize RkyvTx");
            assert!(round_tripped.cds_start_incomplete);
        }

        /// The v4 snapshot layout, before `unestablished_primary` (#2303).
        #[derive(Archive, Serialize)]
        struct RkyvSnapshotV4 {
            format_version: u32,
            transcripts: HashMap<String, RkyvTx>,
            contig_index: HashMap<String, Vec<String>>,
            contig_alias_to_canonical: HashMap<String, String>,
            base_to_versioned: HashMap<String, String>,
            lrg_to_refseq: HashMap<String, String>,
            primary_build: Option<String>,
            alt_build_transcripts: HashMap<String, HashMap<String, RkyvTx>>,
        }

        /// A cache in the previous layout, or stamped with another version, is
        /// refused with a message that says how to rebuild it.
        #[test]
        fn an_archive_from_another_format_version_asks_for_a_rebuild() {
            let temp = tempfile::TempDir::new().unwrap();
            let v4 = RkyvSnapshotV4 {
                format_version: RKYV_FORMAT_VERSION - 1,
                transcripts: HashMap::new(),
                contig_index: HashMap::new(),
                contig_alias_to_canonical: HashMap::new(),
                base_to_versioned: HashMap::new(),
                lrg_to_refseq: HashMap::new(),
                primary_build: Some("GRCh38".to_string()),
                alt_build_transcripts: HashMap::new(),
            };
            let old_layout = temp.path().join("v4.rkyv");
            std::fs::write(
                &old_layout,
                rkyv::to_bytes::<rkyv::rancor::Error>(&v4).unwrap(),
            )
            .unwrap();

            let mut current_layout = snapshot_from_mapper(&CdotMapper::new()).unwrap();
            current_layout.format_version = RKYV_FORMAT_VERSION + 1;
            let other_version = temp.path().join("other-version.rkyv");
            std::fs::write(
                &other_version,
                rkyv::to_bytes::<rkyv::rancor::Error>(&current_layout).unwrap(),
            )
            .unwrap();

            for path in [old_layout, other_version] {
                let error = CdotMapper::from_rkyv_file(&path)
                    .expect_err("another format version must be refused")
                    .to_string();
                assert!(
                    error.contains(super::super::CDOT_CACHE_REBUILD_HINT),
                    "{}: {error}",
                    path.display()
                );
            }
        }
    }
}

/// How to recover from a cdot cache this build cannot read (another format
/// version, truncated or corrupt).
const CDOT_CACHE_REBUILD_HINT: &str =
    "rebuild it with `ferro prepare`, or delete it so it is regenerated from the cdot JSON";

/// Magic bytes prefixing a cdot bincode cache file, followed by a `u32`
/// schema version. The version MUST be bumped whenever the serialized layout
/// of [`CdotMapperSnapshot`] changes (a field added/removed/reordered, or a
/// nested type's layout changes), so a cache written by an older build is
/// detected as stale and refreshed rather than silently mis-deserialized.
///
/// Without this guard a layout change makes `bincode` read past the end of the
/// file (`failed to fill whole buffer`) only *after* a partial read, and the
/// loader falls back to parsing the multi-hundred-MB JSON on every run — ~10x
/// slower — with no indication anything is wrong.
const CDOT_BINCODE_MAGIC: [u8; 4] = *b"FCDT";
// v2 (#742): exon coordinates now stored in the HGVS convention (genome
// 1-based, tx 0-based half-open); a v1 cache holds the old raw cdot convention.
// v3 (#972): `CdotTranscriptSnapshot` gained `cds_start_incomplete`; a v2
// cache has no such field and bincode's positional layout would otherwise
// misread the following bytes.
// v4 (#1619): `cds_start`/`cds_end` are now FLAT transcript offsets, mapped out
// of cdot's gap-collapsed `start_codon`/`stop_codon` space. The layout is
// unchanged, so a v3 cache reads back cleanly and would serve the 58 gapped
// GRCh38 builds a CDS short by the enclosed gap. This bump must move with
// `RKYV_FORMAT_VERSION`, not after it: a *fresh* v3 bincode cache is loaded in
// preference to the JSON and then PROMOTED to an rkyv archive, so leaving it at
// 3 would launder the stale values into a current-version rkyv file.
// v5 (#2303): `CdotMapperSnapshot` gained `unestablished_primary` as a trailing
// field. Moves with `RKYV_FORMAT_VERSION` for the same promotion reason.
// v6 (#2352): store separate recognized-PAR-Y and legacy fallback buckets, not
// a shared base, in both formats.
// v7: both of the above; see `RKYV_FORMAT_VERSION`.
const CDOT_BINCODE_VERSION: u32 = 7;

/// Parse the numeric version, including before a recognized PAR-Y tag.
/// Other IDs retain the legacy first-dot numeric-version rule. Used to rank
/// versions when resolving a base accession to a specific one.
fn accession_version(accession: &str) -> Option<u32> {
    if let Some((_, version)) = ensembl_par_y_base_version(accession) {
        return version;
    }
    accession
        .split('.')
        .nth(1)
        .and_then(|v| v.parse::<u32>().ok())
}

/// Match only version-bearing siblings for the alternate-build fallback.
/// Ordinary/opaque IDs retain its legacy prefix-plus-dot rule; recognized PAR-Y
/// IDs use the discriminator-aware base and an independent numeric version.
fn versioned_base_matches(accession: &str, identity: AccessionIdentity<'_>) -> bool {
    if let Some((key_base, version)) = ensembl_par_y_base_version(accession) {
        return key_base == identity && version.is_some();
    }
    let AccessionIdentity::Legacy(base) = identity else {
        return false;
    };
    accession.starts_with(base) && accession[base.len()..].starts_with('.')
}

/// Prefer higher numeric versions. Equal versions are ordered by key so the
/// choice never depends on map order: recognized PAR-Y references use the
/// primary index's raw-key tie-break (the greater key), and other IDs prefer
/// the shortest key (the canonical spelling, `.1` over `.01`).
fn prefer_alternate_version(
    candidate: (u32, &str),
    current: (u32, &str),
    identity: AccessionIdentity<'_>,
) -> bool {
    if candidate.0 != current.0 {
        return candidate.0 > current.0;
    }
    match identity {
        AccessionIdentity::EnsemblParY(_) => candidate.1 > current.1,
        AccessionIdentity::Legacy(_) => {
            (candidate.1.len(), candidate.1) < (current.1.len(), current.1)
        }
    }
}

/// cdot transcript alignment data (normalized internal representation).
///
/// # Coordinate Systems
/// - Genomic: HGVS-value-based half-open `[start, end)` (see module-level docs)
/// - Transcript (tx_start/tx_end in exons): 0-based half-open `[start, end)`
/// - CDS: 0-based half-open `[start, end)` in transcript space
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CdotTranscript {
    /// Gene name/symbol (e.g., "BRCA1").
    #[serde(default)]
    pub gene_name: Option<String>,

    /// Genomic contig/chromosome (e.g., "NC_000017.11").
    #[serde(alias = "contig", alias = "chr")]
    pub contig: String,

    /// Strand (+ or -).
    #[serde(deserialize_with = "deserialize_strand")]
    pub strand: Strand,

    /// Exon alignments: [genome_start(HGVS-val), genome_end(HGVS-val excl), tx_start(0-based), tx_end(0-based excl)].
    pub exons: Vec<[u64; 4]>,

    /// Start of CDS in transcript coordinates (0-based, inclusive).
    #[serde(default)]
    pub cds_start: Option<u64>,

    /// End of CDS in transcript coordinates (0-based, exclusive).
    #[serde(default)]
    pub cds_end: Option<u64>,

    /// Per-exon CIGAR alignment data from cdot gap info (GFF3 Gap format).
    /// Indexed in the same order as `exons` (sorted by tx position).
    #[serde(skip)]
    pub exon_cigars: Vec<Option<Vec<CigarOp>>>,

    /// Gene ID (e.g., "HGNC:1100").
    #[serde(default)]
    pub gene_id: Option<String>,

    /// Protein accession (e.g., "NP_000079.2").
    #[serde(default)]
    pub protein: Option<String>,

    /// True when the transcript's 5′ CDS is annotated incomplete (Ensembl
    /// `cds_start_NF`): the ATG start codon is not present, so `c.1`/`p.1` are
    /// undefined and the coding axis must not be described (HGVS #972).
    #[serde(default)]
    pub cds_start_incomplete: bool,
}

/// Raw cdot transcript entry as it appears in the JSON file.
/// The real cdot format nests genome-specific data under genome_builds.
#[derive(Debug, Clone, Deserialize)]
#[allow(dead_code)] // Fields used for serde deserialization
struct RawCdotTranscript {
    #[serde(default)]
    gene_name: Option<String>,
    #[serde(default)]
    gene_version: Option<String>,
    #[serde(default)]
    biotype: Option<Vec<String>>,
    /// Protein accession for the transcript's CDS (e.g. `NP_000068.1`). cdot
    /// records this per-transcript; plumbing it through lets the projector
    /// emit the correct `p.` accession. When it is absent the projector falls
    /// back to the transcript id itself, never the (frequently wrong) `NM_*` →
    /// `NP_*` number-preserving inference, which was removed in #808 because
    /// RefSeq does not guarantee the NM and NP numbers match.
    #[serde(default)]
    protein: Option<String>,
    #[serde(default)]
    genome_builds: Option<HashMap<String, RawGenomeBuild>>,
    /// CDS start in transcript coordinates (0-indexed)
    #[serde(default)]
    start_codon: Option<u64>,
    /// CDS end in transcript coordinates (0-indexed, exclusive)
    #[serde(default)]
    stop_codon: Option<u64>,
    // Flat format fields (for backwards compatibility)
    #[serde(default)]
    contig: Option<String>,
    #[serde(default)]
    strand: Option<String>,
    #[serde(default)]
    exons: Option<Vec<Vec<serde_json::Value>>>,
    #[serde(default)]
    cds_start: Option<u64>,
    #[serde(default)]
    cds_end: Option<u64>,
    /// Genome build a flat row's `contig` and `exons` are on (e.g. `"GRCh37"`).
    /// A flat row that names its build is placed on that build; one that does
    /// not is loaded under the loader's build but recorded as having no
    /// established build ([`CdotMapper::unestablished_primary`]), since that
    /// build is a default, not evidence about the row.
    #[serde(default, deserialize_with = "deserialize_genome_build")]
    genome_build: Option<String>,
}

/// Read a flat row's `genome_build`, spelled as the service and cdot spell
/// builds (`GRCh37`, `GRCh38`). `hg19`/`hg38` and other capitalizations are
/// accepted for those two. Any other label is kept as written and warned
/// about: the row then belongs to that build only, which no GRCh37/GRCh38
/// request reaches, so it is refused rather than placed on a guessed build.
fn deserialize_genome_build<'de, D>(deserializer: D) -> Result<Option<String>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    let label = Option::<String>::deserialize(deserializer)?;
    Ok(
        label.map(|label| match label.to_ascii_lowercase().as_str() {
            "grch37" | "hg19" => "GRCh37".to_string(),
            "grch38" | "hg38" => "GRCh38".to_string(),
            _ => {
                log::warn!("cdot flat row names unrecognized genome_build {label:?}");
                label
            }
        }),
    )
}

/// Genome build specific data in cdot format.
#[derive(Debug, Clone, Deserialize)]
struct RawGenomeBuild {
    contig: String,
    #[serde(default)]
    strand: Option<String>,
    /// Exons in cdot format: [genomic_start, genomic_end, exon_num, tx_start, tx_end, gap_info]
    exons: Vec<Vec<serde_json::Value>>,
    /// CDS start in raw cdot genomic coordinates (0-based, inclusive — same space
    /// as the raw exon `alt_start`). The genomic-CDS fallback in `from_genome_build`
    /// must `+ 1` this to match the 1-based exon table before mapping it to tx.
    #[serde(default)]
    cds_start: Option<u64>,
    /// CDS end in raw cdot genomic coordinates (0-based, **exclusive** — same
    /// space as the raw exon `alt_end`).
    ///
    /// A 0-based exclusive end and a 1-based inclusive one are the same number,
    /// so this value already *is* the 1-based coordinate of the last coding
    /// base. The genomic-CDS fallback in `from_genome_build` therefore maps it
    /// as-is — unlike `cds_start`, it takes no `+ 1`. That asymmetry is the
    /// whole content of this comment; see the fallback for the measurement that
    /// settles it.
    #[serde(default)]
    cds_end: Option<u64>,
    /// GENCODE/Ensembl completeness + status tags (e.g. `cds_start_NF`,
    /// `mRNA_start_NF`, `MANE_Select`), comma-joined in cdot. Absent for RefSeq.
    #[serde(default)]
    tag: Option<String>,
}

impl RawCdotTranscript {
    /// Convert raw transcript to internal format for a specific genome build.
    ///
    /// `codon_space` is the numbering the source cdot release states
    /// `start_codon`/`stop_codon` in, from the file's `cdot_version`.
    fn to_transcript(
        &self,
        genome_build: &str,
        codon_space: CodonBoundSpace,
    ) -> Option<CdotTranscript> {
        // Try genome_builds first (real cdot format)
        if let Some(builds) = &self.genome_builds {
            if let Some(build) = builds.get(genome_build) {
                return self.from_genome_build(build, codon_space);
            }
        }

        // Fall back to flat format, but only on the build a flat row names, if
        // it names one.
        if self
            .genome_build
            .as_deref()
            .is_some_and(|named| named != genome_build)
        {
            return None;
        }
        self.from_flat_format()
    }

    /// Whether [`Self::to_transcript`] for `genome_build` reads a flat row that
    /// does not name its build.
    fn is_flat_without_build(&self, genome_build: &str) -> bool {
        self.genome_build.is_none()
            && !self
                .genome_builds
                .as_ref()
                .is_some_and(|builds| builds.contains_key(genome_build))
    }

    /// Convert from nested genome_builds format.
    #[allow(clippy::wrong_self_convention)]
    fn from_genome_build(
        &self,
        build: &RawGenomeBuild,
        codon_space: CodonBoundSpace,
    ) -> Option<CdotTranscript> {
        let strand = parse_strand(build.strand.as_deref().unwrap_or("+"))?;

        // Ensembl marks a transcript whose 5′ CDS lacks a confirmed ATG start
        // (no start codon in the annotation) with the `cds_start_NF` tag,
        // comma-joined alongside other status tags (e.g. `mRNA_start_NF`,
        // `MANE_Select`). Detection is tag-only — never key off `start_codon
        // == 0`/`None`, which also holds for legitimately-complete transcripts
        // (e.g. MANE Select) and would false-positive (#972).
        let cds_start_incomplete = build
            .tag
            .as_deref()
            .is_some_and(crate::reference::transcript::tags_mark_cds_start_nf);

        // Parse exons: [genomic_start, genomic_end, exon_num, tx_start, tx_end, gap_info]
        //
        // A row that cannot yield all four placement coordinates — because it is
        // truncated (fewer than the five leading fields) or carries a non-numeric
        // value where a coordinate belongs — is *malformed input*, and the whole
        // transcript is refused rather than the row silently dropped. Dropping it
        // (the prior `filter_map` behaviour) removes an exon from the table, which
        // opens a gap and displaces the derived CDS bounds *forward* — a
        // well-formed, in-bounds-looking, silently-wrong coordinate — instead of
        // surfacing the corruption (#1924; the drop was documented at
        // `reference/validate.rs`). Refusal is checkable; a displaced coordinate
        // is not. Every one of the 12,207,712 exon rows across 1,254,949
        // builds — the three shipped cdot-0.2.32 files (RefSeq and Ensembl
        // GRCh38, plus GRCh37) — carries all six fields, so a shorter or
        // non-numeric row is malformed input, not a supported shape.
        //
        // The `gap_info` field (index 5) is deliberately *not* required: a valid
        // exon may legitimately omit it (no CIGAR), and a malformed CIGAR string
        // in a present sixth field is handled locally (warn + no CIGAR) rather
        // than refusing the transcript.
        let mut exon_pairs: Vec<([u64; 4], Option<Vec<CigarOp>>)> =
            Vec::with_capacity(build.exons.len());
        for e in &build.exons {
            // cdot stores genomic bounds 0-based half-open (`alt_start`
            // 0-based inclusive, `alt_end` 0-based exclusive) and cDNA
            // bounds 1-based **inclusive** (`cds_start_i`/`cds_end_i`).
            // `Exon` + every mapping primitive (and the fixtures) use the
            // *HGVS* convention: genome 1-based (`genome_start` inclusive,
            // `genome_end` exclusive) and tx 0-based half-open. Convert
            // here so the in-memory layout matches that contract — leaving
            // it raw made the two off-by-ones cancel only for exon-interior
            // positions, mis-mapping the last cDNA base of each exon and
            // dropping the first base of the next (#742).
            let coords = (
                e.first().and_then(serde_json::Value::as_u64),
                e.get(1).and_then(serde_json::Value::as_u64),
                e.get(3).and_then(serde_json::Value::as_u64),
                e.get(4).and_then(serde_json::Value::as_u64),
            );
            let (
                Some(genome_start_0based),
                Some(genome_end_0based),
                Some(tx_start_1based),
                Some(tx_end),
            ) = coords
            else {
                log::warn!(
                    "Refusing malformed transcript (gene {:?}, contig {}): cdot exon \
                     row {:?} lacks the required genomic/transcript coordinates",
                    self.gene_name,
                    build.contig,
                    e
                );
                return None;
            };
            let exon = [
                genome_start_0based + 1, // genome_start: 0-based incl → 1-based incl
                genome_end_0based + 1,   // genome_end: 0-based excl → 1-based excl
                tx_start_1based.saturating_sub(1), // tx_start: 1-based incl → 0-based incl
                tx_end,                  // tx_end: 1-based incl → 0-based excl (same value)
            ];
            // Parse CIGAR gap info from index 5 if present
            let cigar =
                e.get(5)
                    .and_then(serde_json::Value::as_str)
                    .and_then(|s| match parse_cigar(s) {
                        Ok(ops) => Some(ops),
                        Err(err) => {
                            log::warn!("Malformed CIGAR string '{}': {}", s, err);
                            None
                        }
                    });
            exon_pairs.push((exon, cigar));
        }

        // Sort exons by transcript position, keeping CIGARs in sync
        exon_pairs.sort_by_key(|(e, _)| e[2]);
        let (exons, exon_cigars): (Vec<[u64; 4]>, Vec<Option<Vec<CigarOp>>>) =
            exon_pairs.into_iter().unzip();

        // Use transcript-level CDS coordinates (start_codon/stop_codon) if available
        // These are 0-indexed and more reliable than converting from genomic coords
        let (cds_start, cds_end) = if self.start_codon.is_some() || self.stop_codon.is_some() {
            // #1619: a cdot record carries TWO transcript coordinate spaces and
            // labels neither. The exon table's `tx_start`/`tx_end` are absolute
            // offsets into the transcript *sequence* (so a base unaligned to the
            // genome still occupies a position), while `start_codon`/`stop_codon`
            // are offsets into the gap-COLLAPSED transcript — exon bases only.
            // The two agree for the 474,760 GRCh38 builds whose exon table is
            // contiguous and disagree for the 58 that are not, where taking the
            // codon bounds verbatim serves a CDS short by the enclosed gap.
            //
            // Measured over those 58 (50 have both a CDS and a sequence on the
            // prepared reference): reading `start_codon`/`stop_codon` as
            // collapsed offsets yields a valid ORF 50/50 and reading them as flat
            // offsets 0/50. `NM_033517.1` is the worked case — cdot says 5157,
            // RefSeq annotates `CDS 1..5196` and `NP_277052.1` is 1731 aa.
            //
            // Everything downstream — `cds_to_tx`, `tx_to_cds`, the exon walk in
            // `TranscriptMetadata` — indexes the flat sequence, so map into that
            // space here and let the rest of the crate keep one space. Note the
            // end is mapped through its LAST CODING BASE rather than directly:
            // a CDS flush with an exon boundary must not absorb the gap that
            // follows it, which is what "add every preceding gap" would do.
            //
            // The collapsed numbering is a property of the cdot RELEASE, not of
            // the record: upstream fixed it in `data_v0.2.34` (SACGF/cdot#123),
            // whose codon bounds are already flat. So the mapping runs only for
            // a release known to predate that fix — applying it to a fixed
            // release adds the gap twice (#1887) — and the record cannot settle
            // it itself, since both readings fall inside its exon-covered length.
            let mapped = (
                self.start_codon
                    .map(|start| collapsed_to_flat_tx_pos(&exons, start)),
                self.stop_codon.map(|stop| match stop.checked_sub(1) {
                    Some(last) => collapsed_to_flat_tx_pos(&exons, last).saturating_add(1),
                    // An empty CDS carries no last coding base to map.
                    None => 0,
                }),
            );
            let verbatim = (self.start_codon, self.stop_codon);
            match codon_space {
                CodonBoundSpace::GapCollapsed => mapped,
                CodonBoundSpace::Flat => verbatim,
                // With no release to go by, use the bounds only where both
                // readings agree — every contiguous exon table, and a gapped one
                // whose CDS does not straddle a hole. Otherwise decline the CDS
                // rather than guess which space the numbers are in.
                CodonBoundSpace::Unknown if mapped == verbatim => verbatim,
                CodonBoundSpace::Unknown => {
                    log::warn!(
                        "Declining the CDS of a gapped transcript (gene {:?}, contig {}): \
                         its cdot release is unknown, so start_codon/stop_codon {:?} could \
                         be gap-collapsed or flat (SACGF/cdot#123)",
                        self.gene_name,
                        build.contig,
                        verbatim
                    );
                    (None, None)
                }
            }
        } else {
            // Fall back to converting genomic CDS coordinates to transcript coordinates
            match (build.cds_start, build.cds_end) {
                (Some(g_start), Some(g_end)) => {
                    // `build.cds_start`/`cds_end` are raw cdot genomic bounds,
                    // 0-based half-open, in the same space as the raw exon
                    // `alt_start`/`alt_end`. `exons` was converted to the HGVS
                    // 1-based convention above (`e[0] + 1` / `e[1] + 1`), so both
                    // endpoints must be restated 1-based before being scanned
                    // against that table (#742).
                    //
                    // `genomic_to_tx_pos` maps a genomic *position*, never a
                    // half-open bound, so each endpoint must name a base that is
                    // actually coding. Only ONE of the two takes a `+ 1`:
                    //
                    //   - first coding base, 1-based = `g_start + 1`
                    //     (0-based inclusive -> 1-based inclusive), and
                    //   - last coding base, 1-based = `g_end`
                    //     (0-based exclusive and 1-based inclusive are the same
                    //     number, so the restatement is the identity).
                    //
                    // Mapping `g_end + 1` walks one base past the CDS, and the
                    // `+ 1` below then makes the served CDS one base too long on
                    // every transcript — on the plus strand `cds_end` lands a base
                    // past the stop codon, on the minus strand `cds_start` lands a
                    // base before the ATG. Measured over cdot-0.2.32 GRCh38 by
                    // replaying this arithmetic over every build: with `g_end + 1`
                    // the mapped CDS length is not a whole number of codons for
                    // 354,187 of 355,590 RefSeq coding builds and 253,433 of
                    // 266,774 Ensembl ones; with `g_end` it is whole for 355,450
                    // and agrees with the record's own `start_codon`/`stop_codon`
                    // for all 266,774 Ensembl builds.
                    //
                    // Read the RefSeq denominator precisely, because two nearby
                    // ones differ by exactly one and both are correct for their
                    // own population: **355,591** GRCh38 builds carry a genomic
                    // CDS (both `cds_start` and `cds_end`), and **355,590** of
                    // those belong to a record that also carries both codon
                    // fields — which is the population the comparison column
                    // above is over. The single difference is `NM_001077693.2`,
                    // the one GRCh38 record carrying `stop_codon` but no
                    // `start_codon`. (Ensembl GRCh38 has no such record, which is
                    // why its 266,774 is the same number in both readings.)
                    let tx_cds_start = genomic_to_tx_pos(&exons, g_start + 1, strand);
                    let tx_cds_end = genomic_to_tx_pos(&exons, g_end, strand);

                    match (tx_cds_start, tx_cds_end) {
                        (Some(s), Some(e)) => {
                            // Both endpoints now name a coding base. Which is the
                            // last one in transcript order depends on the strand,
                            // so order them and make the upper bound exclusive.
                            // Use saturating_add to prevent overflow at u64::MAX
                            let (start, end) = if s < e {
                                (s, e.saturating_add(1))
                            } else {
                                (e, s.saturating_add(1))
                            };
                            (Some(start), Some(end))
                        }
                        _ => (None, None),
                    }
                }
                _ => (None, None),
            }
        };

        Some(CdotTranscript {
            gene_name: self.gene_name.clone(),
            contig: build.contig.clone(),
            strand,
            exons,
            exon_cigars,
            cds_start,
            cds_end,
            gene_id: None,
            protein: self.protein.clone(),
            cds_start_incomplete,
        })
    }

    /// Convert from flat format (for backwards compatibility).
    #[allow(clippy::wrong_self_convention)]
    fn from_flat_format(&self) -> Option<CdotTranscript> {
        let contig = self.contig.as_ref()?.clone();
        let strand = parse_strand(self.strand.as_deref().unwrap_or("+"))?;

        let exons: Vec<[u64; 4]> = self
            .exons
            .as_ref()?
            .iter()
            .filter_map(|e| {
                if e.len() >= 4 {
                    Some([
                        e[0].as_u64()?,
                        e[1].as_u64()?,
                        e[2].as_u64()?,
                        e[3].as_u64()?,
                    ])
                } else {
                    None
                }
            })
            .collect();

        Some(CdotTranscript {
            gene_name: self.gene_name.clone(),
            contig,
            strand,
            exon_cigars: Vec::new(),
            exons,
            cds_start: self.cds_start,
            cds_end: self.cds_end,
            gene_id: None,
            protein: self.protein.clone(),
            // Flat test format predates this field; Task 2 covers real ingestion.
            cds_start_incomplete: false,
        })
    }
}

/// Parse strand string to Strand enum.
fn parse_strand(s: &str) -> Option<Strand> {
    match s {
        "+" | "1" | "plus" => Some(Strand::Plus),
        "-" | "-1" | "minus" => Some(Strand::Minus),
        _ => None,
    }
}

/// The transcript numbering a cdot release states `start_codon`/`stop_codon` in.
///
/// Releases before `data_v0.2.34` computed both by accumulating exon lengths, so
/// on a transcript whose exon table has a hole they count exon bases only
/// (gap-collapsed). `data_v0.2.34` fixed the generator to emit whole-transcript
/// (flat) offsets (SACGF/cdot#123). The two agree on every contiguous exon table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CodonBoundSpace {
    /// A release before the upstream fix: map the bounds into flat space.
    GapCollapsed,
    /// `data_v0.2.34` or later: the bounds are already flat.
    Flat,
    /// No `cdot_version`, or one that does not parse as a release number.
    Unknown,
}

/// The first cdot data release whose codon bounds are whole-transcript offsets.
const FIRST_FLAT_CODON_CDOT_RELEASE: (u64, u64, u64) = (0, 2, 34);

impl CodonBoundSpace {
    /// Classify a cdot file by its top-level `cdot_version` (e.g. `"0.2.32"`;
    /// the `data_v`/`v` release-tag prefixes are accepted too).
    fn of_cdot_version(cdot_version: Option<&str>) -> Self {
        let Some(version) = cdot_version.map(str::trim) else {
            return Self::Unknown;
        };
        let number = version
            .strip_prefix("data_v")
            .or_else(|| version.strip_prefix('v'))
            .unwrap_or(version);
        let parts: Vec<Option<u64>> = number.split('.').map(|p| p.parse().ok()).collect();
        match parts.as_slice() {
            [Some(major), Some(minor), Some(patch)] => {
                if (*major, *minor, *patch) < FIRST_FLAT_CODON_CDOT_RELEASE {
                    Self::GapCollapsed
                } else {
                    Self::Flat
                }
            }
            _ => Self::Unknown,
        }
    }
}

/// Map a 0-based **inclusive** offset in the gap-collapsed transcript onto the
/// flat transcript sequence (#1619).
///
/// The gap-collapsed transcript is the concatenation of the exons' transcript
/// spans, so it omits any base the exon table does not cover — the holes cdot
/// leaves when part of a transcript does not align to the genome. The flat
/// transcript is the sequence as the FASTA serves it, holes included. cdot
/// releases before `data_v0.2.34` state `start_codon`/`stop_codon` in the former
/// (see [`CodonBoundSpace`]) and every consumer in this crate indexes the latter.
///
/// # Arguments
/// * `exons` - exons in the in-memory layout `[genome_start, genome_end,
///   tx_start (0-based inclusive), tx_end (0-based exclusive)]`, sorted by
///   `tx_start`.
/// * `collapsed` - a 0-based inclusive offset into the gap-collapsed transcript.
///
/// # Returns
/// The corresponding 0-based inclusive offset into the flat transcript. This is
/// the identity whenever the exon table is contiguous and starts at 0, which is
/// every build but the 58 gapped GRCh38 ones. An offset past the end of the
/// collapsed transcript (and an empty exon table) degrades gracefully rather
/// than declining: the overshoot is carried past the final exon, since a CDS
/// bound that outruns its own exon table is annotation ferro reports on
/// elsewhere, not something to silently drop here.
fn collapsed_to_flat_tx_pos(exons: &[[u64; 4]], collapsed: u64) -> u64 {
    let mut exon_bases_seen: u64 = 0;
    for exon in exons {
        let (tx_start, tx_end) = (exon[2], exon[3]);
        let span = tx_end.saturating_sub(tx_start);
        if collapsed < exon_bases_seen.saturating_add(span) {
            return tx_start.saturating_add(collapsed - exon_bases_seen);
        }
        exon_bases_seen = exon_bases_seen.saturating_add(span);
    }
    match exons.last() {
        Some(last) => last[3].saturating_add(collapsed - exon_bases_seen),
        None => collapsed,
    }
}

/// Convert genomic position to transcript position using exon data.
fn genomic_to_tx_pos(exons: &[[u64; 4]], genomic_pos: u64, strand: Strand) -> Option<u64> {
    for e in exons {
        let (g_start, g_end, tx_start, _tx_end) = (e[0], e[1], e[2], e[3]);
        if genomic_pos >= g_start && genomic_pos < g_end {
            let offset = match strand {
                Strand::Plus => genomic_pos - g_start,
                Strand::Minus => g_end - 1 - genomic_pos,
                Strand::Unknown => return None,
            };
            return Some(tx_start + offset);
        }
    }
    // Position not in an exon - find closest exon boundary
    // This handles CDS boundaries that might be at intron edges
    for e in exons {
        let (g_start, g_end, tx_start, tx_end) = (e[0], e[1], e[2], e[3]);
        if genomic_pos == g_end {
            return Some(tx_end);
        }
        if genomic_pos == g_start.saturating_sub(1) {
            return Some(tx_start.saturating_sub(1));
        }
    }
    None
}

/// Deserialize strand from string.
fn deserialize_strand<'de, D>(deserializer: D) -> Result<Strand, D::Error>
where
    D: serde::Deserializer<'de>,
{
    let s = String::deserialize(deserializer)?;
    match s.as_str() {
        "+" | "1" | "plus" => Ok(Strand::Plus),
        "-" | "-1" | "minus" => Ok(Strand::Minus),
        _ => Err(serde::de::Error::custom(format!("Invalid strand: {}", s))),
    }
}

/// Parsed exon with named fields for clarity.
///
/// # Coordinate Systems
/// - Genomic coordinates: HGVS-value-based half-open `[genome_start, genome_end)` where
///   `genome_start` equals the numeric value of the first HGVS g. position in the exon
///   and `genome_end` is one past the last (exclusive). For example, an exon spanning
///   g.1000–g.1008 has `genome_start = 1000`, `genome_end = 1009`.
/// - Transcript coordinates: 0-based half-open `[tx_start, tx_end)` where `tx_start = 0`
///   for the first base of the transcript. `contains_tx_pos` uses `pos >= tx_start && pos < tx_end`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Exon {
    /// Exon number (1-based).
    pub number: u32,
    /// Start position in genomic coordinates (HGVS-value-based, inclusive).
    /// Equals the numeric value of the first HGVS g. position in the exon.
    pub genome_start: u64,
    /// End position in genomic coordinates (HGVS-value-based, exclusive).
    /// Equals genome_start + exon_length.
    pub genome_end: u64,
    /// Start position in transcript coordinates (0-based, inclusive).
    pub tx_start: u64,
    /// End position in transcript coordinates (0-based, exclusive).
    pub tx_end: u64,
}

impl Exon {
    /// Create an exon from cdot array format.
    pub fn from_array(number: u32, arr: [u64; 4]) -> Self {
        Self {
            number,
            genome_start: arr[0],
            genome_end: arr[1],
            tx_start: arr[2],
            tx_end: arr[3],
        }
    }

    /// Get the length of this exon.
    pub fn len(&self) -> u64 {
        self.genome_end - self.genome_start
    }

    /// Check if the exon is empty.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Check if a genomic position is within this exon.
    pub fn contains_genome_pos(&self, pos: u64) -> bool {
        pos >= self.genome_start && pos < self.genome_end
    }

    /// Check if a transcript position is within this exon.
    pub fn contains_tx_pos(&self, pos: u64) -> bool {
        pos >= self.tx_start && pos < self.tx_end
    }
}

/// A cdot record's flat exon table and CDS bounds on
/// [`crate::reference::Transcript`]'s 1-based inclusive axes.
///
/// cdot exons are `[genome_start (1-based incl), genome_end (1-based excl),
/// tx_start (0-based incl), tx_end (0-based excl)]` and its CDS bounds are
/// 0-based half-open on the same flat transcript axis (#742, #1619). This is
/// a basis shift only: it applies no CIGAR and makes no decision about gaps.
#[derive(Debug, Clone)]
pub(crate) struct FlatCoordinates {
    /// One exon per cdot exon, numbered from 1 in cdot's (transcript) order.
    pub(crate) exons: Vec<crate::reference::transcript::Exon>,
    /// First CDS base, 1-based inclusive.
    pub(crate) cds_start: Option<u64>,
    /// Last CDS base, 1-based inclusive.
    pub(crate) cds_end: Option<u64>,
    /// Lowest exon genomic start, 1-based inclusive. `None` with no exons.
    pub(crate) genomic_start: Option<u64>,
    /// Highest exon genomic end, 1-based inclusive. `None` with no exons.
    pub(crate) genomic_end: Option<u64>,
}

impl CdotTranscript {
    /// This record's exon table and CDS bounds in the 1-based inclusive
    /// coordinates [`crate::reference::Transcript`] uses. Shared by the
    /// FASTA-backed `MultiFastaProvider` path and the web service, so both
    /// read a cdot record the same way.
    ///
    /// `None` when a 0-based start (an exon's transcript start or the CDS
    /// start) is `u64::MAX`, which has no 1-based value.
    pub(crate) fn flat_coordinates(&self) -> Option<FlatCoordinates> {
        let exons = self
            .exons
            .iter()
            .enumerate()
            .map(|(i, e)| {
                Some(crate::reference::transcript::Exon::with_genomic(
                    (i + 1) as u32,
                    e[2].checked_add(1)?, // tx_start: 0-based incl → 1-based incl
                    e[3],                 // tx_end: 0-based excl = 1-based incl
                    e[0],                 // genome_start: already 1-based incl
                    e[1].saturating_sub(1), // genome_end: 1-based excl → incl
                ))
            })
            .collect::<Option<Vec<crate::reference::transcript::Exon>>>()?;
        let genomic_start = exons.iter().filter_map(|e| e.genomic_start).min();
        let genomic_end = exons.iter().filter_map(|e| e.genomic_end).max();
        let cds_start = match self.cds_start {
            Some(start) => Some(start.checked_add(1)?), // 0-based → 1-based
            None => None,
        };
        Some(FlatCoordinates {
            exons,
            cds_start,
            cds_end: self.cds_end, // 0-based excl = 1-based incl
            genomic_start,
            genomic_end,
        })
    }

    /// Get exons as structured objects.
    pub fn get_exons(&self) -> Vec<Exon> {
        self.exons
            .iter()
            .enumerate()
            .map(|(i, arr)| Exon::from_array((i + 1) as u32, *arr))
            .collect()
    }

    /// Genomic extent `(min exon start, max exon end)` of this record, half-open
    /// like each exon's own `[genome_start, genome_end)`. `None` with no exons.
    /// Order-independent, so it holds for either strand's exon order.
    pub fn genome_span(&self) -> Option<(u64, u64)> {
        let start = self.exons.iter().map(|e| e[0]).min()?;
        let end = self.exons.iter().map(|e| e[1]).max()?;
        Some((start, end))
    }

    /// Get total transcript length (sum of exon lengths).
    pub fn transcript_length(&self) -> u64 {
        self.exons.iter().map(|e| e[3] - e[2]).sum()
    }

    /// Get CDS length if CDS is defined.
    pub fn cds_length(&self) -> Option<u64> {
        match (self.cds_start, self.cds_end) {
            (Some(start), Some(end)) => Some(end - start),
            _ => None,
        }
    }

    /// Find exon containing a transcript position.
    pub fn exon_for_tx_pos(&self, tx_pos: u64) -> Option<Exon> {
        for (i, arr) in self.exons.iter().enumerate() {
            if tx_pos >= arr[2] && tx_pos < arr[3] {
                return Some(Exon::from_array((i + 1) as u32, *arr));
            }
        }
        None
    }

    /// Find exon containing a genomic position.
    ///
    /// Exons in `self.exons` are sorted by `tx_start` (see
    /// `RawCdotTranscript::from_genome_build`). On a plus-strand transcript
    /// that means `genome_start` is monotonically increasing; on a
    /// minus-strand transcript it's monotonically *decreasing* (the
    /// 5'→3' transcript order runs against genomic coordinates). Use that
    /// to early-terminate the scan once we've passed `genome_pos` — for
    /// intronic / off-transcript positions, the previous unconditional
    /// linear walk consulted every exon even though the answer was already
    /// determined a few iterations in.
    pub fn exon_for_genome_pos(&self, genome_pos: u64) -> Option<Exon> {
        for (i, arr) in self.exons.iter().enumerate() {
            if genome_pos >= arr[0] && genome_pos < arr[1] {
                return Some(Exon::from_array((i + 1) as u32, *arr));
            }
            // Early-terminate based on the sort invariant.
            match self.strand {
                Strand::Plus if genome_pos < arr[0] => return None,
                Strand::Minus if genome_pos >= arr[1] => return None,
                _ => {}
            }
        }
        None
    }

    /// Convert transcript position to genomic position.
    pub fn tx_to_genome(&self, tx_pos: u64) -> Option<u64> {
        let exon = self.exon_for_tx_pos(tx_pos)?;
        let offset = tx_pos - exon.tx_start;

        match self.strand {
            Strand::Plus => Some(exon.genome_start + offset),
            Strand::Minus => Some(exon.genome_end - 1 - offset),
            Strand::Unknown => None,
        }
    }

    /// Like [`Self::tx_to_genome`], but additionally maps a transcript position
    /// that falls **past the 3'-terminal exon** (the transcript's poly-A region)
    /// to the contiguous downstream genome coordinate.
    ///
    /// Some derived transcript structures (#790) strip the post-transcriptional
    /// poly-A tail from their exon→genome map, so a `c.*` 3'UTR position landing
    /// in that tail has no exon and [`Self::tx_to_genome`] returns `None`.
    /// mutalyzer maps such positions by a base-agnostic coordinate walk into
    /// contiguous downstream genome using the transcript's own 3'-terminal exon
    /// anchor (#797). This reproduces that walk:
    /// - plus:  `genome_end + (tx_pos - tx_end)` (exon `genome_end` is exclusive,
    ///   so it is already the first downstream base);
    /// - minus: `genome_start - 1 - (tx_pos - tx_end)`.
    ///
    /// An in-exon `tx_pos` delegates to [`Self::tx_to_genome`] unchanged. Only a
    /// `tx_pos` past the **3'-terminal** exon extends: exons are stored
    /// contiguously in transcript order, so a `tx_pos` past a non-terminal exon's
    /// end is inside the next exon and is served by the in-exon path. Returns
    /// `None` for an unknown strand, an exon-less transcript, or a minus-strand
    /// walk that would underflow to an invalid (`< 1`, genome is 1-based)
    /// coordinate — never a wrong coordinate.
    ///
    /// This primitive is geometry-only: it does **not** bound the walk to the
    /// real poly-A tail length (the stripped tail length is not recoverable from
    /// the exon map alone). Callers that know the transcript's true length must
    /// gate the call to `tx_pos < true_tx_length` so the walk cannot run past the
    /// transcript end into genomic sequence that is not part of the transcript.
    pub fn tx_to_genome_extending_polya(&self, tx_pos: u64) -> Option<u64> {
        if let Some(g) = self.tx_to_genome(tx_pos) {
            return Some(g);
        }
        // No containing exon. Only extend past the 3'-terminal exon (the last in
        // transcript order); anything else is intronic/off-transcript.
        let last = self.exons.last()?;
        let (genome_start, genome_end, tx_end) = (last[0], last[1], last[3]);
        if tx_pos < tx_end {
            // Falls before the terminal exon's end but had no exon — a gap/hole,
            // not the poly-A region. Decline rather than guess.
            return None;
        }
        let delta = tx_pos - tx_end;
        match self.strand {
            Strand::Plus => genome_end.checked_add(delta),
            Strand::Minus => {
                // genome_start - 1 - delta, declining on 1-based underflow.
                let base = genome_start.checked_sub(1)?;
                let pos = base.checked_sub(delta)?;
                if pos < 1 {
                    None
                } else {
                    Some(pos)
                }
            }
            Strand::Unknown => None,
        }
    }

    /// Convert genomic position to transcript position.
    pub fn genome_to_tx(&self, genome_pos: u64) -> Option<u64> {
        let exon = self.exon_for_genome_pos(genome_pos)?;

        match self.strand {
            Strand::Plus => {
                let offset = genome_pos - exon.genome_start;
                Some(exon.tx_start + offset)
            }
            Strand::Minus => {
                let offset = exon.genome_end - 1 - genome_pos;
                Some(exon.tx_start + offset)
            }
            Strand::Unknown => None,
        }
    }

    /// Locate `genome_pos` against this transcript's exons in a single scan,
    /// returning the containing exon and the corresponding transcript-space
    /// position.
    ///
    /// Existing callers chained `genome_to_tx` (which internally scans the
    /// exon list) with a second `exon_for_genome_pos` call (another scan).
    /// This helper does both in one pass — relevant in
    /// [`CoordinateMapper::genome_pos_to_cds_pos`] which is invoked twice per
    /// projection and is the dominant per-variant cost on the SNP fixture
    /// after c11.
    pub fn locate_genome_pos(&self, genome_pos: u64) -> Option<(u64, Exon)> {
        for (i, arr) in self.exons.iter().enumerate() {
            if genome_pos >= arr[0] && genome_pos < arr[1] {
                let exon = Exon::from_array((i + 1) as u32, *arr);
                let tx_pos = match self.strand {
                    Strand::Plus => exon.tx_start + (genome_pos - exon.genome_start),
                    Strand::Minus => exon.tx_start + (exon.genome_end - 1 - genome_pos),
                    Strand::Unknown => return None,
                };
                return Some((tx_pos, exon));
            }
            // Same early-termination as in `exon_for_genome_pos`. Exons are
            // sorted by `tx_start`, which is monotone in `genome_start` on
            // plus-strand (increasing) and in `genome_end` on minus-strand
            // (decreasing).
            match self.strand {
                Strand::Plus if genome_pos < arr[0] => return None,
                Strand::Minus if genome_pos >= arr[1] => return None,
                _ => {}
            }
        }
        None
    }

    /// Determine whether `genome_pos` falls strictly inside a transcript-genome
    /// CIGAR `Deletion` gap (a genome base with no transcript counterpart) for
    /// the exon at index `exon_idx` in [`Self::exons`] / [`Self::exon_cigars`].
    ///
    /// The CIGAR ops describe the alignment within the exon, walked from the
    /// exon's transcript-5' end. A `Deletion(n)` consumes `n` genome bases and
    /// `0` transcript bases — so any genome position landing inside the
    /// deletion's genome span has no well-defined transcript coordinate. Plain
    /// offset arithmetic (as in [`Self::locate_genome_pos`]) would silently map
    /// such a position to a wrong coordinate; this lets the mapping site refuse
    /// it instead.
    ///
    /// Returns `Some(CigarGap)` describing the deletion when `genome_pos` is
    /// strictly inside one, and `None` when the position is matched, when the
    /// exon has no CIGAR data, or when the position is outside the exon.
    ///
    /// `genome_pos` must lie within the exon's genome span; callers pass the
    /// exon already located by [`Self::locate_genome_pos`].
    pub(crate) fn cigar_deletion_gap_at_genome_pos(
        &self,
        exon_idx: usize,
        genome_pos: u64,
    ) -> Option<CigarGap> {
        let exon = self.exons.get(exon_idx)?;
        let (genome_start, genome_end) = (exon[0], exon[1]);
        if genome_pos < genome_start || genome_pos >= genome_end {
            return None;
        }
        let ops = match self.exon_cigars.get(exon_idx) {
            Some(Some(ops)) if !ops.is_empty() => ops,
            _ => return None,
        };

        // Genome offset along the CIGAR, measured from the exon's tx-5' end
        // (the same orientation the CIGAR is written in). On the plus strand
        // this counts up from `genome_start`; on the minus strand it counts
        // down from `genome_end - 1`. This mirrors the offset
        // `locate_genome_pos` uses to derive the (CIGAR-unaware) tx position.
        let target_genome_offset = match self.strand {
            Strand::Plus => genome_pos - genome_start,
            Strand::Minus => genome_end - 1 - genome_pos,
            Strand::Unknown => return None,
        };

        let mut genome_consumed: u64 = 0;
        for op in ops {
            match op {
                CigarOp::Match(len) => {
                    genome_consumed += len;
                }
                CigarOp::Deletion(len) => {
                    // The deletion covers genome offsets
                    // [genome_consumed, genome_consumed + len). A position
                    // landing there is strictly inside the gap.
                    if target_genome_offset >= genome_consumed
                        && target_genome_offset < genome_consumed + len
                    {
                        return Some(CigarGap {
                            kind: CigarGapKind::Deletion,
                            length: *len,
                            offset_in_gap: target_genome_offset - genome_consumed,
                        });
                    }
                    genome_consumed += len;
                }
                CigarOp::Insertion(_) => {
                    // Insertions consume transcript bases only, not genome.
                }
            }
            if genome_consumed > target_genome_offset {
                break;
            }
        }
        None
    }

    /// Determine whether transcript position `tx_pos` falls strictly inside a
    /// transcript-genome CIGAR `Insertion` gap (a transcript base with no
    /// genome counterpart) for the exon at index `exon_idx`.
    ///
    /// The mirror of [`Self::cigar_deletion_gap_at_genome_pos`] on the
    /// transcript axis: an `Insertion(n)` consumes `n` transcript bases and `0`
    /// genome bases, so a transcript position inside the insertion's span has
    /// no well-defined genome coordinate. Returns `Some(CigarGap)` with
    /// `kind = Insertion` when `tx_pos` is strictly inside such a gap.
    ///
    /// `tx_pos` is the 0-based transcript position; callers pass an exon whose
    /// `[tx_start, tx_end)` span contains it.
    pub(crate) fn cigar_insertion_gap_at_tx_pos(
        &self,
        exon_idx: usize,
        tx_pos: u64,
    ) -> Option<CigarGap> {
        let exon = self.exons.get(exon_idx)?;
        let (tx_start, tx_end) = (exon[2], exon[3]);
        if tx_pos < tx_start || tx_pos >= tx_end {
            return None;
        }
        let ops = match self.exon_cigars.get(exon_idx) {
            Some(Some(ops)) if !ops.is_empty() => ops,
            _ => return None,
        };

        // Transcript offset along the CIGAR, measured from the exon's tx-5'
        // end (the order the CIGAR is written in, on both strands).
        let target_tx_offset = tx_pos - tx_start;

        let mut tx_consumed: u64 = 0;
        for op in ops {
            match op {
                CigarOp::Match(len) => {
                    tx_consumed += len;
                }
                CigarOp::Insertion(len) => {
                    if target_tx_offset >= tx_consumed && target_tx_offset < tx_consumed + len {
                        return Some(CigarGap {
                            kind: CigarGapKind::Insertion,
                            length: *len,
                            offset_in_gap: target_tx_offset - tx_consumed,
                        });
                    }
                    tx_consumed += len;
                }
                CigarOp::Deletion(_) => {
                    // Deletions consume genome bases only, not transcript.
                }
            }
            if tx_consumed > target_tx_offset {
                break;
            }
        }
        None
    }

    /// Convert CDS position (1-based) to transcript position (0-based).
    pub fn cds_to_tx(&self, cds_pos: i64) -> Option<u64> {
        let cds_start = self.cds_start?;

        if cds_pos > 0 {
            // Normal CDS position
            Some(cds_start + (cds_pos as u64 - 1))
        } else if cds_pos < 0 {
            // 5' UTR position (e.g., c.-100)
            let offset = (-cds_pos) as u64;
            if offset <= cds_start {
                Some(cds_start - offset)
            } else {
                None // Beyond transcript start
            }
        } else {
            None // Position 0 is not valid
        }
    }

    /// Convert transcript position (0-based) to CDS position (1-based).
    pub fn tx_to_cds(&self, tx_pos: u64) -> Option<CdsPosition> {
        let cds_start = self.cds_start?;
        let cds_end = self.cds_end?;

        if tx_pos < cds_start {
            // 5' UTR
            let offset = cds_start - tx_pos;
            Some(CdsPosition::FivePrimeUtr(offset as i64))
        } else if tx_pos < cds_end {
            // CDS
            let cds_pos = tx_pos - cds_start + 1;
            Some(CdsPosition::Cds(cds_pos as i64))
        } else {
            // 3' UTR
            let offset = tx_pos - cds_end + 1;
            Some(CdsPosition::ThreePrimeUtr(offset as i64))
        }
    }

    /// Convert a 0-based transcript position to a full [`CdsPos`], resolving the
    /// CDS / 5'UTR / 3'UTR region exactly as the genome→cds mapping does.
    ///
    /// This is the exonic (non-intronic) `CdsPosition` → `CdsPos` mapping shared
    /// by [`crate::data::mapping::CoordinateMapper::genome_pos_to_cds_pos`] and
    /// the sequence-aware exon-indel correction in the projector (issue #644).
    /// Returning a ready-to-use `CdsPos` keeps the two call sites from
    /// duplicating the region-to-coordinate translation (and drifting apart).
    ///
    /// Returns `None` when the transcript has no CDS bounds or `tx_pos` is not a
    /// resolvable transcript position.
    pub fn cds_pos_from_tx_pos(&self, tx_pos: u64) -> Option<CdsPos> {
        // Only resolve exonic transcript positions. `tx_to_cds` treats any
        // `tx_pos >= cds_end` as 3' UTR with no upper bound, so without this
        // guard a position past the last exon would be misreported as 3' UTR.
        self.exon_for_tx_pos(tx_pos)?;
        Some(Self::cds_pos_from_region(self.tx_to_cds(tx_pos)?))
    }

    /// Translate an already-resolved exonic [`CdsPosition`] into a [`CdsPos`].
    ///
    /// This is the pure region→coordinate step shared by
    /// [`Self::cds_pos_from_tx_pos`] and the genome→cds mapping, which also uses
    /// it for an intronic position's exon-boundary anchor before setting the
    /// intron offset, so exonic and intronic names agree on every region. It performs no
    /// exon-bounds check, so callers that derive `tx_pos` from CIGAR-unaware
    /// offset arithmetic (e.g.
    /// [`crate::data::mapping::CoordinateMapper::genome_pos_to_cds_pos`], where a
    /// matched base after a CIGAR deletion yields a `tx_pos` past the exon's
    /// transcript span) can translate without being rejected. Callers that need
    /// the past-last-exon guard go through [`Self::cds_pos_from_tx_pos`].
    pub(crate) fn cds_pos_from_region(region: CdsPosition) -> CdsPos {
        match region {
            CdsPosition::FivePrimeUtr(offset) => CdsPos {
                base: -offset,
                offset: None,
                utr3: false,
                special: None,
            },
            CdsPosition::Cds(pos) => CdsPos {
                base: pos,
                offset: None,
                utr3: false,
                special: None,
            },
            // The `*N` distance is the `base` of a 3' UTR `CdsPos` (canonical
            // `CdsPos::utr3`), with no `offset` — keeping it round-trippable
            // through `cds_to_tx` and consistent with the genome→cds path.
            CdsPosition::ThreePrimeUtr(offset) => CdsPos {
                base: offset,
                offset: None,
                utr3: true,
                special: None,
            },
        }
    }

    /// Get the intron number for a genomic position.
    /// Returns None if the position is within an exon.
    pub fn intron_for_genome_pos(&self, genome_pos: u64) -> Option<(u32, i64)> {
        let exons = self.get_exons();

        for i in 0..exons.len().saturating_sub(1) {
            let current = &exons[i];
            let next = &exons[i + 1];

            let (intron_start, intron_end) = match self.strand {
                Strand::Plus => (current.genome_end, next.genome_start),
                Strand::Minus => (next.genome_end, current.genome_start),
                Strand::Unknown => return None,
            };

            if genome_pos >= intron_start && genome_pos < intron_end {
                let intron_num = (i + 1) as u32;
                let offset = match self.strand {
                    Strand::Plus => (genome_pos as i64) - (current.genome_end as i64),
                    Strand::Minus => (current.genome_start as i64) - (genome_pos as i64),
                    Strand::Unknown => return None,
                };
                // Adjust for 0-based to intronic offset convention
                let intronic_offset = if offset >= 0 { offset + 1 } else { offset };
                return Some((intron_num, intronic_offset));
            }
        }

        None
    }
}

/// CDS position type.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CdsPosition {
    /// Position in 5' UTR (e.g., c.-100 would be FivePrimeUtr(100)).
    FivePrimeUtr(i64),
    /// Normal CDS position (1-based).
    Cds(i64),
    /// Position in 3' UTR (e.g., c.*100 would be ThreePrimeUtr(100)).
    ThreePrimeUtr(i64),
}

/// A single CIGAR operation from a GFF3 Gap attribute string.
///
/// cdot uses GFF3 Gap format (letter-first, space-separated), e.g. `M185 I3 M250`,
/// which differs from SAM CIGAR format (`185M3I250M`).
///
/// - `M` (Match): alignment match — bases align between transcript and genome.
/// - `I` (Insertion): bases present in the transcript but not the genome.
/// - `D` (Deletion): bases present in the genome but not the transcript.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CigarOp {
    /// Alignment match of `n` bases.
    Match(u64),
    /// Insertion of `n` bases in the transcript (not in genome).
    Insertion(u64),
    /// Deletion of `n` bases from the transcript (present in genome).
    Deletion(u64),
}

/// Which side of a transcript-genome CIGAR alignment a gap lives on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CigarGapKind {
    /// A genome base with no transcript counterpart (CIGAR `Deletion`).
    Deletion,
    /// A transcript base with no genome counterpart (CIGAR `Insertion`).
    Insertion,
}

/// Describes a transcript-genome CIGAR indel gap that a queried position falls
/// strictly inside. Produced by the gap-detection helpers on
/// [`CdotTranscript`] so the mapping site can build an informative error.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CigarGap {
    /// Whether the gap is a `Deletion` (genome-only) or `Insertion` (tx-only).
    pub kind: CigarGapKind,
    /// Length of the gap op in bases.
    pub length: u64,
    /// Offset of the queried position from the start of the gap (0-based).
    pub offset_in_gap: u64,
}

/// Parse a GFF3 Gap attribute string into a sequence of CIGAR operations.
///
/// The format is space-separated tokens, each starting with an operation letter
/// (`M`, `I`, or `D`) followed by a length, e.g. `"M185 I3 M250"`.
///
/// Returns an empty vector for empty or whitespace-only input.
///
/// # Errors
///
/// Returns an error if a token has an unrecognized operation letter or a non-numeric length.
pub fn parse_cigar(cigar_str: &str) -> Result<Vec<CigarOp>, FerroError> {
    let trimmed = cigar_str.trim();
    if trimmed.is_empty() {
        return Ok(Vec::new());
    }

    trimmed
        .split_whitespace()
        .map(|token| {
            if token.len() < 2 {
                return Err(FerroError::parse(
                    0,
                    format!("Invalid CIGAR token (too short): \'{token}\'"),
                ));
            }
            let (op_char, len_str) = token.split_at(1);
            let length: u64 = len_str.parse().map_err(|_| {
                FerroError::parse(0, format!("Invalid CIGAR length in token: \'{token}\'"))
            })?;
            match op_char {
                "M" => Ok(CigarOp::Match(length)),
                "I" => Ok(CigarOp::Insertion(length)),
                "D" => Ok(CigarOp::Deletion(length)),
                _ => Err(FerroError::parse(
                    0,
                    format!("Unknown CIGAR operation \'{op_char}\' in token: \'{token}\'"),
                )),
            }
        })
        .collect()
}

/// Raw cdot JSON file structure (as it appears on disk).
#[derive(Debug, Clone, Deserialize)]
#[allow(dead_code)] // Fields used for serde deserialization
struct RawCdotFile {
    /// Transcripts indexed by accession (raw format).
    transcripts: HashMap<String, RawCdotTranscript>,

    /// Genome builds available (list, e.g., ["GRCh38"])
    #[serde(default)]
    genome_builds: Option<Vec<String>>,

    /// cdot version
    #[serde(default)]
    cdot_version: Option<String>,

    /// Gene information (we ignore this for now)
    #[serde(default)]
    genes: Option<serde_json::Value>,

    /// Metadata (we ignore this for now)
    #[serde(default)]
    metadata: Option<serde_json::Value>,
}

/// cdot JSON file structure (normalized for internal use).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CdotFile {
    /// Transcripts indexed by accession.
    pub transcripts: HashMap<String, CdotTranscript>,

    /// Genome builds information (optional).
    #[serde(default)]
    pub genome_builds: Option<HashMap<String, serde_json::Value>>,
}

/// Bincode-friendly snapshot of CdotMapper data, without custom JSON deserializers.
/// Used for deserialization only; serialization uses [`CdotMapperSnapshotRef`].
///
/// **Format note (#389 follow-up).** `primary_build` was added after the
/// initial snapshot layout. bincode (1.x) is positional and does not honor
/// `#[serde(default)]` for trailing fields, so snapshots produced by older
/// builds will fail to deserialize against this struct. That failure is
/// non-fatal: [`CdotMapper::load`] catches it and falls back to JSON, which
/// regenerates the `.bin` with the new layout. Callers that pass a `.bin`
/// path directly (no JSON fallback available) must regenerate via
/// `ferro prepare`.
#[derive(Deserialize)]
struct CdotMapperSnapshot {
    transcripts: HashMap<String, CdotTranscriptSnapshot>,
    contig_index: HashMap<String, Vec<String>>,
    contig_alias_to_canonical: HashMap<String, String>,
    base_to_versioned: AccessionFallbackIndex,
    lrg_to_refseq: HashMap<String, String>,
    /// Genome build the snapshot was produced under, or `None` if the
    /// snapshot pre-dates the build-tracking format (only reachable via a
    /// hand-rolled deserializer skipping this field — bincode itself will
    /// error on a truncated stream and the loader falls back to JSON).
    primary_build: Option<String>,
    /// Per-build transcript maps for non-primary builds (e.g. GRCh37 when the
    /// primary is GRCh38). Required for NG/NC-parent-aware resolution (#332);
    /// omitting it from the cache silently degraded that path on every fast
    /// load. Part of the v1 layout — a cache missing it fails the version/EOF
    /// guard and is regenerated.
    alt_build_transcripts: HashMap<String, HashMap<String, CdotTranscriptSnapshot>>,
    /// Added in v5; see [`CdotMapper::unestablished_primary`].
    unestablished_primary: Vec<String>,
}

/// Borrowed view of CdotMapper for zero-copy serialization to bincode.
#[derive(Serialize)]
struct CdotMapperSnapshotRef<'a> {
    // These borrow the runtime `FxHashMap` fields. serde/bincode serialize a map
    // as length + entries regardless of the hasher, so the on-disk byte layout is
    // identical to the previous `HashMap`-backed snapshot for ordinary maps.
    // The categorized fallback index deliberately stores two maps in schema 6.
    transcripts: HashMap<&'a String, CdotTranscriptSnapshotRef<'a>>,
    contig_index: &'a FxHashMap<String, Vec<String>>,
    contig_alias_to_canonical: &'a FxHashMap<String, String>,
    base_to_versioned: &'a AccessionFallbackIndex,
    lrg_to_refseq: &'a FxHashMap<String, String>,
    primary_build: Option<&'a str>,
    alt_build_transcripts: HashMap<&'a String, HashMap<&'a String, CdotTranscriptSnapshotRef<'a>>>,
    /// Sorted, so equal mappers write equal caches.
    unestablished_primary: Vec<&'a String>,
}

/// Bincode-friendly snapshot of CdotTranscript, using standard Strand serde.
/// Used for deserialization only; serialization uses [`CdotTranscriptSnapshotRef`].
#[derive(Deserialize)]
struct CdotTranscriptSnapshot {
    gene_name: Option<String>,
    contig: String,
    strand: Strand,
    exons: Vec<[u64; 4]>,
    cds_start: Option<u64>,
    cds_end: Option<u64>,
    exon_cigars: Vec<Option<Vec<CigarOp>>>,
    gene_id: Option<String>,
    protein: Option<String>,
    /// Added in v3 (#972); trailing field so bincode's positional layout
    /// keeps all pre-existing fields at their original offsets.
    cds_start_incomplete: bool,
}

/// Borrowed view of CdotTranscript for zero-copy serialization to bincode.
#[derive(Serialize)]
struct CdotTranscriptSnapshotRef<'a> {
    gene_name: &'a Option<String>,
    contig: &'a str,
    strand: Strand,
    exons: &'a Vec<[u64; 4]>,
    cds_start: Option<u64>,
    cds_end: Option<u64>,
    exon_cigars: &'a Vec<Option<Vec<CigarOp>>>,
    gene_id: &'a Option<String>,
    protein: &'a Option<String>,
    /// Added in v3 (#972); mirrors `CdotTranscriptSnapshot::cds_start_incomplete`.
    cds_start_incomplete: bool,
}

impl<'a> From<&'a CdotTranscript> for CdotTranscriptSnapshotRef<'a> {
    fn from(tx: &'a CdotTranscript) -> Self {
        Self {
            gene_name: &tx.gene_name,
            contig: &tx.contig,
            strand: tx.strand,
            exons: &tx.exons,
            cds_start: tx.cds_start,
            cds_end: tx.cds_end,
            exon_cigars: &tx.exon_cigars,
            gene_id: &tx.gene_id,
            protein: &tx.protein,
            cds_start_incomplete: tx.cds_start_incomplete,
        }
    }
}

impl From<CdotTranscriptSnapshot> for CdotTranscript {
    fn from(snap: CdotTranscriptSnapshot) -> Self {
        Self {
            gene_name: snap.gene_name,
            contig: snap.contig,
            strand: snap.strand,
            exons: snap.exons,
            cds_start: snap.cds_start,
            cds_end: snap.cds_end,
            exon_cigars: snap.exon_cigars,
            gene_id: snap.gene_id,
            protein: snap.protein,
            cds_start_incomplete: snap.cds_start_incomplete,
        }
    }
}

/// Which path [`CdotMapper::load_with_source`] took to produce the mapper.
///
/// Makes a silent fast-path → slow-path fallback impossible to ignore at the
/// API level (the root cause of the #585 regression, where a broken binary
/// cache silently re-parsed 512 MB of JSON on every run). A binary cache
/// (`.rkyv` or legacy `.bin`) is the fast `Archive` path; an actual JSON parse
/// is `JsonFallback`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CdotLoadSource {
    /// Loaded from a fast binary archive (`.rkyv`, or legacy `.bin`).
    Archive,
    /// Fell back to parsing the source JSON (slow path).
    JsonFallback,
}

/// Coordinate mapper using cdot data.
#[derive(Debug)]
pub struct CdotMapper {
    /// Transcripts indexed by accession, for the primary build.
    ///
    /// When [`Self::archive`] is set this is an *overlay*: it holds only
    /// transcripts contributed at runtime (`add_transcript`, `merge_*`, the
    /// #790 derived-structure injection), and is consulted before the archive
    /// so a runtime record shadows its archived namesake. Otherwise (JSON /
    /// bincode / `from_transcripts` loads) it holds the whole corpus, exactly
    /// as before.
    ///
    /// Use [`get_transcript_on_build`](Self::get_transcript_on_build) to fetch
    /// a non-primary build's view of a transcript.
    transcripts: FxHashMap<String, CdotTranscript>,
    /// Memory-mapped archive serving primary-build transcripts on demand (#974).
    ///
    /// `None` for every non-rkyv load path, which therefore behaves exactly as
    /// it did before. Shared (not copied) by `clone`, so cloning a mapper — as
    /// `ferro project` does — no longer duplicates the corpus.
    archive: Option<Arc<rkyv_cache::CdotArchive>>,
    /// Index from contig to transcript IDs that overlap.
    contig_index: FxHashMap<String, Vec<String>>,
    /// Alias-to-canonical contig name mapping (e.g., "chr7" -> "NC_000007.14").
    /// Allows lookups by UCSC-style names when `contig_index` keys are RefSeq accessions.
    contig_alias_to_canonical: FxHashMap<String, String>,
    /// Index from base accession (without version) to versioned accession.
    base_to_versioned: AccessionFallbackIndex,
    /// LRG transcript to RefSeq transcript mapping (e.g., "LRG_1t1" -> "NM_000088.3").
    lrg_to_refseq: FxHashMap<String, String>,
    /// Per-transcript data on builds OTHER than the primary load build.
    /// Outer key is the genome-build name (e.g. "GRCh37"); inner key is the
    /// transcript accession. Populated when the source cdot JSON nests
    /// per-build data under `genome_builds`. Empty for mappers built without
    /// a multi-build source (bincode snapshots, `from_transcripts`, manual
    /// `add_transcript`).
    ///
    /// The primary build's data lives in [`Self::transcripts`] only; it is
    /// NOT duplicated here. [`get_transcript_on_build`](Self::get_transcript_on_build)
    /// dispatches between the two maps.
    alt_build_transcripts: FxHashMap<String, FxHashMap<String, CdotTranscript>>,
    /// The genome-build name corresponding to entries in [`Self::transcripts`],
    /// or `None` if the build is unknown (e.g. a bincode snapshot produced
    /// by an older build that did not persist this field). Used by
    /// [`get_transcript_on_build`](Self::get_transcript_on_build) to
    /// short-circuit when the caller asks for the primary build, and by
    /// [`primary_build`](Self::primary_build) so downstream callers can
    /// honor uncertainty rather than assume a default (#389 follow-up).
    primary_build: Option<String>,
    /// Primary-build accessions whose alignment came from a flat cdot row that
    /// did not name its genome build. For those rows [`Self::primary_build`]
    /// is the loader's default build, not evidence about the row, so their
    /// build is not established: see
    /// [`get_transcript_on_build_with_provenance`](Self::get_transcript_on_build_with_provenance).
    /// [`Self::add_transcript`] clears an accession (its caller states the
    /// build). Persisted in both cache formats.
    unestablished_primary: FxHashSet<String>,
    /// Lazily-built per-contig SuperIntervals index for stabbing queries.
    ///
    /// Built on the first call to `transcripts_at_position` from the contents of
    /// `contig_index` + `transcripts`. Replaces a linear scan that re-folded
    /// every transcript's exon table on every query. The `u32` payload is the
    /// index into `contig_index[contig]` so the original accession can be
    /// recovered for the caller.
    ///
    /// Built eagerly here because every "real" caller (`from_json_file`,
    /// `load`, `from_transcripts`) populates `contig_index` once and then only
    /// queries; `add_transcript` followed by a query in tests still works
    /// because the cell is initialised on first access. If a caller adds
    /// transcripts AFTER a query has populated the cell the new transcripts
    /// will be missing from the index — `add_transcript` clears the cell to
    /// guard against that.
    contig_query_index: OnceCell<FxHashMap<String, IntervalMap<u32>>>,
    /// Lazily-built per-contig stab-query index for the NON-primary builds.
    ///
    /// Mirrors [`Self::contig_query_index`] but covers the contigs that only
    /// appear in [`Self::alt_build_transcripts`] (e.g. the GRCh37 `NC_*.11`
    /// accessions when the primary build is GRCh38). GRCh37 and GRCh38 contig
    /// accessions are distinct, so a contig is owned by exactly one build and
    /// `transcripts_at_position` can route to the owning build purely from the
    /// contig name.
    ///
    /// Derived entirely from `alt_build_transcripts`, so it is rebuilt lazily
    /// rather than persisted — this keeps the rkyv/bincode snapshot schema
    /// unchanged (snapshots already carry `alt_build_transcripts`, so a
    /// reloaded mapper rebuilds this index on first query). Cleared alongside
    /// `contig_query_index` whenever the transcript maps change.
    ///
    /// The inner `Vec<String>` is the accession list for the contig in the
    /// owning build's map; the `IntervalMap` payload is an index into it.
    alt_build_query_index: OnceCell<FxHashMap<String, AltBuildContigStab>>,
    /// Lazily-built per-transcript `(min_genome_start, max_genome_end)`
    /// cache so `VariantProjector::project_single_inner` doesn't re-fold the
    /// exon table on every projection. Sharing the same `OnceCell` build
    /// trigger as `contig_query_index` keeps the two views in sync.
    transcript_genome_spans: OnceCell<FxHashMap<String, (u64, u64)>>,
    /// Deferred secondary builds: build name -> source cdot path. Set by
    /// `MultiFastaProvider::from_manifest` so a declared secondary (e.g. the
    /// GRCh37 cdot) is not loaded until a lookup for that build needs it. NOT
    /// part of any rkyv/bincode snapshot — purely a runtime handle.
    deferred_alt_sources: HashMap<String, PathBuf>,
    /// Lazily-loaded secondary-build mappers, keyed by build name. `get_or_init`
    /// loads `deferred_alt_sources[build]` on first use; the inner `Option` is
    /// `None` when the source is missing/unreadable (best-effort, never retried).
    lazy_alt_mappers: HashMap<String, OnceCell<Option<Box<CdotMapper>>>>,
    /// Deferred Ensembl cdot source (#964): the `ensembl_cdot_json` path recorded
    /// by `MultiFastaProvider::from_manifest` so the ~198k Ensembl (`ENST`/`ENSG`/
    /// `ENSP`) transcripts are NOT merged into the primary build at construction.
    /// Unlike `deferred_alt_sources` (build-keyed), this is *source*-keyed: the
    /// Ensembl transcripts share the primary genome build, so the deferred mapper
    /// is consulted from the primary *accession-lookup* paths rather than an alt
    /// build. Genomic overlap enumeration stays RefSeq-scoped and does NOT consult
    /// it. `None` when the manifest carries no Ensembl cdot. NOT serialized —
    /// a purely runtime handle.
    deferred_ensembl_source: Option<PathBuf>,
    /// Lazily-loaded Ensembl mapper (#964). `get_or_init` loads
    /// `deferred_ensembl_source` on the first `ENS*`-accession lookup; the inner
    /// `Option` is `None` when the source is missing/unreadable (best-effort,
    /// never retried). A pure-RefSeq workload never touches it (genomic
    /// enumeration is RefSeq-scoped and does not consult it), so RefSeq startup
    /// pays nothing for Ensembl.
    lazy_ensembl_mapper: OnceCell<Option<Box<CdotMapper>>>,
}

/// Per-contig stab-query index entry for a non-primary build, used by
/// [`CdotMapper::transcripts_at_position`] to route alt-build contig queries.
///
/// Holds the owning build name, the accession list for the contig in that
/// build's [`CdotMapper::alt_build_transcripts`] map, and a SuperIntervals
/// index whose `u32` payload indexes into `accessions`.
#[derive(Debug, Clone)]
struct AltBuildContigStab {
    /// Genome build that owns this contig (key into `alt_build_transcripts`).
    build: String,
    /// Accessions on this contig, in the order the `IntervalMap` payloads index.
    accessions: Vec<String>,
    /// Stab-query index; payload is an index into `accessions`.
    index: IntervalMap<u32>,
}

/// Hand-written because the memory-mapped archive is shared rather than
/// copied, which `derive(Clone)` cannot express.
///
/// Sharing is safe and invisible: the archive is immutable and its transcript
/// cache is append-only and content-derived, so two clones observing the same
/// cache can never disagree. Runtime mutations land in the per-clone
/// `transcripts` overlay, so clones stay independent where it matters. The
/// lazily-derived query indexes are deliberately NOT copied — a clone rebuilds
/// them on demand, exactly as a freshly-loaded mapper does.
impl Clone for CdotMapper {
    fn clone(&self) -> Self {
        Self {
            transcripts: self.transcripts.clone(),
            archive: self.archive.clone(),
            contig_index: self.contig_index.clone(),
            contig_alias_to_canonical: self.contig_alias_to_canonical.clone(),
            base_to_versioned: self.base_to_versioned.clone(),
            lrg_to_refseq: self.lrg_to_refseq.clone(),
            alt_build_transcripts: self.alt_build_transcripts.clone(),
            primary_build: self.primary_build.clone(),
            unestablished_primary: self.unestablished_primary.clone(),
            contig_query_index: OnceCell::new(),
            alt_build_query_index: OnceCell::new(),
            transcript_genome_spans: OnceCell::new(),
            deferred_alt_sources: self.deferred_alt_sources.clone(),
            // Carry the resolved deferred mappers across the clone instead of
            // resetting them: a reset makes each clone re-read (and re-parse)
            // the deferred cdot from disk on its next lookup — for the Ensembl
            // source that is ~198k transcripts reloaded per clone, and `ferro
            // project` clones the mapper per call. Cloning the cells is cheap
            // because a cloned sub-mapper shares its own archive through this
            // same impl. The keyset of `lazy_alt_mappers` is kept equal to
            // `deferred_alt_sources` by `defer_secondary_build`, so this
            // preserves the same set of deferred builds the old rebuild did.
            lazy_alt_mappers: self.lazy_alt_mappers.clone(),
            deferred_ensembl_source: self.deferred_ensembl_source.clone(),
            lazy_ensembl_mapper: self.lazy_ensembl_mapper.clone(),
        }
    }
}

impl CdotMapper {
    /// Look up `accession` in the primary build: the runtime overlay first,
    /// then the memory-mapped archive (materializing on first touch).
    ///
    /// Every primary-build read goes through here so the overlay-shadows-archive
    /// rule is stated once rather than at each call site.
    fn primary_transcript(&self, accession: &str) -> Option<&CdotTranscript> {
        if let Some(tx) = self.transcripts.get(accession) {
            return Some(tx);
        }
        self.archive.as_ref()?.get(accession)
    }

    fn primary_transcript_with_key(&self, accession: &str) -> Option<(&str, &CdotTranscript)> {
        if let Some((key, tx)) = self.transcripts.get_key_value(accession) {
            return Some((key.as_str(), tx));
        }
        self.archive.as_ref()?.get_with_key(accession)
    }

    /// Is `accession` present in the primary build? Avoids materializing the
    /// record when it lives only in the archive.
    fn primary_contains(&self, accession: &str) -> bool {
        self.transcripts.contains_key(accession)
            || self.archive.as_ref().is_some_and(|a| a.contains(accession))
    }

    /// Number of distinct primary-build accessions across overlay and archive.
    fn primary_len(&self) -> usize {
        match &self.archive {
            // Overlay entries that shadow an archived accession must not be
            // double-counted.
            Some(a) => a.len() + self.transcripts.keys().filter(|k| !a.contains(k)).count(),
            None => self.transcripts.len(),
        }
    }

    /// Every primary-build accession, overlay first then archive-only entries.
    fn primary_accessions(&self) -> impl Iterator<Item = &str> {
        self.transcripts.keys().map(|s| s.as_str()).chain(
            self.archive
                .iter()
                .flat_map(|a| a.accessions())
                .filter(|acc| !self.transcripts.contains_key(*acc)),
        )
    }

    /// How many archived transcripts have been materialized so far, or `None`
    /// for a mapper with no archive. Test-only observability for the #974
    /// laziness guarantee.
    #[cfg(test)]
    fn materialized_len(&self) -> Option<usize> {
        self.archive.as_ref().map(|a| a.materialized_len())
    }

    /// The complete primary-build transcript map, materializing every archived
    /// record and layering the runtime overlay on top.
    ///
    /// This is the one place that deliberately defeats laziness, because the
    /// serialization paths (`to_rkyv_file`, `to_bincode_file`) must observe the
    /// whole corpus to write it out. Borrowed when there is no archive, so the
    /// common non-archive case still copies nothing.
    fn all_primary_transcripts(
        &self,
    ) -> Result<std::borrow::Cow<'_, FxHashMap<String, CdotTranscript>>, FerroError> {
        let Some(archive) = &self.archive else {
            return Ok(std::borrow::Cow::Borrowed(&self.transcripts));
        };
        let mut all = archive.materialize_all()?;
        for (acc, tx) in &self.transcripts {
            all.insert(acc.clone(), tx.clone());
        }
        Ok(std::borrow::Cow::Owned(all))
    }

    /// Genomic extent of `accession` without materializing it when it is
    /// archive-only — the archived exon table is folded in place.
    fn primary_exon_bounds(&self, accession: &str) -> Option<(u64, u64)> {
        if let Some(tx) = self.transcripts.get(accession) {
            if tx.exons.is_empty() {
                return None;
            }
            let lo = tx.exons.iter().map(|e| e[0]).min()?;
            let hi = tx.exons.iter().map(|e| e[1]).max()?;
            return (hi > lo).then_some((lo, hi));
        }
        self.archive.as_ref()?.exon_bounds(accession)
    }

    /// Create a new empty mapper (primary build defaults to GRCh38).
    pub fn new() -> Self {
        Self {
            transcripts: FxHashMap::default(),
            contig_index: FxHashMap::default(),
            contig_alias_to_canonical: FxHashMap::default(),
            base_to_versioned: AccessionFallbackIndex::default(),
            lrg_to_refseq: FxHashMap::default(),
            alt_build_transcripts: FxHashMap::default(),
            primary_build: Some("GRCh38".to_string()),
            unestablished_primary: FxHashSet::default(),
            archive: None,
            contig_query_index: OnceCell::new(),
            alt_build_query_index: OnceCell::new(),
            transcript_genome_spans: OnceCell::new(),
            deferred_alt_sources: HashMap::new(),
            lazy_alt_mappers: HashMap::new(),
            deferred_ensembl_source: None,
            lazy_ensembl_mapper: OnceCell::new(),
        }
    }

    /// Build a `CdotMapper` from in-memory `Transcript` records (typically loaded into a
    /// `MockProvider`). Converts the 1-based `Transcript` coordinates into the form expected
    /// by `CdotTranscript`.
    ///
    /// # Coordinate conversions
    ///
    /// `Transcript.Exon` fields are documented as 1-based inclusive (see
    /// `src/reference/transcript.rs`). `CdotTranscript` exon arrays use:
    /// - `exons[][0]` (genome_start): HGVS-value-based — the numeric value of the first
    ///   HGVS g. position in the exon. Conversion: `genome_start = Exon.genomic_start` (no change).
    /// - `exons[][1]` (genome_end): exclusive, equals `Exon.genomic_end + 1`.
    /// - `exons[][2]` (tx_start): 0-based. Conversion: `tx_start = Exon.start - 1`.
    /// - `exons[][3]` (tx_end): 0-based exclusive. Same numeric value as `Exon.end` (1-based
    ///   inclusive end equals 0-based exclusive end).
    /// - `cds_start`: 0-based. Conversion: `cds_start = Transcript.cds_start - 1`.
    /// - `cds_end`: 0-based exclusive. Same numeric value as `Transcript.cds_end`.
    /// - `cds_start_incomplete`: propagated verbatim from
    ///   `Transcript.cds_start_incomplete` (the Ensembl `cds_start_NF` flag, #972). Not a
    ///   coordinate, but listed here because the projector's decline gate reads the *cdot*
    ///   record in preference to the source `Transcript`, so dropping it on this edge
    ///   silently re-enables the `c.`/`p.`/`r.` axes for such a transcript.
    ///
    /// Defaults to GRCh38 for contig alias resolution (so `chr17` ↔ `NC_000017.11`
    /// works after construction). Use [`from_transcripts_with_build`] to specify a
    /// different genome build.
    pub fn from_transcripts<'a, I>(transcripts: I) -> Self
    where
        I: IntoIterator<Item = &'a crate::reference::transcript::Transcript>,
    {
        Self::from_transcripts_with_build(transcripts, "GRCh38")
    }

    /// Like [`from_transcripts`], but uses `genome_build` (e.g. "GRCh37" or
    /// "GRCh38") for contig alias resolution.
    ///
    /// Transcripts with missing or inconsistent coordinates are skipped with a
    /// `log::warn!`, rather than silently coerced to bogus intervals. A transcript
    /// must have a chromosome and, for every exon, all of: `genomic_start`,
    /// `genomic_end >= genomic_start`, `start >= 1` (1-based), `end >= start`.
    pub fn from_transcripts_with_build<'a, I>(transcripts: I, genome_build: &str) -> Self
    where
        I: IntoIterator<Item = &'a crate::reference::transcript::Transcript>,
    {
        let mut mapper = Self::new();
        mapper.primary_build = Some(genome_build.to_string());
        for tx in transcripts {
            let Some(contig) = tx.chromosome.clone() else {
                log::warn!("Skipping transcript {}: missing chromosome", tx.id);
                continue;
            };
            let mut exons: Vec<[u64; 4]> = Vec::with_capacity(tx.exons.len());
            let mut valid = true;
            for e in &tx.exons {
                // Require both genomic bounds and a non-empty, well-ordered interval
                // on both the transcript and genomic axes; 1-based `start == 0` is
                // invalid input and we refuse to silently turn it into `tx_start = 0`.
                let (Some(g_start), Some(g_end_inclusive)) = (e.genomic_start, e.genomic_end)
                else {
                    valid = false;
                    break;
                };
                let Some(t_start) = e.start.checked_sub(1) else {
                    valid = false;
                    break;
                };
                if e.end < e.start || g_end_inclusive < g_start {
                    valid = false;
                    break;
                }
                // genome_end: 1-based inclusive → exclusive (add 1).
                // tx_end: 1-based inclusive end equals 0-based exclusive end numerically.
                exons.push([g_start, g_end_inclusive + 1, t_start, e.end]);
            }
            if !valid || exons.is_empty() {
                log::warn!(
                    "Skipping transcript {}: incomplete or inconsistent exon coordinates",
                    tx.id
                );
                continue;
            }
            let cdot_tx = CdotTranscript {
                gene_name: tx.gene_symbol.clone(),
                contig,
                strand: tx.strand,
                exons,
                // cds_start: 1-based tx → 0-based. Use `checked_sub` so a stray `Some(0)`
                // becomes `None` rather than wrapping to a giant `u64`.
                cds_start: tx.cds_start.and_then(|c| c.checked_sub(1)),
                // cds_end: 1-based tx inclusive → 0-based exclusive (same value)
                cds_end: tx.cds_end,
                gene_id: None,
                // Propagate the ferro reference's explicit protein accession so
                // c. → p. projection works for non-RefSeq transcript IDs without
                // needing a cdot JSON. See #310.
                protein: tx.protein_id.clone(),
                exon_cigars: Vec::new(),
                // #972: carry the `cds_start_NF` flag through this reverse
                // Transcript → CdotTranscript direction. The projector's
                // decline gate reads the cdot transcript in preference to the
                // source `Transcript`, so hardcoding `false` here shadowed a
                // correct `true` and re-enabled c./p./r. for such transcripts.
                cds_start_incomplete: tx.cds_start_incomplete,
            };
            mapper.add_transcript(tx.id.clone(), cdot_tx);
        }
        mapper.populate_contig_aliases(genome_build);
        mapper
    }

    /// Load from a cdot JSON file.
    pub fn from_json_file<P: AsRef<Path>>(path: P) -> Result<Self, FerroError> {
        let file = File::open(path.as_ref()).map_err(|e| FerroError::Io {
            msg: format!("Failed to open cdot file: {}", e),
        })?;
        let reader = BufReader::new(file);
        Self::from_reader(reader)
    }

    /// Load from a gzip-compressed cdot JSON file.
    pub fn from_json_gz<P: AsRef<Path>>(path: P) -> Result<Self, FerroError> {
        let file = File::open(path.as_ref()).map_err(|e| FerroError::Io {
            msg: format!("Failed to open cdot file: {}", e),
        })?;
        let reader = BufReader::new(file);
        let decoder = flate2::read::GzDecoder::new(reader);
        let reader = BufReader::new(decoder);
        Self::from_reader(reader)
    }

    /// Load from a pre-serialized bincode file (much faster than JSON).
    pub fn from_bincode_file<P: AsRef<Path>>(path: P) -> Result<Self, FerroError> {
        let file = File::open(path.as_ref()).map_err(|e| FerroError::Io {
            msg: format!("Failed to open cdot bincode file: {}", e),
        })?;
        let file_size = file.metadata().map(|m| m.len()).unwrap_or(0);
        let mut reader = BufReader::new(file);

        // Verify the magic + schema version before deserializing. A mismatch
        // (including a legacy headerless cache, or one written by a build with a
        // different snapshot layout) is reported cleanly so the caller can fall
        // back to JSON and refresh the cache, instead of mis-deserializing.
        let mut header = [0u8; 8];
        reader.read_exact(&mut header).map_err(|e| FerroError::Io {
            msg: format!("cdot bincode too short to contain a header: {}", e),
        })?;
        if header[..4] != CDOT_BINCODE_MAGIC {
            return Err(FerroError::Io {
                msg: "cdot bincode has no valid magic (legacy or non-cdot file)".to_string(),
            });
        }
        let version = u32::from_le_bytes([header[4], header[5], header[6], header[7]]);
        if version != CDOT_BINCODE_VERSION {
            return Err(FerroError::Io {
                msg: format!(
                    "cdot bincode cache format version {} is not the current version {}; {}",
                    version, CDOT_BINCODE_VERSION, CDOT_CACHE_REBUILD_HINT
                ),
            });
        }

        // Use a size limit to prevent OOM on corrupt files. Allow 20x the file size
        // (bincode is compact, but deserialized HashMap overhead can be significant).
        // Limit deserialization size to prevent OOM on corrupt files (20x file size or 1MB min).
        let size_limit = file_size.saturating_mul(20).max(1024 * 1024);
        let snapshot: CdotMapperSnapshot = bincode::options()
            .with_fixint_encoding()
            .allow_trailing_bytes()
            .with_limit(size_limit)
            .deserialize_from(reader)
            .map_err(|e| FerroError::Io {
                msg: format!("Failed to deserialize cdot bincode: {}", e),
            })?;
        Ok(Self {
            transcripts: snapshot
                .transcripts
                .into_iter()
                .map(|(k, v)| (k, v.into()))
                .collect(),
            // Re-collect the deserialized `HashMap`s into runtime `FxHashMap`s;
            // the on-disk bincode layout is unchanged (the snapshot type still
            // deserializes into plain `HashMap`s).
            contig_index: snapshot.contig_index.into_iter().collect(),
            contig_alias_to_canonical: snapshot.contig_alias_to_canonical.into_iter().collect(),
            base_to_versioned: snapshot.base_to_versioned,
            lrg_to_refseq: snapshot.lrg_to_refseq.into_iter().collect(),
            // Alt-build maps are now part of the serialized format (v1), so
            // NG/NC-parent-aware resolution (#332) works on the fast path too.
            alt_build_transcripts: snapshot
                .alt_build_transcripts
                .into_iter()
                .map(|(build, txs)| (build, txs.into_iter().map(|(k, v)| (k, v.into())).collect()))
                .collect(),
            // Honor the snapshot's recorded primary build; older snapshots
            // that pre-date this field surface as `None` rather than
            // claiming a fabricated GRCh38 (#389 follow-up).
            primary_build: snapshot.primary_build,
            unestablished_primary: snapshot.unestablished_primary.into_iter().collect(),
            archive: None,
            contig_query_index: OnceCell::new(),
            alt_build_query_index: OnceCell::new(),
            transcript_genome_spans: OnceCell::new(),
            deferred_alt_sources: HashMap::new(),
            lazy_alt_mappers: HashMap::new(),
            deferred_ensembl_source: None,
            lazy_ensembl_mapper: OnceCell::new(),
        })
    }

    /// Cheap check: does `path` begin with the current cdot bincode magic and
    /// schema version? Lets callers (e.g. `ferro prepare`) decide whether a
    /// cache needs regenerating without paying for a full deserialize.
    pub fn bincode_is_current<P: AsRef<Path>>(path: P) -> bool {
        let Ok(mut file) = File::open(path) else {
            return false;
        };
        let mut header = [0u8; 8];
        if file.read_exact(&mut header).is_err() {
            return false;
        }
        header[..4] == CDOT_BINCODE_MAGIC
            && u32::from_le_bytes([header[4], header[5], header[6], header[7]])
                == CDOT_BINCODE_VERSION
    }

    /// Write the mapper to a bincode file for fast subsequent loading.
    pub fn to_bincode_file<P: AsRef<Path>>(&self, path: P) -> Result<(), FerroError> {
        // Materialize the archive-backed corpus first: the overlay alone would
        // silently write out an almost-empty cache (#974).
        let all_transcripts = self.all_primary_transcripts()?;
        let snapshot = CdotMapperSnapshotRef {
            transcripts: all_transcripts.iter().map(|(k, v)| (k, v.into())).collect(),
            contig_index: &self.contig_index,
            contig_alias_to_canonical: &self.contig_alias_to_canonical,
            base_to_versioned: &self.base_to_versioned,
            lrg_to_refseq: &self.lrg_to_refseq,
            primary_build: self.primary_build.as_deref(),
            alt_build_transcripts: self
                .alt_build_transcripts
                .iter()
                .map(|(build, txs)| (build, txs.iter().map(|(k, v)| (k, v.into())).collect()))
                .collect(),
            unestablished_primary: {
                let mut accessions: Vec<&String> = self.unestablished_primary.iter().collect();
                accessions.sort_unstable();
                accessions
            },
        };
        // Write to a unique temp sibling, then atomically rename, so a crash
        // mid-write or a concurrent reader never observes a half-written cache.
        // The temp name combines the pid (unique across live processes) with a
        // process-global counter (unique across concurrent writers within this
        // process), so two threads writing the same cache never collide.
        use std::sync::atomic::{AtomicU64, Ordering};
        static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);
        let path = path.as_ref();
        let mut tmp = path.to_path_buf();
        let tmp_name = format!(
            "{}.tmp.{}.{}",
            path.file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| "cdot.bin".to_string()),
            std::process::id(),
            TMP_COUNTER.fetch_add(1, Ordering::Relaxed)
        );
        tmp.set_file_name(tmp_name);

        let file = File::create(&tmp).map_err(|e| FerroError::Io {
            msg: format!("Failed to create cdot bincode temp file: {}", e),
        })?;
        let mut writer = std::io::BufWriter::new(file);
        let write_result = (|| -> std::io::Result<()> {
            writer.write_all(&CDOT_BINCODE_MAGIC)?;
            writer.write_all(&CDOT_BINCODE_VERSION.to_le_bytes())?;
            bincode::options()
                .with_fixint_encoding()
                .serialize_into(&mut writer, &snapshot)
                .map_err(std::io::Error::other)?;
            writer.flush()
        })();
        if let Err(e) = write_result {
            let _ = std::fs::remove_file(&tmp);
            return Err(FerroError::Io {
                msg: format!("Failed to serialize cdot bincode: {}", e),
            });
        }
        std::fs::rename(&tmp, path).map_err(|e| {
            let _ = std::fs::remove_file(&tmp);
            FerroError::Io {
                msg: format!("Failed to finalize cdot bincode file: {}", e),
            }
        })
    }

    /// `mmap`-backed load from a pre-serialized rkyv archive.
    ///
    /// Maps the archive and builds only the small derived indexes, leaving the
    /// transcripts themselves in the mapping to be materialized per lookup
    /// (#974). For the production RefSeq GRCh38 archive this avoids ~621 MB of
    /// copying that a typical CLI run — which touches a handful of accessions —
    /// never needed.
    ///
    /// A stale or structurally implausible archive is rejected here so
    /// [`load`](Self::load) can regenerate it; see
    /// [`CdotArchive::open`](rkyv_cache::CdotArchive::open) for the trust
    /// boundary this trades against, and note that per-transcript tag
    /// validation now happens at materialization rather than at load.
    pub fn from_rkyv_file<P: AsRef<Path>>(path: P) -> Result<Self, FerroError> {
        let archive = Arc::new(rkyv_cache::CdotArchive::open(path.as_ref())?);

        // Build only the derived maps (~21 MB); the ~621 MB of transcripts stay
        // in the mapping and materialize per lookup (#974).
        let maps = rkyv_cache::derived_maps_from_archived(archive.root())?;
        Ok(Self {
            transcripts: FxHashMap::default(),
            archive: Some(archive),
            contig_index: maps.contig_index,
            contig_alias_to_canonical: maps.contig_alias_to_canonical,
            base_to_versioned: maps.base_to_versioned,
            lrg_to_refseq: maps.lrg_to_refseq,
            alt_build_transcripts: maps.alt_build_transcripts,
            primary_build: maps.primary_build,
            unestablished_primary: maps.unestablished_primary,
            contig_query_index: OnceCell::new(),
            alt_build_query_index: OnceCell::new(),
            transcript_genome_spans: OnceCell::new(),
            deferred_alt_sources: HashMap::new(),
            lazy_alt_mappers: HashMap::new(),
            deferred_ensembl_source: None,
            lazy_ensembl_mapper: OnceCell::new(),
        })
    }

    /// Cheap check: does `path` begin with a current, structurally valid rkyv
    /// archive? Reads and validates (the archive must be parsed to reach the
    /// version field), so it is not free — but far cheaper than a full load,
    /// and lets `prepare` decide whether to regenerate.
    pub fn rkyv_is_current<P: AsRef<Path>>(path: P) -> bool {
        let Ok(file) = std::fs::File::open(path.as_ref()) else {
            return false;
        };
        // SAFETY: concurrent writers use `rename` (new inode) so an active
        // mapping is never invalidated by a parallel cache refresh; external
        // truncation of the file is not guarded against.
        let Ok(mmap) = (unsafe { memmap2::Mmap::map(&file) }) else {
            return false;
        };
        match rkyv::access::<rkyv_cache::ArchivedRkyvSnapshot, rkyv::rancor::Error>(&mmap[..]) {
            Ok(a) => a.format_version.to_native() == rkyv_cache::RKYV_FORMAT_VERSION,
            Err(_) => false,
        }
    }

    /// Write the mapper to an rkyv archive (atomically), for fast loading.
    pub fn to_rkyv_file<P: AsRef<Path>>(&self, path: P) -> Result<(), FerroError> {
        let snapshot = rkyv_cache::snapshot_from_mapper(self)?;
        let bytes =
            rkyv::to_bytes::<rkyv::rancor::Error>(&snapshot).map_err(|e| FerroError::Io {
                msg: format!("Failed to serialize cdot rkyv: {}", e),
            })?;

        // Unique temp sibling (pid + process-global counter) so concurrent
        // writers in the same process never collide — see `to_bincode_file`.
        use std::sync::atomic::{AtomicU64, Ordering};
        static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);
        let path = path.as_ref();
        let mut tmp = path.to_path_buf();
        let tmp_name = format!(
            "{}.tmp.{}.{}",
            path.file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| "cdot.rkyv".to_string()),
            std::process::id(),
            TMP_COUNTER.fetch_add(1, Ordering::Relaxed)
        );
        tmp.set_file_name(tmp_name);

        if let Err(e) = std::fs::write(&tmp, &bytes) {
            let _ = std::fs::remove_file(&tmp);
            return Err(FerroError::Io {
                msg: format!("Failed to write cdot rkyv temp file: {}", e),
            });
        }
        std::fs::rename(&tmp, path).map_err(|e| {
            let _ = std::fs::remove_file(&tmp);
            FerroError::Io {
                msg: format!("Failed to finalize cdot rkyv file: {}", e),
            }
        })
    }

    /// Load a cdot file using the fastest available cache format.
    ///
    /// Given a path to a `.json` or `.json.gz` file, checks for sibling cache
    /// files in order: `.rkyv` (fastest, preferred) then `.bin` (legacy
    /// bincode). If only `.bin` exists, loads from it and promotes it to
    /// `.rkyv` for future runs. Falls back to JSON if no cache is present or
    /// usable, then writes a fresh `.rkyv` cache. Also accepts direct `.rkyv`
    /// or `.bin` paths.
    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self, FerroError> {
        Self::load_with_source(path).map(|(mapper, _)| mapper)
    }

    /// Like [`load`](Self::load), but also reports which path produced the
    /// mapper. This closes the API hole that let the #585 regression go silent:
    /// before this, a caller could not tell a fast archive load from a slow
    /// JSON re-parse, so a silently-broken cache (re-parsing 512 MB of JSON on
    /// every run) was invisible. The returned [`CdotLoadSource`] makes that
    /// distinction assertable in tests and observable via `ferro check`.
    ///
    /// A binary cache (`.rkyv` or legacy `.bin`) counts as
    /// [`CdotLoadSource::Archive`] — the "fast path". Only an actual JSON parse
    /// returns [`CdotLoadSource::JsonFallback`]. Note that the JSON-fallback arm
    /// still self-heals the sibling `.rkyv` as a side effect, so a *subsequent*
    /// `load_with_source` on the same path reports `Archive`.
    pub fn load_with_source<P: AsRef<Path>>(path: P) -> Result<(Self, CdotLoadSource), FerroError> {
        let path = path.as_ref();
        let path_str = path.to_string_lossy();

        // Direct archive paths — no JSON fallback available.
        if path_str.ends_with(".rkyv") {
            return Self::from_rkyv_file(path).map(|m| (m, CdotLoadSource::Archive));
        }
        if path_str.ends_with(".bin") {
            return Self::from_bincode_file(path).map(|m| (m, CdotLoadSource::Archive));
        }

        // Sibling cache paths next to the JSON. Replace the *single* trailing
        // extension (`.json`, or `.json` after stripping `.gz`); the accession
        // stem itself contains dots (e.g. `cdot-0.2.32.refseq.GRCh38`) so we
        // must not over-strip.
        let (rkyv_path, bin_path) = if path_str.ends_with(".json.gz") {
            let stem = path.with_extension(""); // foo.json.gz -> foo.json
            (stem.with_extension("rkyv"), stem.with_extension("bin"))
        } else {
            (path.with_extension("rkyv"), path.with_extension("bin"))
        };

        // A sibling cache is only usable if it is at least as new as the source
        // JSON. cdot files are normally version-stamped in the filename, but a
        // re-`prepare` that rewrites the JSON under the same name would
        // otherwise be masked by a stale archive. Mirrors the freshness check
        // the GFF/GTF loader applies via `TranscriptDb::cache_is_fresh`. An
        // unreadable mtime (cache or source) is treated as "not fresh" so we
        // fall through to JSON rather than serve a stale cache.
        let cache_is_fresh = |cache: &Path| -> bool {
            let Ok(cache_mtime) = std::fs::metadata(cache).and_then(|m| m.modified()) else {
                return false;
            };
            let Ok(source_mtime) = std::fs::metadata(path).and_then(|m| m.modified()) else {
                return false;
            };
            cache_mtime >= source_mtime
        };

        // 1. Prefer the rkyv archive (fastest, validated).
        if rkyv_path.exists() && cache_is_fresh(&rkyv_path) {
            match Self::from_rkyv_file(&rkyv_path) {
                Ok(mapper) => return Ok((mapper, CdotLoadSource::Archive)),
                Err(e) => eprintln!(
                    "warning: cdot rkyv cache {} is unusable ({}); trying other formats",
                    rkyv_path.display(),
                    e
                ),
            }
        }

        // 2. Legacy bincode cache — usable, but upgrade to rkyv for next time.
        //    Only promote a *fresh* bincode cache to rkyv; a stale one is
        //    skipped here and the JSON below refreshes both.
        if bin_path.exists() && cache_is_fresh(&bin_path) {
            match Self::from_bincode_file(&bin_path) {
                Ok(mapper) => {
                    if let Err(e) = mapper.to_rkyv_file(&rkyv_path) {
                        eprintln!(
                            "note: could not write cdot rkyv cache {}: {} (continuing)",
                            rkyv_path.display(),
                            e
                        );
                    }
                    return Ok((mapper, CdotLoadSource::Archive));
                }
                Err(e) => eprintln!(
                    "warning: cdot bincode cache {} is unusable ({}); \
                     parsing JSON (much slower) and refreshing the cache",
                    bin_path.display(),
                    e
                ),
            }
        }

        // 3. Fall back to JSON.
        let mapper = if path_str.ends_with(".gz") {
            Self::from_json_gz(path)?
        } else {
            Self::from_json_file(path)?
        };

        // Self-heal: best-effort refresh of the sibling rkyv cache so the next
        // load takes the fast path. Failures (e.g. a read-only mount) are
        // non-fatal — we already have a usable mapper.
        if let Err(e) = mapper.to_rkyv_file(&rkyv_path) {
            eprintln!(
                "note: could not refresh cdot rkyv cache {}: {} (continuing)",
                rkyv_path.display(),
                e
            );
        }

        Ok((mapper, CdotLoadSource::JsonFallback))
    }

    /// Load from any reader, defaulting to GRCh38 genome build.
    pub fn from_reader<R: Read>(reader: R) -> Result<Self, FerroError> {
        Self::from_reader_with_build(reader, "GRCh38")
    }

    /// Load from any reader with a specific genome build.
    pub fn from_reader_with_build<R: Read>(
        reader: R,
        genome_build: &str,
    ) -> Result<Self, FerroError> {
        let raw_file: RawCdotFile = serde_json::from_reader(reader)?;
        Ok(Self::from_raw_cdot_file(raw_file, genome_build))
    }

    /// Load a second cdot file as a NON-primary build, layering its
    /// transcripts onto this mapper without disturbing the primary build.
    ///
    /// The real reference manifest ships GRCh37 and GRCh38 cdot files
    /// separately (single-build each), so after loading the primary (GRCh38)
    /// cdot we layer the GRCh37 file here. The loaded transcripts go into
    /// [`Self::alt_build_transcripts`]`[build_name]` — they are NOT merged into
    /// the primary [`Self::transcripts`] map, because the same accession exists
    /// on both builds with different coordinates and a merge would corrupt the
    /// primary build (collision safety).
    ///
    /// Honors the same archive/JSON path handling as [`Self::load`] (`.rkyv`,
    /// `.bin`, `.json`, `.json.gz`). Returns the number of transcripts loaded
    /// into the secondary build.
    pub fn load_secondary_build<P: AsRef<Path>>(
        &mut self,
        path: P,
        build_name: &str,
    ) -> Result<usize, FerroError> {
        // Reuse the full `load` path so caches and `.gz`/`.rkyv`/`.bin` are
        // handled identically to the primary load. The loaded mapper's
        // `transcripts` map holds the secondary build's data (its primary
        // build); we then absorb it as our alt build.
        let other = Self::load(path.as_ref())?;
        Ok(self.absorb_secondary_build(other, build_name))
    }

    /// Reader-based variant of [`Self::load_secondary_build`] for tests and
    /// in-memory callers. Parses a single-build cdot JSON from `reader` and
    /// layers it as `build_name`.
    pub fn load_secondary_build_from_reader<R: Read>(
        &mut self,
        reader: R,
        build_name: &str,
    ) -> Result<usize, FerroError> {
        let other = Self::from_reader_with_build(reader, build_name)?;
        Ok(self.absorb_secondary_build(other, build_name))
    }

    /// Absorb the transcripts of an independently-loaded `other` mapper as the
    /// non-primary build `build_name`. The `other` mapper's primary
    /// `transcripts` become this mapper's `alt_build_transcripts[build_name]`;
    /// any builds `other` itself nested under `genome_builds` are also merged
    /// in (so a multi-build secondary file still contributes its nested views).
    /// Clears the lazy overlap indexes so they rebuild with the new contigs.
    fn absorb_secondary_build(&mut self, other: Self, build_name: &str) -> usize {
        // Snapshot the build's transcript count so we can report how many this
        // secondary file *newly* contributes (the primary cdot may already have
        // populated some `build_name` views from its own `genome_builds`).
        let before = self
            .alt_build_transcripts
            .get(build_name)
            .map_or(0, |m| m.len());
        let CdotMapper {
            transcripts: other_transcripts,
            alt_build_transcripts: other_alt,
            lrg_to_refseq: other_lrg,
            contig_alias_to_canonical: other_aliases,
            archive: other_archive,
            primary_build: other_primary_build,
            unestablished_primary: other_unestablished,
            ..
        } = other;
        // `other`'s primary view is on `build_name` when it was loaded as that
        // build. Otherwise (`load_secondary_build` reads with the default build)
        // only its rows without an established build belong here: the caller
        // names `build_name` for the whole source, so for those nothing else
        // placed them. That covers a legacy cache with no primary build. A row
        // established on another build (nested under it, or a flat row naming
        // it) is not `build_name`'s alignment.
        let on_build = |acc: &str| match other_primary_build.as_deref() {
            None => true,
            Some(other_build) => other_build == build_name || other_unestablished.contains(acc),
        };

        // The requested build's transcripts can arrive two ways: as `other`'s
        // primary view (when the secondary file's primary build *is*
        // `build_name`), or nested under `other.alt_build_transcripts[build_name]`
        // (when the file nests its data under `genome_builds`, which the real
        // RefSeq cdot files do — there the primary view selected by the default
        // load build is empty). Absorb both into our `build_name` slot.
        {
            let target = self
                .alt_build_transcripts
                .entry(build_name.to_string())
                .or_default();
            // An archive-backed `other` (a cached `.rkyv` secondary) holds its
            // primary transcripts in the mmap'd archive, not the `transcripts`
            // overlay; fold those in first (the overlay below then wins), or a
            // cached secondary build silently contributes nothing (#974).
            if let Some(archive) = &other_archive {
                for (acc, tx) in archive.materialize_lossy() {
                    if on_build(&acc) {
                        target.insert(acc, tx);
                    }
                }
            }
            for (acc, tx) in other_transcripts {
                if on_build(&acc) {
                    target.insert(acc, tx);
                }
            }
        }
        // Fold in any builds the secondary file nested under `genome_builds`,
        // EXCEPT the primary build of this mapper (that data is authoritative
        // here and must not be overwritten by a secondary file's view).
        for (nested_build, txs) in other_alt {
            if Some(nested_build.as_str()) == self.primary_build.as_deref() {
                continue;
            }
            let dest = self.alt_build_transcripts.entry(nested_build).or_default();
            for (acc, tx) in txs {
                dest.insert(acc, tx);
            }
        }

        // Carry over the secondary build's contig aliases (e.g. chr17 ↔
        // NC_000017.10) so alt-build contig lookups can resolve UCSC/Ensembl
        // names too. Do not overwrite an existing primary-build alias.
        for (alias, canonical) in other_aliases {
            self.contig_alias_to_canonical
                .entry(alias)
                .or_insert(canonical);
        }
        // Merge LRG mappings the secondary file may carry; keep existing ones.
        for (lrg, refseq) in other_lrg {
            self.lrg_to_refseq.entry(lrg).or_insert(refseq);
        }

        // The new alt-build contigs invalidate the lazy overlap indexes.
        self.alt_build_query_index = OnceCell::new();
        // Report how many transcripts this secondary file newly contributed to
        // `build_name` (the net new entries). For real (`genome_builds`-nested)
        // cdot files the default-build primary view is empty, so the old count —
        // which only tallied `other.transcripts` — logged a misleading "0" even
        // though the build's transcripts were absorbed via the fold above.
        self.alt_build_transcripts
            .get(build_name)
            .map_or(0, |m| m.len())
            .saturating_sub(before)
    }

    /// Merge the transcripts of an independently-loaded cdot file into this
    /// mapper's **primary** build.
    ///
    /// Unlike [`Self::load_secondary_build`] — which layers the *same*
    /// transcripts on a *different* genome build into `alt_build_transcripts` —
    /// this absorbs *distinct* accessions that live on the *same* primary build
    /// (e.g. Ensembl `ENST`/`ENSG`/`ENSP` records from `cdot-*.ensembl.*.json`,
    /// alongside RefSeq `NM_`), so they resolve through the normal primary
    /// lookup path. Returns the number of transcripts merged.
    pub fn merge_primary_build<P: AsRef<Path>>(&mut self, path: P) -> Result<usize, FerroError> {
        let other = Self::load(path.as_ref())?;
        Ok(self.absorb_primary_build(other))
    }

    /// Reader-based variant of [`Self::merge_primary_build`] for tests and
    /// in-memory callers. Parses a single-build cdot JSON from `reader` using
    /// this mapper's primary build (defaulting to `GRCh38`).
    pub fn merge_primary_build_from_reader<R: Read>(
        &mut self,
        reader: R,
    ) -> Result<usize, FerroError> {
        let build = self
            .primary_build
            .clone()
            .unwrap_or_else(|| "GRCh38".to_string());
        let other = Self::from_reader_with_build(reader, &build)?;
        Ok(self.absorb_primary_build(other))
    }

    /// Absorb `other`'s primary-build transcripts into this mapper's primary
    /// build via [`Self::add_transcript`] (which maintains `contig_index` and
    /// the highest-version `base_to_versioned` fallback, and invalidates the
    /// lazy query indexes). Non-primary builds `other` nests under
    /// `genome_builds` are folded into the matching `alt_build_transcripts`
    /// slot so e.g. Ensembl GRCh37 views remain available. Returns the count of
    /// primary-build transcripts merged.
    fn absorb_primary_build(&mut self, other: Self) -> usize {
        let CdotMapper {
            transcripts: other_transcripts,
            alt_build_transcripts: other_alt,
            lrg_to_refseq: other_lrg,
            contig_alias_to_canonical: other_aliases,
            archive: other_archive,
            primary_build: other_primary_build,
            unestablished_primary: other_unestablished,
            ..
        } = other;

        // `merge_primary_build` reads `other` with the default build, which
        // need not be ours. A row established on another build (nested under
        // it, or a flat row naming it) joins that build's view, not our
        // primary one. A row without an established build (a flat row that did
        // not name one, or any row of a legacy cache with no primary build) is
        // merged here and stays unestablished.
        let other_build_unknown = other_primary_build.is_none();
        // With no primary build of our own, every lookup reads the primary
        // map, so nothing is routed away from it.
        let elsewhere = match self.primary_build.as_deref() {
            None => None,
            Some(own) => other_primary_build.filter(|other_build| other_build != own),
        };
        let mut merged = 0usize;
        let mut merge = |this: &mut Self, acc: String, tx: CdotTranscript| {
            let unestablished = other_build_unknown || other_unestablished.contains(&acc);
            match &elsewhere {
                Some(other_build) if !unestablished => {
                    this.alt_build_transcripts
                        .entry(other_build.clone())
                        .or_default()
                        .insert(acc, tx);
                }
                _ => {
                    this.add_transcript(acc.clone(), tx);
                    if unestablished {
                        this.unestablished_primary.insert(acc);
                    }
                    merged += 1;
                }
            }
        };
        // An archive-backed `other` (loaded from a `.rkyv` cache) keeps its
        // primary transcripts in the mmap'd archive, not the `transcripts`
        // overlay. Fold those in FIRST so the overlay (runtime modifications)
        // still wins below; without this, absorbing a cached build silently
        // contributes zero transcripts (#974). A record with a corrupt tag is
        // skipped per-record, matching lazy-lookup behaviour.
        if let Some(archive) = &other_archive {
            for (acc, tx) in archive.materialize_lossy() {
                merge(self, acc, tx);
            }
        }
        for (accession, tx) in other_transcripts {
            merge(self, accession, tx);
        }
        // Fold in any non-primary builds the merged file nested under
        // `genome_builds` (e.g. GRCh37 ENST views), without overwriting the
        // authoritative primary build.
        for (nested_build, txs) in other_alt {
            if Some(nested_build.as_str()) == self.primary_build.as_deref() {
                // `other` was read with another default build, so its view of
                // our build holds rows established on it. Add those we lack;
                // a record we already have stays authoritative.
                for (acc, tx) in txs {
                    if self.primary_lookup(&acc, true).is_none() {
                        self.add_transcript(acc, tx);
                        merged += 1;
                    }
                }
                continue;
            }
            let dest = self.alt_build_transcripts.entry(nested_build).or_default();
            for (acc, tx) in txs {
                dest.insert(acc, tx);
            }
        }
        // Carry over contig aliases and LRG mappings without clobbering ours.
        for (alias, canonical) in other_aliases {
            self.contig_alias_to_canonical
                .entry(alias)
                .or_insert(canonical);
        }
        for (lrg, refseq) in other_lrg {
            self.lrg_to_refseq.entry(lrg).or_insert(refseq);
        }
        // The alt-build fold above mutated `alt_build_transcripts` directly, so
        // invalidate the lazy alt-build index (the primary index is already
        // cleared per-transcript by `add_transcript`).
        self.alt_build_query_index = OnceCell::new();
        merged
    }

    /// Create from a raw CdotFile, converting to internal format.
    ///
    /// Captures both the primary build's data (into [`Self::transcripts`])
    /// and any non-primary builds present in the source `genome_builds`
    /// (into [`Self::alt_build_transcripts`]), so callers can later request
    /// a non-default build via
    /// [`get_transcript_on_build`](Self::get_transcript_on_build). The
    /// non-primary capture is best-effort: transcripts that omit a given
    /// build are simply absent from that build's map.
    fn from_raw_cdot_file(raw_file: RawCdotFile, genome_build: &str) -> Self {
        let mut mapper = Self::new();
        mapper.primary_build = Some(genome_build.to_string());
        let codon_space = CodonBoundSpace::of_cdot_version(raw_file.cdot_version.as_deref());

        for (accession, raw_transcript) in raw_file.transcripts {
            // Stash any non-primary build views first so a missing primary-
            // build entry does not skip the alt builds.
            if let Some(builds) = &raw_transcript.genome_builds {
                for build_name in builds.keys() {
                    if build_name == genome_build {
                        continue;
                    }
                    if let Some(tx) = raw_transcript.to_transcript(build_name, codon_space) {
                        mapper
                            .alt_build_transcripts
                            .entry(build_name.clone())
                            .or_default()
                            .insert(accession.clone(), tx);
                    }
                }
            }

            // A flat row that names another build belongs to that build's view.
            if let Some(named) = raw_transcript.genome_build.as_deref() {
                let nested = raw_transcript
                    .genome_builds
                    .as_ref()
                    .is_some_and(|builds| builds.contains_key(named));
                if named != genome_build && !nested {
                    if let Some(tx) = raw_transcript.from_flat_format() {
                        mapper
                            .alt_build_transcripts
                            .entry(named.to_string())
                            .or_default()
                            .insert(accession.clone(), tx);
                    }
                }
            }

            let unestablished = raw_transcript.is_flat_without_build(genome_build);
            if let Some(transcript) = raw_transcript.to_transcript(genome_build, codon_space) {
                mapper.add_transcript(accession.clone(), transcript);
                if unestablished {
                    mapper.unestablished_primary.insert(accession);
                }
            }
        }

        mapper.populate_contig_aliases(genome_build);

        mapper
    }

    /// Create from a parsed CdotFile (already normalized), defaulting to GRCh38 aliases.
    pub fn from_cdot_file(cdot_file: CdotFile) -> Self {
        Self::from_cdot_file_with_build(cdot_file, "GRCh38")
    }

    /// Create from a parsed CdotFile with a specific genome build for contig aliases.
    pub fn from_cdot_file_with_build(cdot_file: CdotFile, genome_build: &str) -> Self {
        let mut mapper = Self::new();
        mapper.primary_build = Some(genome_build.to_string());

        for (accession, transcript) in cdot_file.transcripts {
            mapper.add_transcript(accession, transcript);
        }

        mapper.populate_contig_aliases(genome_build);

        mapper
    }

    /// Add a transcript to the mapper.
    pub fn add_transcript(&mut self, accession: String, transcript: CdotTranscript) {
        // Update contig index
        self.contig_index
            .entry(transcript.contig.clone())
            .or_default()
            .push(accession.clone());

        // Update base to versioned index (e.g., "NM_000088" -> "NM_000088.4").
        //
        // The cdot file deserializes its transcripts into a `HashMap`, so the
        // order `add_transcript` is called in is non-deterministic across runs.
        // A plain last-writer-wins insert would therefore map a base accession
        // to a *random* one of its versions, which surfaces downstream as a
        // run-to-run flip in version-fallback resolution (e.g. requesting
        // `NM_003002.2` — absent from cdot — would resolve to `.3` or `.4`
        // arbitrarily, shifting CDS coordinates by the versions' length delta).
        // Pick the highest version deterministically so the fallback is stable.
        let replace = match self.base_to_versioned.get(&accession) {
            None => true,
            Some(existing) => {
                (accession_version(&accession), accession.as_str())
                    > (accession_version(existing), existing.as_str())
            }
        };
        if replace {
            self.base_to_versioned.insert(&accession, accession.clone());
        }

        // The caller states this record's build (the mapper's primary build).
        self.unestablished_primary.remove(&accession);
        self.transcripts.insert(accession, transcript);

        // Any previously-built query index is stale now. The next query will
        // rebuild it from the updated `contig_index` + `transcripts`. The
        // alt-build index is derived from `alt_build_transcripts`, which
        // `add_transcript` does not touch, but clear it too so any consumer
        // that mixes `add_transcript` with alt-build mutation stays consistent.
        self.contig_query_index = OnceCell::new();
        self.alt_build_query_index = OnceCell::new();
        self.transcript_genome_spans = OnceCell::new();
    }

    /// Build contig alias mappings from `ContigAliases` so that UCSC-style names
    /// (e.g., "chr7") resolve to the RefSeq accessions used as `contig_index` keys.
    fn populate_contig_aliases(&mut self, genome_build: &str) {
        let build = match genome_build {
            "GRCh37" => GenomeBuild::GRCh37,
            "GRCh38" => GenomeBuild::GRCh38,
            _ => {
                log::warn!(
                    "Unsupported genome build '{}'; contig alias resolution is disabled",
                    genome_build
                );
                return;
            }
        };

        let aliases = ContigAliases::default_human();
        for refseq_contig in self.contig_index.keys() {
            // Map UCSC alias (e.g., "chr7") -> RefSeq key (e.g., "NC_000007.14")
            if let Some(ucsc) = aliases.refseq_to_ucsc(refseq_contig) {
                self.contig_alias_to_canonical
                    .insert(ucsc.to_string(), refseq_contig.clone());
            }
            // Map Ensembl alias (e.g., "7") -> RefSeq key
            if let Some(ensembl) = aliases.refseq_to_ensembl(refseq_contig) {
                self.contig_alias_to_canonical
                    .insert(ensembl.to_string(), refseq_contig.clone());
            }
            // Also allow lookup by the other build's RefSeq accession via resolve
            // (e.g., if someone passes "NC_000007.13" but data is GRCh38)
            // This is handled implicitly since we only index contigs present in the data.
        }

        // Also map any non-RefSeq contig_index keys back through to_refseq
        // in case the cdot data itself uses UCSC names.
        let ucsc_keys: Vec<String> = self
            .contig_index
            .keys()
            .filter(|k| k.starts_with("chr"))
            .cloned()
            .collect();
        for ucsc_key in ucsc_keys {
            if let Some(refseq) = aliases.resolve_to_refseq(&ucsc_key, build) {
                self.contig_alias_to_canonical
                    .insert(refseq.to_string(), ucsc_key.clone());
            }
        }
    }

    /// Resolve a contig name through aliases, returning the canonical key used in `contig_index`.
    fn resolve_contig<'a>(&'a self, contig: &'a str) -> &'a str {
        if self.contig_index.contains_key(contig) {
            contig
        } else {
            self.contig_alias_to_canonical
                .get(contig)
                .map(|s| s.as_str())
                .unwrap_or(contig)
        }
    }

    /// Load LRG to RefSeq transcript mapping from a file.
    ///
    /// The file format is tab-separated with columns:
    /// LRG, HGNC_SYMBOL, REFSEQ_GENOMIC, LRG_TRANSCRIPT, REFSEQ_TRANSCRIPT, ENSEMBL_TRANSCRIPT, CCDS
    ///
    /// This creates mappings like "LRG_1t1" -> "NM_000088.3".
    pub fn load_lrg_mapping<P: AsRef<Path>>(&mut self, path: P) -> Result<usize, FerroError> {
        use std::io::BufRead;

        let file = File::open(path.as_ref()).map_err(|e| FerroError::Io {
            msg: format!("Failed to open LRG mapping file: {}", e),
        })?;
        let reader = std::io::BufReader::new(file);

        let mut count = 0;
        for line in reader.lines() {
            let line = line.map_err(|e| FerroError::Io {
                msg: format!("Failed to read LRG mapping line: {}", e),
            })?;

            // Skip comments and empty lines
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }

            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 5 {
                continue;
            }

            // Fields: LRG, HGNC_SYMBOL, REFSEQ_GENOMIC, LRG_TRANSCRIPT, REFSEQ_TRANSCRIPT
            let lrg_id = fields[0]; // e.g., "LRG_1"
            let lrg_transcript = fields[3]; // e.g., "t1"
            let refseq_transcript = fields[4]; // e.g., "NM_000088.3"

            // Skip if RefSeq transcript is empty or "-"
            if refseq_transcript.is_empty() || refseq_transcript == "-" {
                continue;
            }

            // Create full LRG transcript ID: "LRG_1t1"
            let lrg_full = format!("{}{}", lrg_id, lrg_transcript);
            self.lrg_to_refseq
                .insert(lrg_full, refseq_transcript.to_string());
            count += 1;
        }

        Ok(count)
    }

    /// Get the RefSeq transcript ID for an LRG transcript.
    pub fn get_refseq_for_lrg(&self, lrg_accession: &str) -> Option<&str> {
        self.lrg_to_refseq.get(lrg_accession).map(|s| s.as_str())
    }

    /// Reverse of [`Self::get_refseq_for_lrg`], scoped to one LRG parent: return
    /// the `LRG_<n>t<k>` hosted by `lrg_parent` (e.g. `"LRG_24"`) whose mapped
    /// RefSeq transcript base-matches `nm` (version-stripped on both sides — the
    /// LRG mapping table pins one NM version while cdot / the projection fan-out
    /// may serve another). Scoping to `lrg_parent` avoids a cross-LRG collision
    /// were some NM base ever hosted by two LRGs. Returns `None` when no hosted
    /// transcript matches (#860).
    pub fn lrg_transcript_for_parent(&self, lrg_parent: &str, nm: &str) -> Option<String> {
        let nm_base = nm.rsplit_once('.').map_or(nm, |(b, _)| b);
        let prefix = format!("{lrg_parent}t");
        self.lrg_to_refseq.iter().find_map(|(lrg_t, refseq)| {
            let refseq_base = refseq.rsplit_once('.').map_or(refseq.as_str(), |(b, _)| b);
            (lrg_t.starts_with(&prefix) && refseq_base == nm_base).then(|| lrg_t.clone())
        })
    }

    /// Test-only: insert an `LRG_<n>t<k>` → versioned `NM_x.v` mapping. The
    /// `lrg_to_refseq` field is private, so tests in other modules (e.g. the
    /// projector's #860 LRG-namespace tests) use this to populate the reverse map.
    #[cfg(test)]
    pub(crate) fn insert_lrg_mapping(&mut self, lrg: String, refseq: String) {
        self.lrg_to_refseq.insert(lrg, refseq);
    }

    /// Get a transcript by accession.
    ///
    /// For LRG transcripts (e.g., "LRG_1t1"), this will look up the equivalent
    /// Whether the mapper has a transcript at exactly the requested accession
    /// (no version-strip or LRG fallback). Used by callers that need to
    /// distinguish "we have your exact version" from "we resolved to a
    /// sibling version" — e.g. the cdot-driven base synthesis path in
    /// `MultiFastaProvider::get_transcript` (closes #331).
    pub fn has_transcript_exact(&self, accession: &str) -> bool {
        // Mirror `get_transcript_exact`'s deferred-Ensembl consult (#964): an
        // exact `ENS*.version` present only in the lazily-loaded Ensembl mapper
        // must probe `true`, or this presence check would return a false negative
        // that disagrees with the resolving lookup. Exact (no version fallback);
        // ENS*-gated so a RefSeq probe never materializes the Ensembl mapper.
        self.primary_contains(accession)
            || (accession.starts_with("ENS")
                && (self.ensembl_on_primary_build(accession, true).is_some()
                    || self
                        .deferred_ensembl_mapper()
                        .is_some_and(|ens| ens.has_transcript_exact(accession))))
    }

    /// Name of the genome build whose data populates [`Self::transcripts`],
    /// or `None` if the build is unknown.
    ///
    /// This is the "primary" build set at load time
    /// (e.g. via [`from_transcripts_with_build`](Self::from_transcripts_with_build)
    /// or [`from_cdot_file_with_build`](Self::from_cdot_file_with_build));
    /// any other builds live in [`Self::alt_build_transcripts`] and are
    /// reachable only through [`get_transcript_on_build`](Self::get_transcript_on_build).
    ///
    /// Returns `None` when the mapper was loaded from a bincode snapshot
    /// produced before the build field was persisted — downstream callers
    /// must surface that uncertainty rather than substituting a default
    /// (#389 follow-up).
    pub fn primary_build(&self) -> Option<&str> {
        self.primary_build.as_deref()
    }

    /// Drop the primary build, as a snapshot written before it was stored has none.
    #[cfg(all(test, feature = "web-service"))]
    pub(crate) fn clear_primary_build(&mut self) {
        self.primary_build = None;
    }

    /// Primary-build lookup shared by [`get_transcript`](Self::get_transcript)
    /// (`exact == false`) and [`get_transcript_exact`](Self::get_transcript_exact)
    /// (`exact == true`), without the deferred Ensembl fallback. Also reports
    /// whether the record's build is established: false when the mapper's
    /// primary build is unknown or the record came from a flat row that did
    /// not name its build. Returns the record's raw loaded key with it.
    fn primary_lookup(
        &self,
        accession: &str,
        exact: bool,
    ) -> Option<(&str, &CdotTranscript, bool)> {
        let found = |key: &str| {
            self.primary_transcript_with_key(key).map(|(key, tx)| {
                let established =
                    self.primary_build.is_some() && !self.unestablished_primary.contains(key);
                (key, tx, established)
            })
        };
        // The fallback index keys an accession by its identity, which keeps a
        // recognized PAR-Y tag apart from its untagged twin (#2352).
        let version_fallback = |accession: &str| found(self.base_to_versioned.get(accession)?);

        if let Some(hit) = found(accession) {
            return Some(hit);
        }
        // Version fallback (e.g., NM_000088.2 -> NM_000088.3).
        if !exact {
            if let Some(hit) = version_fallback(accession) {
                return Some(hit);
            }
        }
        // An LRG transcript resolves through its RefSeq mapping, exactly, and
        // for the inexact lookup also through that RefSeq's version fallback.
        if accession.starts_with("LRG_") {
            let refseq = self.lrg_to_refseq.get(accession)?;
            if let Some(hit) = found(refseq) {
                return Some(hit);
            }
            if !exact {
                return version_fallback(refseq);
            }
        }
        None
    }

    /// [`get_transcript_on_build_exact`](Self::get_transcript_on_build_exact)
    /// (`exact == true`) or [`get_transcript_on_build`](Self::get_transcript_on_build)
    /// (`exact == false`), also reporting whether the returned alignment's
    /// build is established.
    ///
    /// A non-primary build's records are established: their build was named
    /// by their source (a nested `genome_builds` key or a flat row's
    /// `genome_build`) or by the caller that layered the source as that build
    /// ([`load_secondary_build`](Self::load_secondary_build),
    /// [`defer_secondary_build`](Self::defer_secondary_build)). A primary-build record is established unless
    /// the mapper's primary build is unknown or the record came from a flat
    /// cdot row that did not name its build, in which case the primary build is
    /// only the loader's default: its contig can be trusted only when it is an
    /// exact, build-specific accession, never as a chromosome alias.
    pub fn get_transcript_on_build_with_provenance(
        &self,
        accession: &str,
        build: &str,
        exact: bool,
    ) -> Option<(&CdotTranscript, bool)> {
        self.get_transcript_on_build_with_provenance_key(accession, build, exact)
            .map(|(_, tx, established)| (tx, established))
    }

    /// [`get_transcript_on_build_with_provenance`](Self::get_transcript_on_build_with_provenance)
    /// with the record's raw loaded key.
    pub(crate) fn get_transcript_on_build_with_provenance_key(
        &self,
        accession: &str,
        build: &str,
        exact: bool,
    ) -> Option<(&str, &CdotTranscript, bool)> {
        let primary_matches = self.primary_build.as_deref().is_none_or(|pb| pb == build);
        if primary_matches {
            return self.get_transcript_with_provenance_key(accession, exact);
        }
        let hit = if exact {
            self.get_transcript_on_build_exact_with_key(accession, build)
        } else {
            self.get_transcript_on_build_with_key(accession, build)
        };
        hit.map(|(key, tx)| (key, tx, true))
    }

    /// [`get_transcript_exact`](Self::get_transcript_exact) (`exact == true`)
    /// or [`get_transcript`](Self::get_transcript) (`exact == false`) on the
    /// primary build, also reporting whether the record's build is established
    /// (see [`get_transcript_on_build_with_provenance`](Self::get_transcript_on_build_with_provenance)).
    pub fn get_transcript_with_provenance(
        &self,
        accession: &str,
        exact: bool,
    ) -> Option<(&CdotTranscript, bool)> {
        self.get_transcript_with_provenance_key(accession, exact)
            .map(|(_, tx, established)| (tx, established))
    }

    /// [`get_transcript_with_provenance`](Self::get_transcript_with_provenance)
    /// with the record's raw loaded key.
    fn get_transcript_with_provenance_key(
        &self,
        accession: &str,
        exact: bool,
    ) -> Option<(&str, &CdotTranscript, bool)> {
        if let Some(hit) = self.primary_lookup(accession, exact) {
            return Some(hit);
        }
        if accession.starts_with("LRG_") && self.lrg_to_refseq.contains_key(accession) {
            return None;
        }
        if accession.starts_with("ENS") {
            if let Some(hit) = self.ensembl_on_build_with_provenance(
                accession,
                self.primary_build.as_deref(),
                exact,
            ) {
                return Some(hit);
            }
            // The deferred Ensembl source is read with the default build, so
            // its primary rows are established here only when that is our build.
            // A row established on another known build is not our record; a row
            // that names no build is returned unestablished.
            let ensembl = self.deferred_ensembl_mapper()?;
            let same_build =
                self.primary_build.is_some() && ensembl.primary_build == self.primary_build;
            let other_build = matches!(
                (self.primary_build.as_deref(), ensembl.primary_build.as_deref()),
                (Some(ours), Some(theirs)) if ours != theirs
            );
            return ensembl
                .get_transcript_with_provenance_key(accession, exact)
                .filter(|(_, _, established)| !(*established && other_build))
                .map(|(key, tx, established)| (key, tx, established && same_build));
        }
        None
    }

    /// The deferred Ensembl source's established record of `accession` on
    /// `build`: a row nested under that build or naming it, or one on the
    /// source's own build when that is `build`. The source is read with the
    /// default build, so a row naming another build sits in its alternate view.
    fn ensembl_on_build_with_provenance(
        &self,
        accession: &str,
        build: Option<&str>,
        exact: bool,
    ) -> Option<(&str, &CdotTranscript, bool)> {
        let build = build?;
        if !accession.starts_with("ENS") {
            return None;
        }
        let ensembl = self.deferred_ensembl_mapper()?;
        ensembl.primary_build.as_ref()?;
        ensembl
            .get_transcript_on_build_with_provenance_key(accession, build, exact)
            .filter(|(_, _, established)| *established)
    }

    /// The deferred Ensembl record of `accession` established on this mapper's
    /// own build. On a mapper whose build is not the Ensembl source's default,
    /// a row naming our build sits in the source's alternate view, which the
    /// source's primary-only accessors do not consult.
    fn ensembl_on_primary_build(
        &self,
        accession: &str,
        exact: bool,
    ) -> Option<(&str, &CdotTranscript)> {
        self.ensembl_on_build_with_provenance(accession, self.primary_build.as_deref(), exact)
            .map(|(key, tx, _)| (key, tx))
    }

    /// RefSeq transcript if an LRG mapping has been loaded.
    ///
    /// Supports version fallback: if "NM_000088.2" is not found but "NM_000088.3"
    /// exists, the latter will be returned.
    pub fn get_transcript(&self, accession: &str) -> Option<&CdotTranscript> {
        self.get_transcript_with_key(accession).map(|(_, tx)| tx)
    }

    /// Resolve metadata together with its raw loaded key, without renaming it.
    pub(crate) fn get_transcript_with_key(
        &self,
        accession: &str,
    ) -> Option<(&str, &CdotTranscript)> {
        if let Some((key, tx, _)) = self.primary_lookup(accession, false) {
            return Some((key, tx));
        }

        // Deferred Ensembl (#964): an `ENS*` accession absent from the primary
        // (RefSeq) map resolves via the lazily-loaded Ensembl mapper, including
        // that mapper's own version fallback. RefSeq accessions never reach here
        // for Ensembl, so a pure-RefSeq workload never materializes it. A row
        // naming our build comes first (see `ensembl_on_primary_build`).
        if let Some(hit) = self.ensembl_on_primary_build(accession, false) {
            return Some(hit);
        }
        self.ensembl_fallback(accession, |ens| ens.get_transcript_with_key(accession))
    }

    /// Version-**exact** transcript lookup: like [`get_transcript`](Self::get_transcript)
    /// but **without** the version-fallback that substitutes a sibling version
    /// (`NM_000088.2 → NM_000088.3`).
    ///
    /// Use this where the caller has already committed to a specific version's
    /// *sequence* and must not pair it with a *different* version's CDS/exon
    /// frame. Per HGVS, a `c.`/`r.` description is defined only against its
    /// named `accession.version` — `c.1` is the `A` of that version's start
    /// codon (`background/numbering.md`), and a versioned identifier is required
    /// precisely because versions differ in length/CDS offset
    /// (`background/refseq.md`). Substituting a sibling version's frame onto
    /// another version's sequence yields a spec-invalid description whose stated
    /// reference and coordinate frame disagree (#714).
    ///
    /// The LRG → RefSeq mapping is honored exactly (it is an alias to a specific
    /// `accession.version`, not a version fuzz).
    pub fn get_transcript_exact(&self, accession: &str) -> Option<&CdotTranscript> {
        self.get_transcript_exact_with_key(accession)
            .map(|(_, tx)| tx)
    }

    /// [`get_transcript_exact`](Self::get_transcript_exact) with the record's
    /// raw loaded key.
    fn get_transcript_exact_with_key(&self, accession: &str) -> Option<(&str, &CdotTranscript)> {
        if let Some((key, tx, _)) = self.primary_lookup(accession, true) {
            return Some((key, tx));
        }
        if accession.starts_with("LRG_") && self.lrg_to_refseq.contains_key(accession) {
            // An LRG alias names one RefSeq record; do not fall through to Ensembl.
            return None;
        }
        // Deferred Ensembl (#964): version-exact ENS* lookup via the lazy mapper.
        // The build-aware `*_on_build_exact` / `*_exact_any_build` variants reach
        // GRCh38 Ensembl through their delegation to this method on the primary
        // build, so wiring here covers them too. A row naming our build comes
        // first (see `ensembl_on_primary_build`).
        if let Some(hit) = self.ensembl_on_primary_build(accession, true) {
            return Some(hit);
        }
        self.ensembl_fallback(accession, |ens| {
            ens.get_transcript_exact_with_key(accession)
        })
    }

    /// Build-aware version-**exact** lookup: the
    /// [`get_transcript_on_build`](Self::get_transcript_on_build) analogue of
    /// [`get_transcript_exact`](Self::get_transcript_exact). Consults the
    /// primary build, eagerly-captured alt views, any deferred secondary build,
    /// and a deferred Ensembl row naming `build`, but **never** falls back to a
    /// different version of the same base accession (#714).
    pub fn get_transcript_on_build_exact(
        &self,
        accession: &str,
        build: &str,
    ) -> Option<&CdotTranscript> {
        self.get_transcript_on_build_exact_with_key(accession, build)
            .map(|(_, tx)| tx)
    }

    /// [`get_transcript_on_build_exact`](Self::get_transcript_on_build_exact)
    /// with the record's raw loaded key.
    pub(crate) fn get_transcript_on_build_exact_with_key(
        &self,
        accession: &str,
        build: &str,
    ) -> Option<(&str, &CdotTranscript)> {
        let primary_matches = match self.primary_build.as_deref() {
            Some(pb) => pb == build,
            None => true,
        };
        if primary_matches {
            return self.get_transcript_exact_with_key(accession);
        }
        let resolved: &str = if accession.starts_with("LRG_") {
            self.lrg_to_refseq
                .get(accession)
                .map(String::as_str)
                .unwrap_or(accession)
        } else {
            accession
        };
        if let Some(alt) = self.alt_build_transcripts.get(build) {
            if let Some((key, tx)) = alt.get_key_value(resolved) {
                return Some((key.as_str(), tx));
            }
            // NO version fallback here (exact only) — unlike
            // `get_transcript_on_build`.
        }
        self.deferred_alt_mapper(build)
            .and_then(|m| m.get_transcript_on_build_exact_with_key(accession, build))
            .or_else(|| {
                self.ensembl_on_build_with_provenance(accession, Some(build), true)
                    .map(|(key, tx, _)| (key, tx))
            })
    }

    /// Version-**exact** lookup across **all** loaded builds: the primary build,
    /// eagerly-captured alt views, and deferred secondary builds (e.g. a
    /// manifest's GRCh37 cdot).
    ///
    /// CDS bounds in *transcript* coordinates are genome-build-independent, so a
    /// transcript present only in a secondary build still yields the correct
    /// `c.` reading frame for normalization (#718) — the right answer when the
    /// requested version is absent from the active build's cdot but present in
    /// another. Like the other `*_exact` lookups, it **never** substitutes a
    /// different version of the same base.
    ///
    /// CAUTION: genomic/exon **alignment** coordinates ARE build-specific.
    /// Callers must use only the returned CDS (transcript-space) when the hit
    /// comes from a non-primary build, never its genomic placement.
    pub fn get_transcript_exact_any_build(&self, accession: &str) -> Option<&CdotTranscript> {
        if let Some(tx) = self.get_transcript_exact(accession) {
            return Some(tx);
        }
        let resolved: &str = if accession.starts_with("LRG_") {
            self.lrg_to_refseq
                .get(accession)
                .map(String::as_str)
                .unwrap_or(accession)
        } else {
            accession
        };
        // Eagerly-captured alt-build views (exact only — no sibling fallback).
        for alt in self.alt_build_transcripts.values() {
            if let Some(tx) = alt.get(resolved) {
                return Some(tx);
            }
        }
        // Deferred secondary builds, loaded lazily on first access. The deferred
        // mapper is loaded with its own (default) primary build, so the build's
        // transcripts may live in its alt view — query it build-aware-exact,
        // mirroring `get_transcript_on_build`'s deferred path.
        for build in self.deferred_alt_sources.keys() {
            if let Some(tx) = self
                .deferred_alt_mapper(build)
                .and_then(|m| m.get_transcript_on_build_exact(accession, build))
            {
                return Some(tx);
            }
        }
        None
    }

    /// Get a transcript by accession, restricted to a specific genome build.
    ///
    /// When `build` matches the mapper's primary load build, delegates to
    /// [`get_transcript`](Self::get_transcript). Otherwise consults the
    /// alt-build cache (populated from the source cdot JSON's `genome_builds`
    /// section). If the transcript is not found in the eagerly-captured alt
    /// views, falls back to a lazily-loaded deferred secondary build registered
    /// via [`defer_secondary_build`](Self::defer_secondary_build), if any, then
    /// to a deferred Ensembl row that names `build`.
    /// Returns `None` if the transcript is absent from the requested build (or
    /// if neither the alt-build cache nor any deferred source covers it,
    /// e.g. for bincode-loaded mappers or `from_transcripts`-built mappers).
    ///
    /// This is the lookup used by NG/NC-parent-aware transcript resolution
    /// (issue #332): when the input is `NG_*(NM_*):c.…` or
    /// `NC_*(NM_*):c.…`, the caller infers a build hint from the parent and
    /// asks for that build's view of the NM, so the resulting transcript
    /// carries the correct chromosome alignment.
    pub fn get_transcript_on_build(&self, accession: &str, build: &str) -> Option<&CdotTranscript> {
        self.get_transcript_on_build_with_key(accession, build)
            .map(|(_, tx)| tx)
    }

    pub(crate) fn get_transcript_on_build_with_key(
        &self,
        accession: &str,
        build: &str,
    ) -> Option<(&str, &CdotTranscript)> {
        // Treat unknown primary build (bincode snapshots without the field)
        // as a match: `alt_build_transcripts` is empty for those mappers so
        // the only data available lives in `transcripts`, and probing that
        // map is strictly better than returning `None` (#389 follow-up).
        let primary_matches = match self.primary_build.as_deref() {
            Some(pb) => pb == build,
            None => true,
        };
        if primary_matches {
            return self.get_transcript_with_key(accession);
        }
        // Alt-build path: resolve LRG → RefSeq before consulting the alt
        // map so build-specific lookups honor the same LRG fallback as
        // [`get_transcript`] (#389 follow-up). Without this, a non-primary
        // LRG lookup would return `None` even when the mapped RefSeq
        // transcript exists in the alt build.
        let resolved: &str = if accession.starts_with("LRG_") {
            self.lrg_to_refseq
                .get(accession)
                .map(String::as_str)
                .unwrap_or(accession)
        } else {
            accession
        };
        // Eagerly-captured alt views for this build, if any. Absent when the
        // build is deferred (consulted below).
        if let Some(alt) = self.alt_build_transcripts.get(build) {
            if let Some((key, tx)) = alt.get_key_value(resolved) {
                return Some((key.as_str(), tx));
            }
            // Version fallback within the alt-build map. Deterministically pick
            // the highest numeric version among siblings sharing the base, rather
            // than the first HashMap iteration hit — alt-build maps occasionally
            // hold more than one version of the same base accession, and
            // returning whichever the hasher landed on first was nondeterministic
            // across runs (#389 follow-up).
            //
            // Siblings with the same numeric version (`.1` and `.01`) are
            // ordered by key (see `prefer_alternate_version`), so the choice
            // does not depend on map order either.
            let base = accession_base(resolved);
            let mut best: Option<(u32, &str, &CdotTranscript)> = None;
            for (k, v) in alt {
                if !versioned_base_matches(k, base) {
                    continue;
                }
                let ver = accession_version(k).unwrap_or(0);
                if best.is_none_or(|(cur, key, _)| {
                    prefer_alternate_version((ver, k.as_str()), (cur, key), base)
                }) {
                    best = Some((ver, k.as_str(), v));
                }
            }
            if let Some((_, key, tx)) = best {
                return Some((key, tx));
            }
        }
        // Not in the eagerly-captured alt views — consult a deferred secondary
        // build (e.g. a manifest's GRCh37 cdot) loaded lazily on first use, then
        // a deferred Ensembl row that names this build.
        self.deferred_alt_mapper(build)
            .and_then(|m| m.get_transcript_on_build_with_key(accession, build))
            .or_else(|| {
                self.ensembl_on_build_with_provenance(accession, Some(build), false)
                    .map(|(key, tx, _)| (key, tx))
            })
    }

    /// Record a secondary build to load lazily on first use, instead of folding
    /// it in eagerly. `path` is any cdot source `load()` accepts (`.json`,
    /// `.json.gz`, `.rkyv`, `.bin`). The build's transcripts are not read until
    /// `deferred_alt_mapper(build)` is first called.
    ///
    /// Calling this again after the `OnceCell` for `build` has already been
    /// initialized updates the recorded path but has no effect on the
    /// already-loaded mapper — `OnceCell` is init-once and the existing value
    /// is returned on all subsequent calls.
    pub fn defer_secondary_build(&mut self, build: &str, path: PathBuf) {
        self.deferred_alt_sources.insert(build.to_string(), path);
        self.lazy_alt_mappers.entry(build.to_string()).or_default();
        // A newly-deferred build adds alt-build contigs; invalidate the lazy
        // overlap index so a previously force-built index doesn't omit them
        // (mirrors the eager `load_secondary_build` reset).
        self.alt_build_query_index = OnceCell::new();
    }

    /// Return the lazily-loaded secondary mapper for `build`, loading it from its
    /// deferred source on first call. `None` if `build` was never deferred or its
    /// source could not be loaded (best-effort; resolved once and not retried).
    fn deferred_alt_mapper(&self, build: &str) -> Option<&CdotMapper> {
        let cell = self.lazy_alt_mappers.get(build)?;
        cell.get_or_init(|| {
            let path = self.deferred_alt_sources.get(build)?;
            match Self::load(path) {
                Ok(mut m) => {
                    m.place_unestablished_on(build);
                    let n = m.alt_build_transcripts.get(build).map_or(0, |t| t.len());
                    eprintln!("Loaded {n} {build} transcripts (deferred secondary build)");
                    Some(Box::new(m))
                }
                Err(e) => {
                    eprintln!(
                        "warning: failed to load deferred {build} cdot {}: {e}",
                        path.display()
                    );
                    None
                }
            }
        })
        .as_deref()
    }

    /// File this mapper's primary rows without an established build under
    /// `build`'s view, as [`Self::load_secondary_build`] does for a source the
    /// caller names `build`. A deferred secondary source is read with the
    /// default build, and only its `build` view is consulted; without this its
    /// unnamed flat rows would sit in a primary view no lookup reads. A row
    /// already in `build`'s view (nested under it, or naming it) is kept, and a
    /// row established on another build is not moved.
    fn place_unestablished_on(&mut self, build: &str) {
        if self.primary_build.as_deref() == Some(build) || self.unestablished_primary.is_empty() {
            return;
        }
        let rows: Vec<(String, CdotTranscript)> = self
            .unestablished_primary
            .iter()
            .filter_map(|acc| {
                self.primary_transcript(acc)
                    .map(|tx| (acc.clone(), tx.clone()))
            })
            .collect();
        let target = self
            .alt_build_transcripts
            .entry(build.to_string())
            .or_default();
        for (acc, tx) in rows {
            target.entry(acc).or_insert(tx);
        }
        self.alt_build_query_index = OnceCell::new();
    }

    /// Test probe: has the deferred-load attempt for `build` completed (whether it loaded or failed)?
    #[cfg(test)]
    pub(crate) fn deferred_alt_loaded(&self, build: &str) -> bool {
        self.lazy_alt_mappers
            .get(build)
            .is_some_and(|c| c.get().is_some())
    }

    /// Record the Ensembl cdot to merge lazily on first use, instead of folding
    /// its ~198k `ENST`/`ENSG`/`ENSP` transcripts into the primary build eagerly
    /// (#964). `path` is any cdot source [`load`](Self::load) accepts. The
    /// transcripts are not read until [`deferred_ensembl_mapper`](Self::deferred_ensembl_mapper)
    /// is first called — from the primary-lookup miss path for an `ENS*`
    /// accession (`get_transcript` / `get_transcript_exact`). Genomic-overlap
    /// enumeration is RefSeq-scoped (#933) and does NOT consult it, so a
    /// pure-RefSeq workload never triggers it and RefSeq startup pays nothing for
    /// Ensembl.
    ///
    /// Ensembl transcripts share the *primary* genome build (they are a different
    /// source, not a different build), so they are held in the deferred mapper's
    /// own primary build and consulted alongside — not as an alt build.
    pub fn defer_ensembl_primary_merge(&mut self, path: PathBuf) {
        // Honor init-once/no-retry: only (re)declare the source and reset the
        // once-cell BEFORE the first materialization. After a lookup has already
        // loaded the Ensembl mapper, leave it in place rather than silently
        // swapping the transcript data out from under prior results.
        if self.lazy_ensembl_mapper.get().is_none() {
            self.deferred_ensembl_source = Some(path);
            self.lazy_ensembl_mapper = OnceCell::new();
        }
    }

    /// Return the lazily-loaded Ensembl mapper, loading it from its deferred
    /// source on first call (#964). `None` if no Ensembl source was deferred or
    /// it could not be loaded (best-effort; resolved once and not retried).
    fn deferred_ensembl_mapper(&self) -> Option<&CdotMapper> {
        self.lazy_ensembl_mapper
            .get_or_init(|| {
                let path = self.deferred_ensembl_source.as_ref()?;
                match Self::load(path) {
                    Ok(m) => {
                        eprintln!(
                            "Loaded {} Ensembl transcripts (deferred primary merge)",
                            m.transcripts.len()
                        );
                        Some(Box::new(m))
                    }
                    Err(e) => {
                        eprintln!(
                            "warning: failed to load deferred Ensembl cdot {}: {e}",
                            path.display()
                        );
                        None
                    }
                }
            })
            .as_deref()
    }

    /// Consult the lazily-loaded Ensembl mapper for an `ENS*` accession (#964)
    /// via `lookup` (an exact / fallback lookup on that mapper). Returns `None`
    /// for non-Ensembl accessions and when no Ensembl cdot was deferred, so a
    /// pure-RefSeq lookup never materializes the Ensembl mapper. Centralizes the
    /// `ENS*` guard so every primary-map accessor delegates to the *same*
    /// method on the Ensembl mapper (exact→exact, etc.), preserving each
    /// accessor's version-fallback semantics.
    fn ensembl_fallback<'a, T>(
        &'a self,
        accession: &str,
        lookup: impl FnOnce(&'a CdotMapper) -> Option<T>,
    ) -> Option<T> {
        if accession.starts_with("ENS") {
            self.deferred_ensembl_mapper().and_then(lookup)
        } else {
            None
        }
    }

    /// Test probe: has the deferred Ensembl load been triggered yet (#964)?
    #[cfg(test)]
    pub(crate) fn deferred_ensembl_loaded(&self) -> bool {
        self.lazy_ensembl_mapper.get().is_some()
    }

    /// List every genome build that has data for the given transcript.
    ///
    /// Includes the primary build if the transcript is present there. The
    /// returned list is unordered; callers that want a deterministic probe
    /// order (e.g. GRCh38-then-GRCh37) should sort externally.
    ///
    /// Side effect: this can force-load a deferred secondary build on first
    /// use (via `deferred_alt_mapper`), which may read a large cdot source
    /// (~198k transcripts) from disk. Callers on a hot path should be aware
    /// this is not a cheap metadata-only query.
    pub fn available_builds_for(&self, accession: &str) -> Vec<String> {
        let mut builds = Vec::new();
        // Only claim the primary build when we actually know what it is —
        // a bincode snapshot loaded without a recorded build returns
        // `None` here and we omit it rather than fabricate one
        // (#389 follow-up).
        if let Some(primary) = self.primary_build.clone() {
            if self.get_transcript(accession).is_some() {
                builds.push(primary);
            }
        }
        let base = accession_base(accession);
        for (build, alt) in &self.alt_build_transcripts {
            // Direct hit, or versioned-base fallback.
            let hit =
                alt.contains_key(accession) || alt.keys().any(|k| versioned_base_matches(k, base));
            if hit {
                builds.push(build.clone());
            }
        }
        // Also consider deferred secondary builds (loaded on demand). Only report
        // a deferred build when it actually has the transcript, mirroring the
        // eager check above.
        let deferred: Vec<String> = self.lazy_alt_mappers.keys().cloned().collect();
        for build in deferred {
            if builds.iter().any(|b| b == &build) {
                continue;
            }
            // `get_transcript_on_build` applies its own version-fallback, so we
            // don't repeat the eager loop's inline fallback here.
            if let Some(sub) = self.deferred_alt_mapper(&build) {
                if sub.get_transcript_on_build(accession, &build).is_some() {
                    builds.push(build);
                }
            }
        }
        builds
    }

    /// Get all transcripts on a contig. Resolves aliases (e.g., "chr7" -> "NC_000007.14").
    pub fn transcripts_on_contig(&self, contig: &str) -> Vec<&str> {
        self.contig_index
            .get(self.resolve_contig(contig))
            .map(|ids| ids.iter().map(|s| s.as_str()).collect())
            .unwrap_or_default()
    }

    /// Find transcripts overlapping a genomic position. Resolves contig aliases.
    ///
    /// Backed by a per-contig SuperIntervals stab-query index that is built
    /// lazily on first call and cached for the lifetime of the `CdotMapper`
    /// (invalidated by `add_transcript`). Replaces the previous linear scan
    /// that re-folded every transcript's exon table on every query.
    pub fn transcripts_at_position(&self, contig: &str, pos: u64) -> Vec<(&str, &CdotTranscript)> {
        let canonical = self.resolve_contig(contig);
        // i32 fits every chromosome in any current build (max ~250M < 2.1B).
        // Positions outside i32 cannot overlap a real transcript span anyway.
        let Ok(p) = i32::try_from(pos) else {
            return Vec::new();
        };

        // NOTE (#964): genomic-overlap enumeration deliberately does NOT consult
        // the deferred Ensembl mapper. Enumeration serves genomic inputs, which
        // #933 source-scoping always classifies as RefSeq, so any Ensembl overlap
        // would be dropped downstream regardless. Ensembl inputs (`ENST`/`ENSG`/
        // `ENSP`) resolve by *accession* via `get_transcript`/`get_transcript_exact`
        // (which do consult the deferred mapper), never by genomic enumeration —
        // so a genomic RefSeq projection never needs to materialize the Ensembl
        // cdot here. If Ensembl-scoped genomic enumeration is ever needed, gate it
        // on the requested source (which this low-level query does not know).

        // Primary build: the contig lives in `contig_index` / `transcripts`.
        let by_contig = self
            .contig_query_index
            .get_or_init(|| self.build_query_index());
        if let (Some(im), Some(accessions)) =
            (by_contig.get(canonical), self.contig_index.get(canonical))
        {
            let mut hits: Vec<u32> = Vec::with_capacity(16);
            im.search_stabbed(p, &mut hits);
            return hits
                .into_iter()
                .filter_map(|idx| {
                    let acc = accessions.get(idx as usize)?;
                    let tx = self.primary_transcript(acc)?;
                    Some((acc.as_str(), tx))
                })
                .collect();
        }

        // Non-primary build: GRCh37/GRCh38 contig accessions are distinct, so
        // the contig itself names the owning build. Route the query into that
        // build's `alt_build_transcripts` map.
        //
        // The index is built lazily and includes contigs from both eagerly-loaded
        // secondary builds (`alt_build_transcripts`) and deferred secondary builds
        // (force-loaded from `lazy_alt_mappers` at index-build time). Transcripts
        // for a given build may be split across both stores (the primary cdot's
        // eager alt-build view and the deferred secondary file), so each hit
        // accession is resolved from both stores before being dropped as missing.
        let alt_by_contig = self
            .alt_build_query_index
            .get_or_init(|| self.build_alt_build_query_index());
        let Some(stab) = alt_by_contig.get(canonical) else {
            return Vec::new();
        };
        let eager_alt = self.alt_build_transcripts.get(&stab.build);
        // Resolve the deferred sub-mapper now (force-loading if needed) so we
        // can check both stores per accession below. If neither store has data
        // for this build the whole query returns empty.
        let deferred_alt = self
            .deferred_alt_mapper(&stab.build)
            .and_then(|sub| sub.alt_build_transcripts.get(&stab.build));
        if eager_alt.is_none() && deferred_alt.is_none() {
            return Vec::new();
        }
        let mut hits: Vec<u32> = Vec::with_capacity(16);
        stab.index.search_stabbed(p, &mut hits);
        hits.into_iter()
            .filter_map(|idx| {
                let acc = stab.accessions.get(idx as usize)?;
                // Check the eager store first; fall back to the deferred store.
                // A transcript can only live in one of the two stores.
                let tx = eager_alt
                    .and_then(|m| m.get(acc))
                    .or_else(|| deferred_alt.and_then(|m| m.get(acc)))?;
                Some((acc.as_str(), tx))
            })
            .collect()
    }

    /// Genomic extent `(min_exon_start, max_exon_end)` of a transcript on
    /// the mapper's primary build, taken from a cached side-table that's
    /// built lazily on first call alongside the contig stab-query index.
    ///
    /// Used by `VariantProjector::project_single_inner` instead of folding
    /// `tx.exons.iter().map(|e| e[0]).min()/max()` per call — the inputs are
    /// stable for the life of the `CdotMapper`, so re-computing every time
    /// (~4.4M folds across the SNP fixture) is pure waste.
    pub fn transcript_genome_span(&self, transcript_id: &str) -> Option<(u64, u64)> {
        let spans = self
            .transcript_genome_spans
            .get_or_init(|| self.build_transcript_genome_spans());
        if let Some(span) = spans.get(transcript_id).copied() {
            return Some(span);
        }
        // Ensembl transcripts live in the deferred Ensembl sub-mapper's own
        // primary build (not `self.transcripts`), so they are absent from the
        // side-table built above. Mirror `ensembl_fallback`/`get_transcript`
        // with a DIRECT lookup on the Ensembl mapper's own span table (this is
        // not the RefSeq-scoped genomic *enumeration* of #933). Without this,
        // genome-pivot projection onto any `ENS*` transcript fails with
        // `ReferenceNotFound`. A row naming our build comes first (see
        // `ensembl_on_primary_build`), with the same degenerate-span rule.
        if transcript_id.starts_with("ENS") {
            if let Some((_, tx)) = self.ensembl_on_primary_build(transcript_id, true) {
                let (min, max) = tx.genome_span()?;
                return (max > min).then_some((min, max));
            }
            return self
                .deferred_ensembl_mapper()?
                .transcript_genome_span(transcript_id);
        }
        None
    }

    /// Build-aware variant of [`transcript_genome_span`]: when `build`
    /// matches the primary build the cached side-table is used; otherwise
    /// the span is computed on demand from the alt-build view returned by
    /// [`get_transcript_on_build`]. Returns `None` if cdot has no
    /// alignment for the requested build (or the alignment has no exons).
    ///
    /// The alt-build branch folds the exon table on every call rather
    /// than caching like the primary side-table. This is an acceptable
    /// trade-off until profiling shows otherwise; for callers that
    /// routinely project alt-build inputs against a multi-build cdot it
    /// becomes a per-call O(exons) cost worth caching parallel to
    /// [`Self::transcript_genome_spans`].
    pub fn transcript_genome_span_on_build(
        &self,
        transcript_id: &str,
        build: &str,
    ) -> Option<(u64, u64)> {
        // Mirror the primary-vs-alt routing in `get_transcript_on_build`:
        // unknown primary build (bincode snapshot without the field) means
        // we only have `transcripts` to work with, so use the cached
        // primary-side span (#389 follow-up).
        let primary_matches = match self.primary_build.as_deref() {
            Some(pb) => pb == build,
            None => true,
        };
        if primary_matches {
            return self.transcript_genome_span(transcript_id);
        }
        let tx = self.get_transcript_on_build(transcript_id, build)?;
        let (min, max) = tx.genome_span()?;
        // Decline a degenerate span, matching the primary-build path
        // (`build_transcript_genome_spans` -> `bounds_of_archived`) so the two
        // build routes cannot disagree about a zero-width transcript.
        (max > min).then_some((min, max))
    }

    /// Build the per-transcript span side-table. Same single-pass shape as
    /// `build_query_index` so the two views can't disagree about what
    /// "transcript span" means.
    fn build_transcript_genome_spans(&self) -> FxHashMap<String, (u64, u64)> {
        let mut out = FxHashMap::with_capacity_and_hasher(self.primary_len(), Default::default());
        // Archive first, so an overlay entry below overwrites its shadowed
        // archived namesake. Bounds are folded straight from the archived exon
        // tables, so building this index does NOT materialize the corpus (#974).
        if let Some(archive) = &self.archive {
            for (acc, min, max) in archive.iter_exon_bounds() {
                out.insert(acc.to_string(), (min, max));
            }
        }
        for acc in self.transcripts.keys() {
            // Route the overlay branch through the same gate the archive branch
            // uses (`primary_exon_bounds` -> `bounds_of_archived`), so a
            // transcript whose exons fold to a degenerate span (`max <= min`) is
            // dropped on both paths. Otherwise the archive-backed and
            // JSON-loaded mappers disagree — `None` vs `Some((lo, lo))` — and
            // `project_single_inner` could decline a variant on one and project
            // it on the other.
            let Some((min, max)) = self.primary_exon_bounds(acc) else {
                // The overlay record shadows the archived one, so its declined
                // span must also drop the archived entry inserted above.
                // Otherwise `transcript_genome_span` keeps the archived extents
                // while `get_transcript` returns the degenerate overlay record.
                out.remove(acc);
                continue;
            };
            out.insert(acc.clone(), (min, max));
        }
        out
    }

    /// Construct the per-contig stab-query index. Called at most once per
    /// `CdotMapper` lifetime (until `add_transcript` invalidates the cache).
    ///
    /// SuperIntervals' intervals are end-inclusive (`[start, end]`). To
    /// preserve the old half-open `pos >= min && pos < max` semantics we
    /// insert `[min, max - 1]` and probe with `search_stabbed(pos)`.
    fn build_query_index(&self) -> FxHashMap<String, IntervalMap<u32>> {
        let mut by_contig: FxHashMap<String, IntervalMap<u32>> =
            FxHashMap::with_capacity_and_hasher(self.contig_index.len(), Default::default());
        for (contig, accessions) in &self.contig_index {
            let mut im: IntervalMap<u32> = IntervalMap::new();
            for (idx, acc) in accessions.iter().enumerate() {
                // Reads archived exon bounds in place when the transcript is
                // archive-only, so the stab index can be built without
                // materializing (and permanently caching) the corpus (#974).
                let Some((min, max)) = self.primary_exon_bounds(acc) else {
                    continue;
                };
                let (Ok(s), Ok(e)) = (i32::try_from(min), i32::try_from(max - 1)) else {
                    continue;
                };
                im.add(s, e, idx as u32);
            }
            im.build();
            by_contig.insert(contig.clone(), im);
        }
        by_contig
    }

    /// Construct the per-contig stab-query index for the non-primary builds,
    /// derived from [`Self::alt_build_transcripts`] and any deferred secondary
    /// builds registered via [`Self::defer_secondary_build`] (which are
    /// force-loaded here). Mirrors [`Self::build_query_index`] but groups by
    /// `(build, contig)` so a query on an alt-build contig can recover both the
    /// owning build and the accession.
    ///
    /// Because GRCh37 and GRCh38 contig accessions are distinct, no contig is
    /// claimed by two builds; the per-contig map is therefore unambiguous.
    ///
    /// **Merge semantics**: a single build (e.g. "GRCh37") can have transcripts
    /// in *both* the eager store (`self.alt_build_transcripts`) and in a deferred
    /// secondary mapper, potentially on the *same* contig.  The old two-pass
    /// approach (call `index_one_build` once for eager, once for deferred) used
    /// `HashMap::insert` which silently replaced the eager contig stab with the
    /// deferred one, discarding all eagerly-indexed accessions.  The fix below
    /// gathers all `(build, accession)` pairs across **both** stores first, then
    /// builds exactly one `AltBuildContigStab` per contig from the combined,
    /// sorted accession list.
    fn build_alt_build_query_index(&self) -> FxHashMap<String, AltBuildContigStab> {
        // Step 1 — collect (build, Vec<accession>) per contig from every source.
        // A contig maps to exactly one build — NC_*.10 = GRCh37, NC_*.11 =
        // GRCh38 — so first-seen wins; the debug_assert guards the invariant
        // in test builds.
        let mut contig_build: FxHashMap<String, String> = FxHashMap::default();
        let mut contig_accs: FxHashMap<String, Vec<String>> = FxHashMap::default();

        let mut add_transcripts = |build: &str, txs: &FxHashMap<String, CdotTranscript>| {
            for (acc, tx) in txs {
                let contig = &tx.contig;
                let existing = contig_build
                    .entry(contig.clone())
                    .or_insert_with(|| build.to_string());
                debug_assert_eq!(
                    existing.as_str(),
                    build,
                    "contig {contig} claimed by two builds"
                );
                contig_accs
                    .entry(contig.clone())
                    .or_default()
                    .push(acc.clone());
            }
        };

        // Eager store.
        for (build, transcripts) in &self.alt_build_transcripts {
            add_transcripts(build, transcripts);
        }

        // Deferred secondary builds. Collect the keys first to avoid holding a
        // borrow on `self.lazy_alt_mappers` while calling `deferred_alt_mapper`
        // (which also borrows `self`).
        let deferred: Vec<String> = self.lazy_alt_mappers.keys().cloned().collect();
        for build in &deferred {
            if let Some(sub) = self.deferred_alt_mapper(build) {
                if let Some(transcripts) = sub.alt_build_transcripts.get(build.as_str()) {
                    add_transcripts(build, transcripts);
                }
            }
        }

        // Step 2 — for every contig, sort the combined accession list and build
        // one IntervalMap.  To resolve a transcript's exons we need to look the
        // accession up in a transcript map.  A given accession may live in either
        // the eager store or the deferred sub-mapper; try both.
        let mut by_contig: FxHashMap<String, AltBuildContigStab> =
            FxHashMap::with_capacity_and_hasher(contig_accs.len(), Default::default());
        for (contig, mut accessions) in contig_accs {
            // Deterministic payload→accession mapping (HashMap iteration order
            // is random across runs; sort to stabilise the u32 index).
            accessions.sort();
            // An accession present in BOTH the eager alt-build view and the deferred sub-mapper
            // would appear twice in the combined list; dedup keeps the IntervalMap
            // payload->accession mapping 1:1.
            accessions.dedup();

            let build = contig_build
                .get(&contig)
                .expect("contig_build populated in same loop")
                .as_str();

            let eager_map = self.alt_build_transcripts.get(build);
            // Resolve the deferred sub-mapper (force-loading if needed).
            let deferred_map = self
                .deferred_alt_mapper(build)
                .and_then(|sub| sub.alt_build_transcripts.get(build));

            let mut im: IntervalMap<u32> = IntervalMap::new();
            for (idx, acc) in accessions.iter().enumerate() {
                // Look up the transcript in the eager store first, then deferred.
                let tx = eager_map
                    .and_then(|m| m.get(acc))
                    .or_else(|| deferred_map.and_then(|m| m.get(acc)));
                let Some(tx) = tx else {
                    continue;
                };
                if tx.exons.is_empty() {
                    continue;
                }
                let min = tx.exons.iter().map(|e| e[0]).min().unwrap();
                let max = tx.exons.iter().map(|e| e[1]).max().unwrap();
                if max <= min {
                    continue;
                }
                let (Ok(s), Ok(e)) = (i32::try_from(min), i32::try_from(max - 1)) else {
                    continue;
                };
                im.add(s, e, idx as u32);
            }
            im.build();
            by_contig.insert(
                contig,
                AltBuildContigStab {
                    build: build.to_string(),
                    accessions,
                    index: im,
                },
            );
        }
        by_contig
    }

    /// Get the number of transcripts loaded.
    pub fn transcript_count(&self) -> usize {
        self.primary_len()
    }

    /// Get all transcript accessions.
    pub fn transcript_ids(&self) -> impl Iterator<Item = &str> {
        self.primary_accessions()
    }

    /// All transcript `accession.version` keys known to this mapper, across the
    /// primary build **and** every layered non-primary build (e.g. GRCh37 in
    /// [`Self::alt_build_transcripts`]).
    ///
    /// Unlike [`Self::transcript_ids`] — which returns only the primary build's
    /// accessions — this also yields versions that exist only on a secondary
    /// build. That matters for callers keyed on "is this exact version known to
    /// cdot at all" rather than "is it placed on the primary build": a version
    /// present only on GRCh37 (e.g. `NM_002001.2`, which GRCh38 cdot superseded
    /// with `.3`/`.4`) still has a deposited mRNA sequence to fetch, so the
    /// version-aware backfill (#842/#802) treats it as in-cdot. The same
    /// accession may appear on multiple builds; callers that need uniqueness
    /// should dedup (the backfill collects into a `HashSet`).
    pub fn all_build_transcript_ids(&self) -> impl Iterator<Item = &str> {
        self.primary_accessions().chain(
            self.alt_build_transcripts
                .values()
                .flat_map(|by_acc| by_acc.keys().map(|s| s.as_str())),
        )
    }
}

impl Default for CdotMapper {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod issue_2352_par_y_consumer_tests {
    use super::*;

    mod phase7 {
        use super::*;

        #[rstest::rstest]
        fn phase8_recognized_tie_reduction_is_independent_of_candidate_order(
            #[values(false, true)] reverse: bool,
            #[values(false, true)] higher: bool,
        ) {
            let canonical = "ENST00000000001.2_PAR_Y";
            let padded = if higher {
                "ENST00000000001.03_PAR_Y"
            } else {
                "ENST00000000001.02_PAR_Y"
            };
            let candidates = if reverse {
                [padded, canonical]
            } else {
                [canonical, padded]
            };
            let winner = candidates
                .into_iter()
                .reduce(|current, candidate| {
                    if prefer_alternate_version(
                        (accession_version(candidate).unwrap(), candidate),
                        (accession_version(current).unwrap(), current),
                        accession_base(Y_BASE),
                    ) {
                        candidate
                    } else {
                        current
                    }
                })
                .unwrap();
            assert_eq!(winner, if higher { padded } else { canonical });
        }

        #[rstest::rstest]
        #[case::ordinary(["NM_CONTROL.02", "NM_CONTROL.2"])]
        #[case::opaque(["ENST00000000001_PAR_Y.02", "ENST00000000001_PAR_Y.2"])]
        fn phase8_legacy_equal_version_reduction_prefers_the_canonical_spelling(
            #[case] candidates: [&str; 2],
            #[values(false, true)] reverse: bool,
        ) {
            // Legacy ties follow the canonical-spelling rule from #2303 (the
            // shortest key), in either candidate order; a higher version wins.
            let [first, second] = if reverse {
                [candidates[1], candidates[0]]
            } else {
                candidates
            };
            let canonical = candidates[1];
            let winner = if prefer_alternate_version((2, second), (2, first), accession_base(first))
            {
                second
            } else {
                first
            };
            assert_eq!(winner, canonical);
            assert!(prefer_alternate_version(
                (3, first),
                (2, second),
                accession_base(first)
            ));
            assert!(prefer_alternate_version(
                (3, second),
                (2, first),
                accession_base(first)
            ));
        }

        fn family(
            stable: u64,
            higher: bool,
            reverse: bool,
        ) -> (CdotMapper, String, String, String) {
            let canonical = format!("ENST{stable:011}.2_PAR_Y");
            let padded = format!("ENST{stable:011}.0{}_PAR_Y", if higher { 3 } else { 2 });
            let mut value: serde_json::Value =
                serde_json::from_str(&cdot_json(&[&canonical, &padded])).unwrap();
            value["transcripts"][&canonical]["gene_name"] = serde_json::json!("canonical-marker");
            value["transcripts"][&padded]["gene_name"] = serde_json::json!("padded-marker");
            let json = value.to_string();
            let mut mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
            let alt = mapper.alt_build_transcripts.get_mut("GRCh37").unwrap();
            let canonical_tx = alt.remove(&canonical).unwrap();
            let padded_tx = alt.remove(&padded).unwrap();
            if reverse {
                alt.insert(padded.clone(), padded_tx);
                alt.insert(canonical.clone(), canonical_tx);
            } else {
                alt.insert(canonical.clone(), canonical_tx);
                alt.insert(padded.clone(), padded_tx);
            }
            (mapper, json, canonical, padded)
        }

        fn backend(
            mapper: CdotMapper,
            json: &str,
            mode: &str,
            dir: &std::path::Path,
        ) -> CdotMapper {
            match mode {
                "cold" => mapper,
                "bin" => {
                    let path = dir.join("metadata.bin");
                    mapper.to_bincode_file(&path).unwrap();
                    CdotMapper::from_bincode_file(path).unwrap()
                }
                "rkyv" => {
                    let path = dir.join("metadata.rkyv");
                    mapper.to_rkyv_file(&path).unwrap();
                    CdotMapper::from_rkyv_file(path).unwrap()
                }
                "deferred" => {
                    let path = dir.join("metadata.json");
                    std::fs::write(&path, json).unwrap();
                    let mut root = mapper;
                    root.alt_build_transcripts.clear();
                    root.defer_secondary_build("GRCh37", path);
                    root
                }
                _ => unreachable!(),
            }
        }

        fn assert_record(
            hit: Option<(&str, &CdotTranscript)>,
            key: &str,
            marker: &str,
            build: &str,
        ) {
            let (actual_key, tx) = hit.expect("resolved raw key and metadata");
            assert_eq!(actual_key, key, "{build}");
            assert_eq!(tx.gene_name.as_deref(), Some(marker), "{build}: {key}");
            assert_eq!(
                tx.contig,
                if build == "GRCh38" {
                    "NC_000024.10"
                } else {
                    "NC_000024.9"
                }
            );
        }

        #[rstest::rstest]
        fn equal_and_higher_padding_keep_key_and_record_in_every_backend(
            #[values("cold", "bin", "rkyv", "deferred")] mode: &str,
            #[values("GRCh38", "GRCh37")] build: &str,
            #[values(false, true)] higher: bool,
            #[values(false, true)] reverse: bool,
        ) {
            // Exercise both insertion orders without changing the comparator.
            for stable in 1..=64 {
                let (mapper, json, canonical, padded) = family(stable, higher, reverse);
                let dir = tempfile::tempdir().unwrap();
                let mapper = backend(mapper, &json, mode, dir.path());
                let (winner, marker) = if higher {
                    (&padded, "padded-marker")
                } else {
                    (&canonical, "canonical-marker")
                };
                for query in [
                    format!("ENST{stable:011}_PAR_Y"),
                    format!("ENST{stable:011}.1_PAR_Y"),
                ] {
                    assert_record(
                        mapper.get_transcript_on_build_with_key(&query, build),
                        winner,
                        marker,
                        build,
                    );
                }
                // Exact keys win regardless of whether padding is safe to render.
                assert_record(
                    mapper.get_transcript_on_build_with_key(&canonical, build),
                    &canonical,
                    "canonical-marker",
                    build,
                );
                assert_record(
                    mapper.get_transcript_on_build_with_key(&padded, build),
                    &padded,
                    "padded-marker",
                    build,
                );
                if build == "GRCh38" {
                    assert_record(
                        mapper.get_transcript_with_key(&format!("ENST{stable:011}_PAR_Y")),
                        winner,
                        marker,
                        build,
                    );
                }
            }
        }

        #[rstest::rstest]
        fn padded_only_key_survives_archived_primary_and_alternate(
            #[values("cold", "bin", "rkyv", "deferred")] mode: &str,
            #[values("GRCh38", "GRCh37")] build: &str,
        ) {
            let padded = "ENST00000000001.02_PAR_Y";
            let mut value: serde_json::Value = serde_json::from_str(&cdot_json(&[padded])).unwrap();
            value["transcripts"][padded]["gene_name"] = serde_json::json!("padded-only-marker");
            let json = value.to_string();
            let mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
            let dir = tempfile::tempdir().unwrap();
            let mapper = backend(mapper, &json, mode, dir.path());
            assert_record(
                mapper.get_transcript_on_build_with_key(Y_BASE, build),
                padded,
                "padded-only-marker",
                build,
            );
            if build == "GRCh38" {
                assert_record(
                    mapper.get_transcript_with_key(Y_BASE),
                    padded,
                    "padded-only-marker",
                    build,
                );
            }
        }

        #[rstest::rstest]
        fn deferred_ensembl_returns_loaded_key_not_requested_selector(
            #[values("json", "bin", "rkyv")] mode: &str,
        ) {
            let padded = "ENST00000000001.02_PAR_Y";
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join(format!("ensembl.{mode}"));
            let mut value: serde_json::Value = serde_json::from_str(&cdot_json(&[padded])).unwrap();
            value["transcripts"][padded]["gene_name"] = serde_json::json!("deferred-marker");
            let json = value.to_string();
            let source = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
            match mode {
                "json" => std::fs::write(&path, json).unwrap(),
                "bin" => source.to_bincode_file(&path).unwrap(),
                "rkyv" => source.to_rkyv_file(&path).unwrap(),
                _ => unreachable!(),
            }
            let mut root = CdotMapper::new();
            root.defer_ensembl_primary_merge(path);
            assert!(root.get_transcript_with_key("NM_ABSENT.1").is_none());
            assert!(!root.deferred_ensembl_loaded());
            assert_record(
                root.get_transcript_with_key(Y_BASE),
                padded,
                "deferred-marker",
                "GRCh38",
            );
            assert!(root.deferred_ensembl_loaded());
            assert_record(
                root.get_transcript_on_build_with_key(Y_BASE, "GRCh38"),
                padded,
                "deferred-marker",
                "GRCh38",
            );
            assert_record(
                root.get_transcript_on_build_with_key(padded, "GRCh38"),
                padded,
                "deferred-marker",
                "GRCh38",
            );
        }
    }

    const X: &str = "ENST00000000001.100";
    const Y2: &str = "ENST00000000001.2_PAR_Y";
    const Y10: &str = "ENST00000000001.10_PAR_Y";
    const Y_BASE: &str = "ENST00000000001_PAR_Y";
    const Y_MISSING_VERSION: &str = "ENST00000000001.1_PAR_Y";

    /// Distinct gene labels are independent witnesses for which record won.
    fn cdot_json(ids: &[&str]) -> String {
        let mut transcripts = serde_json::Map::new();
        for id in ids {
            transcripts.insert(
                (*id).to_string(),
                serde_json::json!({
                    "gene_name": id,
                    "start_codon": 0,
                    "stop_codon": 9,
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000024.10", "strand": "+",
                            "exons": [[100, 109, 1, 0, 9, "M9"]]
                        },
                        "GRCh37": {
                            "contig": "NC_000024.9", "strand": "+",
                            "exons": [[200, 209, 1, 0, 9, "M9"]]
                        }
                    }
                }),
            );
        }
        serde_json::json!({"transcripts": transcripts}).to_string()
    }

    fn mapper(ids: &[&str]) -> CdotMapper {
        CdotMapper::from_reader_with_build(cdot_json(ids).as_bytes(), "GRCh38").unwrap()
    }

    fn assert_ranked_lookup(mapper: &CdotMapper, build: &str) {
        for query in [Y_BASE, Y_MISSING_VERSION] {
            let tx = mapper.get_transcript_on_build(query, build).unwrap();
            assert_eq!(tx.gene_name.as_deref(), Some(Y10), "{build}: {query}");
            assert_eq!(
                tx.contig,
                if build == "GRCh38" {
                    "NC_000024.10"
                } else {
                    "NC_000024.9"
                }
            );
        }
        let x = mapper
            .get_transcript_on_build("ENST00000000001", build)
            .unwrap();
        assert_eq!(x.gene_name.as_deref(), Some(X));
        assert_eq!(
            mapper
                .get_transcript_on_build(Y2, build)
                .unwrap()
                .gene_name
                .as_deref(),
            Some(Y2),
            "exact version takes precedence over latest-version fallback"
        );
        assert!(mapper
            .get_transcript_on_build_exact(Y_MISSING_VERSION, build)
            .is_none());
    }

    #[test]
    fn primary_fallback_refuses_cross_twin_identity() {
        for (stored, missing) in [(X, Y_MISSING_VERSION), (Y2, X)] {
            let mapper = mapper(&[stored]);
            assert!(
                mapper.get_transcript(missing).is_none(),
                "{stored} -> {missing}"
            );
        }
    }

    #[test]
    fn alternate_build_fallback_refuses_cross_twin_identity() {
        for (stored, missing) in [(X, Y_MISSING_VERSION), (Y2, X)] {
            let mapper = mapper(&[stored]);
            assert!(
                mapper.get_transcript_on_build(missing, "GRCh37").is_none(),
                "{stored} -> {missing}"
            );
        }
    }

    #[test]
    fn primary_fallback_ranks_y_numerically_and_keeps_x_independent() {
        assert_ranked_lookup(&mapper(&[Y2, Y10, X]), "GRCh38");
    }

    #[test]
    fn alternate_build_fallback_ranks_y_numerically_and_keeps_x_independent() {
        assert_ranked_lookup(&mapper(&[Y2, Y10, X]), "GRCh37");
    }

    #[test]
    fn availability_does_not_claim_builds_from_other_twin() {
        for (stored, missing) in [(X, Y_MISSING_VERSION), (Y2, X)] {
            let mapper = mapper(&[stored]);
            assert!(
                mapper.available_builds_for(missing).is_empty(),
                "{stored} -> {missing}"
            );
        }
    }

    #[test]
    fn availability_finds_bare_y_in_both_builds() {
        let mapper = mapper(&[Y2, Y10]);
        let mut builds = mapper.available_builds_for(Y_BASE);
        builds.sort();
        assert_eq!(builds, vec!["GRCh37", "GRCh38"]);
    }

    #[test]
    fn bincode_roundtrip_keeps_y_index_and_numeric_ranking() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("cdot.bin");
        mapper(&[Y2, Y10, X]).to_bincode_file(&path).unwrap();
        let loaded = CdotMapper::from_bincode_file(&path).unwrap();
        for build in ["GRCh38", "GRCh37"] {
            assert_ranked_lookup(&loaded, build);
        }
    }

    #[test]
    fn rkyv_roundtrip_keeps_y_index_and_numeric_ranking() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("cdot.rkyv");
        mapper(&[Y2, Y10, X]).to_rkyv_file(&path).unwrap();
        let loaded = CdotMapper::from_rkyv_file(&path).unwrap();
        for build in ["GRCh38", "GRCh37"] {
            assert_ranked_lookup(&loaded, build);
        }
    }

    #[test]
    fn legacy_sibling_caches_rebuild_from_json_without_stale_bincode_promotion() {
        let dir = tempfile::tempdir().unwrap();
        let json_path = dir.path().join("cdot.json");
        let bin_path = dir.path().join("cdot.bin");
        let rkyv_path = dir.path().join("cdot.rkyv");
        std::fs::write(&json_path, cdot_json(&[Y2, Y10, X])).unwrap();
        write_legacy_bincode(&bin_path);
        write_legacy_rkyv(&rkyv_path);

        let (loaded, source) = CdotMapper::load_with_source(&json_path).unwrap();
        assert_eq!(source, CdotLoadSource::JsonFallback);
        for build in ["GRCh38", "GRCh37"] {
            assert_ranked_lookup(&loaded, build);
        }
        assert!(!CdotMapper::bincode_is_current(&bin_path));
        assert!(CdotMapper::rkyv_is_current(&rkyv_path));
        let (warm, source) = CdotMapper::load_with_source(&json_path).unwrap();
        assert_eq!(source, CdotLoadSource::Archive);
        for build in ["GRCh38", "GRCh37"] {
            assert_ranked_lookup(&warm, build);
        }
    }

    #[test]
    fn alternate_build_matcher_preserves_ordinary_and_opaque_version_policies() {
        for key in ["NM_TEST.2", "NM_TEST.bad", "NM_TEST.2.extra"] {
            assert!(versioned_base_matches(key, accession_base("NM_TEST")));
        }
        for key in ["NM_TEST", "NM_TESTER.2", "NM_OTHER.2"] {
            assert!(!versioned_base_matches(key, accession_base("NM_TEST")));
        }
        assert!(versioned_base_matches(Y10, accession_base(Y_BASE)));
        assert!(!versioned_base_matches(Y_BASE, accession_base(Y_BASE)));
        assert!(!versioned_base_matches(
            Y10,
            accession_base("ENST00000000001")
        ));
        assert!(!versioned_base_matches(X, accession_base(Y_BASE)));
        assert_eq!(accession_version("custom.2.extra"), Some(2));
        assert_eq!(accession_version("custom.bad.2"), None);
    }

    mod phase3 {
        use super::*;

        const OPAQUE: &str = "ENST00000000001_PAR_Y.100";
        const OPAQUE_MISSING: &str = "ENST00000000001_PAR_Y.99";

        fn assert_mixed_identity(mapper: &CdotMapper, build: &str) {
            for query in [Y_BASE, Y_MISSING_VERSION, Y2] {
                let tx = mapper.get_transcript_on_build(query, build).unwrap();
                assert_eq!(tx.gene_name.as_deref(), Some(Y2), "{build}: {query}");
            }
            for query in [OPAQUE, OPAQUE_MISSING] {
                let tx = mapper.get_transcript_on_build(query, build).unwrap();
                assert_eq!(tx.gene_name.as_deref(), Some(OPAQUE), "{build}: {query}");
            }
        }

        #[test]
        fn primary_index_keeps_recognized_y_beside_higher_opaque_version() {
            assert_mixed_identity(&mapper(&[Y2, OPAQUE]), "GRCh38");
        }

        #[test]
        fn alternate_build_keeps_recognized_y_beside_higher_opaque_version() {
            assert_mixed_identity(&mapper(&[Y2, OPAQUE]), "GRCh37");
        }

        #[test]
        fn missing_recognized_y_does_not_resolve_opaque_metadata_on_either_build() {
            let mapper = mapper(&[OPAQUE]);
            for build in ["GRCh38", "GRCh37"] {
                assert_eq!(
                    mapper
                        .get_transcript_on_build(OPAQUE, build)
                        .unwrap()
                        .gene_name
                        .as_deref(),
                    Some(OPAQUE)
                );
                for query in [Y_BASE, Y_MISSING_VERSION] {
                    assert!(
                        mapper.get_transcript_on_build(query, build).is_none(),
                        "{build}: recognized {query} resolved opaque metadata"
                    );
                }
            }
        }

        #[test]
        fn availability_does_not_claim_recognized_y_from_opaque_metadata() {
            let mapper = mapper(&[OPAQUE]);
            for query in [Y_BASE, Y_MISSING_VERSION] {
                assert!(mapper.available_builds_for(query).is_empty(), "{query}");
            }
            let mut builds = mapper.available_builds_for(OPAQUE);
            builds.sort();
            assert_eq!(builds, vec!["GRCh37", "GRCh38"]);
        }

        #[test]
        fn bincode_roundtrip_preserves_recognized_versus_opaque_identity() {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("mixed.bin");
            mapper(&[Y2, OPAQUE]).to_bincode_file(&path).unwrap();
            let loaded = CdotMapper::from_bincode_file(&path).unwrap();
            for build in ["GRCh38", "GRCh37"] {
                assert_mixed_identity(&loaded, build);
            }
        }

        #[test]
        fn rkyv_roundtrip_preserves_recognized_versus_opaque_identity() {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("mixed.rkyv");
            mapper(&[Y2, OPAQUE]).to_rkyv_file(&path).unwrap();
            let loaded = CdotMapper::from_rkyv_file(&path).unwrap();
            for build in ["GRCh38", "GRCh37"] {
                assert_mixed_identity(&loaded, build);
            }
        }

        // Freeze the schema-5 wire layouts, not the future runtime index type.
        #[derive(serde::Serialize)]
        struct Schema5Bincode<'a> {
            transcripts: HashMap<&'a String, CdotTranscriptSnapshotRef<'a>>,
            contig_index: &'a FxHashMap<String, Vec<String>>,
            contig_alias_to_canonical: &'a FxHashMap<String, String>,
            base_to_versioned: HashMap<&'a str, &'a str>,
            lrg_to_refseq: &'a FxHashMap<String, String>,
            primary_build: Option<&'a str>,
            alt_build_transcripts:
                HashMap<&'a String, HashMap<&'a String, CdotTranscriptSnapshotRef<'a>>>,
        }

        #[derive(rkyv::Archive, rkyv::Serialize)]
        struct Schema5Rkyv {
            format_version: u32,
            transcripts: HashMap<String, rkyv_cache::RkyvTx>,
            contig_index: HashMap<String, Vec<String>>,
            contig_alias_to_canonical: HashMap<String, String>,
            base_to_versioned: HashMap<String, String>,
            lrg_to_refseq: HashMap<String, String>,
            primary_build: Option<String>,
            alt_build_transcripts: HashMap<String, HashMap<String, rkyv_cache::RkyvTx>>,
        }

        pub(super) fn write_old_bincode<'a>(
            path: &Path,
            mapper: &'a CdotMapper,
            version: u32,
            index: HashMap<&'a str, &'a str>,
        ) {
            let snapshot = Schema5Bincode {
                transcripts: mapper
                    .transcripts
                    .iter()
                    .map(|(k, v)| (k, v.into()))
                    .collect(),
                contig_index: &mapper.contig_index,
                contig_alias_to_canonical: &mapper.contig_alias_to_canonical,
                base_to_versioned: index,
                lrg_to_refseq: &mapper.lrg_to_refseq,
                primary_build: mapper.primary_build.as_deref(),
                alt_build_transcripts: mapper
                    .alt_build_transcripts
                    .iter()
                    .map(|(build, txs)| (build, txs.iter().map(|(k, v)| (k, v.into())).collect()))
                    .collect(),
            };
            let mut bytes = CDOT_BINCODE_MAGIC.to_vec();
            bytes.extend_from_slice(&version.to_le_bytes());
            bincode::options()
                .with_fixint_encoding()
                .serialize_into(&mut bytes, &snapshot)
                .unwrap();
            std::fs::write(path, bytes).unwrap();
        }

        #[test]
        fn schema5_bincode_colliding_index_is_rejected_directly() {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("schema5.bin");
            let mapper = mapper(&[Y2, OPAQUE]);
            write_old_bincode(&path, &mapper, 5, HashMap::from([(Y_BASE, OPAQUE)]));
            assert!(!CdotMapper::bincode_is_current(&path));
            assert!(CdotMapper::from_bincode_file(&path).is_err());
        }

        pub(super) fn write_old_rkyv(
            path: &Path,
            mapper: &CdotMapper,
            version: u32,
            index: HashMap<String, String>,
        ) {
            let tx_map =
                |txs: &FxHashMap<String, CdotTranscript>| -> HashMap<String, rkyv_cache::RkyvTx> {
                    txs.iter()
                        .map(|(k, tx)| (k.clone(), rkyv_cache::tx_to_rkyv(tx)))
                        .collect()
                };
            let snapshot = Schema5Rkyv {
                format_version: version,
                transcripts: tx_map(&mapper.transcripts),
                contig_index: mapper
                    .contig_index
                    .iter()
                    .map(|(k, v)| (k.clone(), v.clone()))
                    .collect(),
                contig_alias_to_canonical: mapper
                    .contig_alias_to_canonical
                    .iter()
                    .map(|(k, v)| (k.clone(), v.clone()))
                    .collect(),
                base_to_versioned: index,
                lrg_to_refseq: mapper
                    .lrg_to_refseq
                    .iter()
                    .map(|(k, v)| (k.clone(), v.clone()))
                    .collect(),
                primary_build: mapper.primary_build.clone(),
                alt_build_transcripts: mapper
                    .alt_build_transcripts
                    .iter()
                    .map(|(build, txs)| (build.clone(), tx_map(txs)))
                    .collect(),
            };
            let bytes = rkyv::to_bytes::<rkyv::rancor::Error>(&snapshot).unwrap();
            std::fs::write(path, &bytes).unwrap();
        }

        #[test]
        fn schema5_rkyv_colliding_index_is_rejected_directly() {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("schema5.rkyv");
            let mapper = mapper(&[Y2, OPAQUE]);
            write_old_rkyv(
                &path,
                &mapper,
                5,
                HashMap::from([(Y_BASE.to_string(), OPAQUE.to_string())]),
            );
            assert!(!CdotMapper::rkyv_is_current(&path));
            assert!(CdotMapper::from_rkyv_file(&path).is_err());
        }

        #[rstest::rstest]
        #[case::bincode("bin")]
        #[case::rkyv("rkyv")]
        fn schema5_sibling_cache_recovers_through_json(#[case] extension: &str) {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("cdot.json");
            let mut records = serde_json::Map::new();
            for id in [Y2, OPAQUE] {
                records.insert(id.to_string(), serde_json::json!({
                    "gene_name": id, "start_codon": 0, "stop_codon": 9,
                    "genome_builds": {
                        "GRCh38": {"contig": "NC_000024.10", "strand": "+", "exons": [[999, 1008, 1, 1, 9, "M9"]]},
                        "GRCh37": {"contig": "NC_000024.9", "strand": "+", "exons": [[999, 1008, 1, 1, 9, "M9"]]}
                    }
                }));
            }
            std::fs::write(
                &path,
                serde_json::json!({"transcripts": records}).to_string(),
            )
            .unwrap();
            let cache = path.with_extension(extension);
            let stale = mapper(&[Y2, OPAQUE]);
            match extension {
                "bin" => write_old_bincode(&cache, &stale, 5, HashMap::from([(Y_BASE, OPAQUE)])),
                "rkyv" => write_old_rkyv(
                    &cache,
                    &stale,
                    5,
                    HashMap::from([(Y_BASE.to_string(), OPAQUE.to_string())]),
                ),
                _ => unreachable!(),
            }
            assert!(
                std::fs::metadata(&cache).unwrap().modified().unwrap()
                    >= std::fs::metadata(&path).unwrap().modified().unwrap(),
                "the stale schema must be considered by the cache freshness gate"
            );
            let (loaded, source) = CdotMapper::load_with_source(&path).unwrap();
            assert_eq!(source, CdotLoadSource::JsonFallback);
            for build in ["GRCh38", "GRCh37"] {
                assert_mixed_identity(&loaded, build);
            }
            let (reloaded, source) = CdotMapper::load_with_source(&path).unwrap();
            assert_eq!(source, CdotLoadSource::Archive);
            for build in ["GRCh38", "GRCh37"] {
                assert_mixed_identity(&reloaded, build);
            }
        }
    }

    fn write_legacy_bincode(path: &Path) {
        let mapper = mapper(&[Y2, Y10, X]);
        // Preserve the schema-4 wire layout and its original colliding index.
        phase3::write_old_bincode(path, &mapper, 4, HashMap::from([("ENST00000000001", X)]));
    }

    #[test]
    fn legacy_bincode_index_is_rejected_directly() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("legacy.bin");
        write_legacy_bincode(&path);
        assert!(!CdotMapper::bincode_is_current(&path));
        assert!(CdotMapper::from_bincode_file(&path).is_err());
    }

    fn write_legacy_rkyv(path: &Path) {
        phase3::write_old_rkyv(
            path,
            &mapper(&[Y2, Y10, X]),
            4,
            HashMap::from([("ENST00000000001".to_string(), X.to_string())]),
        );
    }

    #[test]
    fn legacy_rkyv_index_is_rejected_directly() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("legacy.rkyv");
        write_legacy_rkyv(&path);
        assert!(!CdotMapper::rkyv_is_current(&path));
        assert!(CdotMapper::from_rkyv_file(&path).is_err());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lrg_transcript_for_parent_base_insensitive_and_scoped() {
        let mut cdot = CdotMapper::new();
        // LRG file carries .1; cdot/fan-out query .3 — must still match on base.
        cdot.insert_lrg_mapping("LRG_24t1".to_string(), "NM_001114101.1".to_string());
        cdot.insert_lrg_mapping("LRG_24t2".to_string(), "NM_172369.2".to_string());
        cdot.insert_lrg_mapping("LRG_1t1".to_string(), "NM_000079.3".to_string());

        // Version-insensitive base match, scoped to the parent:
        assert_eq!(
            cdot.lrg_transcript_for_parent("LRG_24", "NM_001114101.3")
                .as_deref(),
            Some("LRG_24t1")
        );
        assert_eq!(
            cdot.lrg_transcript_for_parent("LRG_24", "NM_172369.5")
                .as_deref(),
            Some("LRG_24t2")
        );
        // A transcript not hosted by LRG_24 → miss (graceful):
        assert_eq!(
            cdot.lrg_transcript_for_parent("LRG_24", "NM_001347619.2"),
            None
        );
        // Scoping: LRG_1's transcript is not returned under parent LRG_24:
        assert_eq!(
            cdot.lrg_transcript_for_parent("LRG_24", "NM_000079.3"),
            None
        );
    }

    /// #742 regression: a 2-exon minus-strand transcript loaded from raw cdot
    /// JSON (genome 0-based, cdna 1-based — the real cdot convention) maps the
    /// exon-interior, exon-last, and next-exon-first coding bases to the correct
    /// 1-based genomic coordinates. Pre-fix, the last cdna base of an exon
    /// mis-mapped (off by one) and the first base of the next exon declined.
    ///
    /// NM_012459.2 (TIMM8B, GRCh38, NC_000011.10, minus): start_codon=30, exon B
    /// (5') cdna 1..159 = genome 0-based [112086639,112086798), exon A (3') cdna
    /// 160..822 = genome 0-based [112084799,112085462). c.N → tx (cdna) → genome.
    #[test]
    fn cdot_exon_junction_maps_to_correct_genomic_coords_issue_742() {
        use crate::data::mapping::CoordinateMapper;
        let json = r#"
        {
            "transcripts": {
                "NM_012459.2": {
                    "gene_name": "TIMM8B",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000011.10",
                            "strand": "-",
                            "exons": [
                                [112084799, 112085462, 1, 160, 822, "M663"],
                                [112086639, 112086798, 0, 1, 159, "M159"]
                            ]
                        }
                    },
                    "start_codon": 30,
                    "stop_codon": 327
                }
            }
        }
        "#;
        let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
        let tx = cdot.get_transcript("NM_012459.2").unwrap();
        assert_eq!(tx.cds_start, Some(30), "cds_start must survive loading");
        // Exons load in the HGVS convention: genome 1-based, tx 0-based half-open.
        assert_eq!(tx.exons[0], [112086640, 112086799, 0, 159]); // exon B (sorted first)
        assert_eq!(tx.exons[1], [112084800, 112085463, 159, 822]); // exon A

        let mapper = CoordinateMapper::new(cdot);
        let g = |base: i64| {
            mapper
                .cds_to_genome(
                    "NM_012459.2",
                    &CdsPos {
                        base,
                        offset: None,
                        utr3: false,
                        special: None,
                    },
                )
                .unwrap()
                .variant
                .base
        };
        assert_eq!(g(5), 112086764, "c.5 (interior)"); // unchanged by the fix
        assert_eq!(g(127), 112086642, "c.127 (interior)");
        assert_eq!(g(128), 112086641, "c.128 (interior)");
        assert_eq!(g(129), 112086640, "c.129 (last cdna base of exon B)"); // was off-by-one
        assert_eq!(g(130), 112085462, "c.130 (first cdna base of exon A)"); // was a decline
    }

    /// A real cdot-0.2.32 GRCh38 record, plus strand, two contiguous exons.
    ///
    /// `NM_000015.3` (NAT2, MANE Select). Raw genomic CDS `[18400003, 18400876)`;
    /// the record's own `start_codon`/`stop_codon` are 70 and 943.
    const NAT2_PLUS_STRAND_CDOT: &str = r#"{
        "transcripts": {
            "NM_000015.3": {
                "gene_name": "NAT2",
                "protein": "NP_000006.2",
                "genome_builds": {
                    "GRCh38": {
                        "contig": "NC_000008.11",
                        "strand": "+",
                        "cds_start": 18400003,
                        "cds_end": 18400876,
                        "exons": [
                            [18391281, 18391345, 0, 1, 64, null],
                            [18399997, 18401218, 1, 65, 1285, null]
                        ]
                    }
                }
            }
        }
    }"#;

    /// A real cdot-0.2.32 GRCh38 record, minus strand, two contiguous exons.
    ///
    /// `NM_000025.3` (ADRB3, MANE Select). Raw genomic CDS `[37964217, 37966469)`;
    /// the record's own `start_codon`/`stop_codon` are 130 and 1357.
    const ADRB3_MINUS_STRAND_CDOT: &str = r#"{
        "transcripts": {
            "NM_000025.3": {
                "gene_name": "ADRB3",
                "protein": "NP_000016.1",
                "genome_builds": {
                    "GRCh38": {
                        "contig": "NC_000008.11",
                        "strand": "-",
                        "cds_start": 37964217,
                        "cds_end": 37966469,
                        "exons": [
                            [37962989, 37964239, 1, 1336, 2585, null],
                            [37965264, 37966599, 0, 1, 1335, null]
                        ]
                    }
                }
            }
        }
    }"#;

    /// cdot's raw genomic `cds_end` is 0-based **exclusive**, so the genomic-CDS
    /// fallback maps it as-is rather than `+ 1`.
    ///
    /// `RawGenomeBuild::cds_end`'s doc comment said "exclusive" while the
    /// arithmetic beneath it mapped `g_end + 1` and then added a further `+ 1` —
    /// which is only correct if the raw value is inclusive. Real cdot settles it
    /// for the doc comment; this test pins that answer so the contradiction
    /// cannot re-open.
    ///
    /// **The evidence, from cdot-0.2.32 GRCh38 and the prepared reference's
    /// transcript FASTA.** Slicing the real transcript sequence with each
    /// reading, on the two records above:
    ///
    /// | record | reading | CDS slice | length | %3 | first | last |
    /// |---|---|---|---|---|---|---|
    /// | `NM_000015.3` (+) | `g_end + 1` | `[70, 944)` | 874 | 1 | `ATG` | `AGA` |
    /// | `NM_000015.3` (+) | `g_end`     | `[70, 943)` | 873 | 0 | `ATG` | `TAG` |
    /// | `NM_000025.3` (-) | `g_end + 1` | `[129, 1357)` | 1228 | 1 | `GAT` | `TAG` |
    /// | `NM_000025.3` (-) | `g_end`     | `[130, 1357)` | 1227 | 0 | `ATG` | `TAG` |
    ///
    /// Only the `g_end` reading yields a whole number of codons opening on `ATG`
    /// and closing on a stop, and its lengths are the ones the proteins require
    /// (`NP_000006.2` is 290 aa = 873/3 - 1; `NP_000016.1` is 408 aa
    /// = 1227/3 - 1). The defect is strand-symmetric rather than confined to
    /// `cds_end`: the endpoint mapped one base too far is whichever comes later
    /// in transcript order, so on the plus strand `cds_end` overshoots the stop
    /// codon and on the minus strand `cds_start` undershoots the ATG. Either way
    /// the CDS is one base too long, which is why `% 3` is the sharpest census.
    ///
    /// Replayed over every GRCh38 build: with `g_end + 1` the mapped CDS length
    /// is not divisible by three for 354,187 of 355,590 RefSeq coding builds and
    /// 253,433 of 266,774 Ensembl ones; with `g_end` it agrees with the record's
    /// own `start_codon`/`stop_codon` for 354,504 RefSeq and all 266,774 Ensembl
    /// builds. (The RefSeq residue is `genomic_to_tx_pos` not being CIGAR-aware,
    /// which is a separate question and untouched here.)
    #[test]
    fn genomic_cds_fallback_reads_raw_cds_end_as_exclusive() {
        for (accession, json, expected) in [
            ("NM_000015.3", NAT2_PLUS_STRAND_CDOT, (70u64, 943u64)),
            ("NM_000025.3", ADRB3_MINUS_STRAND_CDOT, (130, 1357)),
        ] {
            let label = accession;
            let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38")
                .unwrap_or_else(|e| panic!("{label} fixture should parse: {e}"));
            let tx = cdot
                .get_transcript(accession)
                .unwrap_or_else(|| panic!("{label} should load"));

            assert_eq!(
                (tx.cds_start, tx.cds_end),
                (Some(expected.0), Some(expected.1)),
                "{label}: the genomic-CDS fallback must reproduce the record's own \
                 start_codon/stop_codon. Reading the raw cds_end as inclusive \
                 (mapping `g_end + 1`) yields a CDS one base too long."
            );

            let cds_length = tx.cds_length().expect("CDS is defined");
            assert_eq!(
                cds_length % 3,
                0,
                "{label}: a coding CDS must be a whole number of codons, got {cds_length}"
            );
        }
    }

    /// The genomic-CDS fallback and the `start_codon`/`stop_codon` branch must
    /// agree on a record that could take either.
    ///
    /// `from_genome_build` prefers the codon fields and reaches the genomic CDS
    /// only when a record carries neither — which no build in cdot-0.2.32
    /// GRCh38 does (0 of 482,519 RefSeq and 0 of 574,584 Ensembl), so the
    /// fallback is currently unreachable on real data and nothing else in the
    /// suite covers it. Deleting the codon fields from a real record is what
    /// makes it reachable while keeping a known-correct answer to check against:
    /// the deleted values themselves.
    #[test]
    fn genomic_cds_fallback_agrees_with_the_start_stop_codon_branch() {
        for (accession, json, codons) in [
            ("NM_000015.3", NAT2_PLUS_STRAND_CDOT, (70u64, 943u64)),
            ("NM_000025.3", ADRB3_MINUS_STRAND_CDOT, (130, 1357)),
        ] {
            let label = accession;
            // Re-attach the codon fields the fixtures deliberately omit, so the
            // same record loads down the *other* branch.
            let with_codons = json.replacen(
                "\"genome_builds\"",
                &format!(
                    "\"start_codon\": {}, \"stop_codon\": {}, \"genome_builds\"",
                    codons.0, codons.1
                ),
                1,
            );

            let load = |src: &str| {
                let cdot = CdotMapper::from_reader_with_build(src.as_bytes(), "GRCh38")
                    .unwrap_or_else(|e| panic!("{label} fixture should parse: {e}"));
                let tx = cdot.get_transcript(accession).expect("transcript loads");
                (tx.cds_start, tx.cds_end)
            };

            assert_eq!(
                load(json),
                load(&with_codons),
                "{label}: the genomic-CDS fallback must agree with the \
                 start_codon/stop_codon branch on the same record"
            );
        }
    }

    /// Two-exon raw cdot JSON with a 40-base transcript-coordinate hole between
    /// the exons (exon 1 ends at cdna 100, exon 2 starts at cdna 141), carrying
    /// the given `start_codon`/`stop_codon`. Genomic bounds are arbitrary but
    /// well-formed; only the transcript axis is under test.
    fn gapped_cdot_json(start_codon: u64, stop_codon: u64) -> String {
        format!(
            r#"
            {{
                "transcripts": {{
                    "NM_GAPPED.1": {{
                        "gene_name": "TEST",
                        "genome_builds": {{
                            "GRCh38": {{
                                "contig": "NC_000001.11",
                                "strand": "+",
                                "exons": [
                                    [1000, 1100, 0, 1, 100, "M100"],
                                    [2000, 2100, 1, 141, 240, "M100"]
                                ]
                            }}
                        }},
                        "start_codon": {start_codon},
                        "stop_codon": {stop_codon}
                    }}
                }}
            }}
            "#
        )
    }

    fn load_gapped(start_codon: u64, stop_codon: u64) -> CdotTranscript {
        load_gapped_from_release(Some("0.2.32"), start_codon, stop_codon)
    }

    /// [`gapped_cdot_json`] stamped with the given file-level `cdot_version`
    /// (omitted when `None`), loaded through the real reader.
    fn load_gapped_from_release(
        cdot_version: Option<&str>,
        start_codon: u64,
        stop_codon: u64,
    ) -> CdotTranscript {
        let json = with_cdot_version(&gapped_cdot_json(start_codon, stop_codon), cdot_version);
        CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38")
            .unwrap()
            .get_transcript("NM_GAPPED.1")
            .unwrap()
            .clone()
    }

    /// Stamp a raw cdot JSON document with a file-level `cdot_version`, as every
    /// real cdot release carries; `None` leaves it unstamped.
    fn with_cdot_version(json: &str, cdot_version: Option<&str>) -> String {
        match cdot_version {
            Some(version) => json.replacen(
                "\"transcripts\"",
                &format!("\"cdot_version\": \"{version}\", \"transcripts\""),
                1,
            ),
            None => json.to_string(),
        }
    }

    /// cdot fixed its codon fields to whole-transcript numbering in
    /// `data_v0.2.34` (SACGF/cdot#123). A record from that release already states
    /// the flat bound, so mapping it again would apply the gap twice — the
    /// double-correction #1887 measured (`cds_end` 260 where 220 is right).
    #[test]
    fn cdot_codon_bounds_from_a_whole_transcript_release_are_not_remapped() {
        for release in ["0.2.34", "0.2.36", "data_v0.2.34", "1.0.0"] {
            let tx = load_gapped_from_release(Some(release), 10, 220);
            assert_eq!(
                (tx.cds_start, tx.cds_end),
                (Some(10), Some(220)),
                "cdot {release} states codon bounds in whole-transcript space"
            );
        }
    }

    /// Every release before the upstream fix states the codon bounds
    /// gap-collapsed, so each of them is still mapped.
    #[test]
    fn cdot_codon_bounds_from_a_gap_collapsed_release_are_mapped() {
        for release in ["0.2.32", "0.2.33", "data_v0.2.33", "0.1.9"] {
            let tx = load_gapped_from_release(Some(release), 10, 180);
            assert_eq!(
                (tx.cds_start, tx.cds_end),
                (Some(10), Some(220)),
                "cdot {release} states codon bounds gap-collapsed"
            );
        }
    }

    /// With no release to go by, a gapped record's codon bounds read two ways
    /// and nothing in the record says which: decline the CDS rather than guess.
    #[test]
    fn cdot_gapped_codon_bounds_without_a_known_release_decline_the_cds() {
        for release in [None, Some(""), Some("unknown"), Some("0.2")] {
            let tx = load_gapped_from_release(release, 10, 180);
            assert_eq!(
                (tx.cds_start, tx.cds_end),
                (None, None),
                "cdot_version {release:?} cannot say which space 180 is in"
            );
        }
    }

    /// The decline is confined to bounds the two readings actually disagree on:
    /// a CDS that ends before the hole means the same thing either way, so it
    /// survives a missing release.
    #[test]
    fn cdot_codon_bounds_both_readings_agree_on_survive_an_unknown_release() {
        let tx = load_gapped_from_release(None, 10, 100);
        assert_eq!((tx.cds_start, tx.cds_end), (Some(10), Some(100)));
    }

    /// A gap **between** the two codon bounds must widen the CDS: `stop_codon`
    /// is an offset into the gap-collapsed transcript, so it lands 40 bases
    /// short of the true flat end.
    #[test]
    fn cdot_cds_end_is_mapped_out_of_gap_collapsed_space() {
        let tx = load_gapped(10, 180);
        assert_eq!(tx.cds_start, Some(10), "no gap precedes the start codon");
        // collapsed 179 (last coding base) sits at exon-2 offset 79 => flat 219.
        assert_eq!(
            tx.cds_end,
            Some(220),
            "cds_end must be a FLAT transcript offset"
        );
    }

    /// A gap **before** the start codon must shift both bounds, not just the end.
    #[test]
    fn cdot_cds_start_is_mapped_out_of_gap_collapsed_space() {
        let tx = load_gapped(120, 180);
        assert_eq!(
            tx.cds_start,
            Some(160),
            "collapsed 120 = exon-2 offset 20 => flat 160"
        );
        assert_eq!(tx.cds_end, Some(220));
    }

    /// The collapsed offset of the FIRST base after the gap must land on the
    /// first base of exon 2, not inside the hole.
    ///
    /// This is the other side of the boundary
    /// [`cdot_cds_end_flush_with_an_exon_boundary_excludes_the_following_gap`]
    /// pins. That test fixes the last collapsed offset *before* the gap
    /// (collapsed 99 -> flat 99); this one fixes the first offset *after* it
    /// (collapsed 100 -> flat 140). An off-by-one in the loop's
    /// `collapsed < exon_bases_seen + span` comparison moves exactly one of the
    /// two, so neither test alone pins the boundary.
    #[test]
    fn cdot_cds_start_at_the_first_collapsed_base_after_the_gap() {
        let tx = load_gapped(100, 180);
        assert_eq!(
            tx.cds_start,
            Some(140),
            "collapsed 100 is the first base of exon 2, which is flat 140 — not a \
             position inside the 40-base hole"
        );
        assert_eq!(
            tx.cds_end,
            Some(220),
            "collapsed 179 (the last coding base) is exon-2 offset 79 => flat 219"
        );
    }

    /// A CDS ending exactly at an exon boundary must NOT absorb the gap that
    /// follows it — the naive "add every preceding gap" mapping would return 140.
    #[test]
    fn cdot_cds_end_flush_with_an_exon_boundary_excludes_the_following_gap() {
        let tx = load_gapped(10, 100);
        assert_eq!(tx.cds_start, Some(10));
        assert_eq!(
            tx.cds_end,
            Some(100),
            "the CDS ends at the exon, before the gap"
        );
    }

    /// The mapping is the identity on a gapless exon table, which is every
    /// transcript but the 58 gapped GRCh38 builds.
    #[test]
    fn cdot_cds_bounds_are_unchanged_on_a_gapless_exon_table() {
        let json = r#"
        {
            "transcripts": {
                "NM_FLAT.1": {
                    "gene_name": "TEST",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000001.11",
                            "strand": "+",
                            "exons": [
                                [1000, 1100, 0, 1, 100, "M100"],
                                [2000, 2100, 1, 101, 200, "M100"]
                            ]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 190
                }
            }
        }
        "#;
        let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
        let tx = cdot.get_transcript("NM_FLAT.1").unwrap();
        assert_eq!(tx.cds_start, Some(10));
        assert_eq!(tx.cds_end, Some(190));
    }

    /// #1619 real-geometry regression. `NM_033517.1` (SHANK3, GRCh38) is one of
    /// the 58 gapped cdot builds: exon 10 ends at cdna 1302, exon 11 starts at
    /// cdna 1342, a genuine 39-base transcript-coordinate hole. cdot's
    /// `stop_codon` is 5157, which is 5196 - 39 — i.e. it counts exon bases only.
    ///
    /// RefSeq's own annotation for this accession is FLAT: GenBank annotates
    /// `CDS 1..5196` with `/coded_by="NM_033517.1:1..5196"`, and `NP_277052.1`
    /// is 1731 aa (5196 / 3 = 1732 codons = 1731 residues + stop). The repo's
    /// own `tests/fixtures/sequences/normalization_transcripts.json` carries
    /// `cds_end: 5196` for it, so the live provider and the fixture disagreed
    /// until this mapping existed.
    #[test]
    fn cdot_nm_033517_cds_end_matches_refseq_issue_1619() {
        let json = r#"
        {
            "transcripts": {
                "NM_033517.1": {
                    "gene_name": "SHANK3",
                    "protein": "NP_277052.1",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000022.11",
                            "strand": "+",
                            "exons": [
                                [50674641, 50674704, 0, 1, 63, null],
                                [50675047, 50675251, 1, 64, 267, null],
                                [50676621, 50676693, 2, 268, 339, null],
                                [50678584, 50678693, 3, 340, 448, null],
                                [50678768, 50678920, 4, 449, 600, null],
                                [50679018, 50679186, 5, 601, 768, null],
                                [50679311, 50679428, 6, 769, 885, null],
                                [50683339, 50683417, 7, 886, 963, null],
                                [50684584, 50684651, 8, 964, 1030, null],
                                [50694774, 50695046, 9, 1031, 1302, null],
                                [50697556, 50697715, 10, 1342, 1498, "M5 D2 M152"],
                                [50698689, 50698803, 11, 1499, 1612, null],
                                [50703859, 50703935, 12, 1613, 1688, null],
                                [50704165, 50704248, 13, 1689, 1771, null],
                                [50704737, 50704862, 14, 1772, 1896, null],
                                [50704963, 50705096, 15, 1897, 2029, null],
                                [50706071, 50706152, 16, 2030, 2110, null],
                                [50711614, 50711638, 17, 2111, 2134, null],
                                [50714916, 50715047, 18, 2135, 2265, null],
                                [50715668, 50715753, 19, 2266, 2350, null],
                                [50720183, 50722437, 20, 2351, 4604, null],
                                [50730720, 50733212, 21, 4605, 7096, null]
                            ]
                        }
                    },
                    "start_codon": 0,
                    "stop_codon": 5157
                }
            }
        }
        "#;
        let json = with_cdot_version(json, Some("0.2.32"));
        let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
        let tx = cdot.get_transcript("NM_033517.1").unwrap();
        assert_eq!(tx.cds_start, Some(0), "no gap precedes the start codon");
        assert_eq!(
            tx.cds_end,
            Some(5196),
            "cdot's stop_codon 5157 excludes the 39-base hole between exons 10 and 11"
        );
    }

    /// Builds a minimal `RawGenomeBuild` carrying the given cdot `tag` string
    /// (or none), with no exons — sufficient to exercise
    /// `from_genome_build`'s tag parsing without needing real alignment data.
    fn raw_genome_build_with_tag(tag: Option<&str>) -> RawGenomeBuild {
        RawGenomeBuild {
            contig: "NC_000001.11".to_string(),
            strand: Some("+".to_string()),
            exons: Vec::new(),
            cds_start: None,
            cds_end: None,
            tag: tag.map(str::to_string),
        }
    }

    /// Minimal `RawCdotTranscript` with no transcript-level start/stop codon,
    /// so `from_genome_build` never touches `start_codon`/`stop_codon` and the
    /// only thing under test is `RawGenomeBuild::tag` -> `cds_start_incomplete`.
    fn raw_cdot_transcript_for_tag_test() -> RawCdotTranscript {
        RawCdotTranscript {
            gene_name: None,
            gene_version: None,
            biotype: None,
            protein: None,
            genome_builds: None,
            start_codon: None,
            stop_codon: None,
            contig: None,
            strand: None,
            exons: None,
            cds_start: None,
            cds_end: None,
            genome_build: None,
        }
    }

    #[test]
    fn cds_start_nf_tag_sets_flag_true() {
        let build = raw_genome_build_with_tag(Some("cds_start_NF,mRNA_start_NF"));
        let raw = raw_cdot_transcript_for_tag_test();
        let tx = raw
            .from_genome_build(&build, CodonBoundSpace::GapCollapsed)
            .expect("builds transcript");
        assert!(tx.cds_start_incomplete);
    }

    #[test]
    fn cds_start_nf_tag_absent_leaves_flag_false() {
        let build = raw_genome_build_with_tag(None);
        let raw = raw_cdot_transcript_for_tag_test();
        let tx = raw
            .from_genome_build(&build, CodonBoundSpace::GapCollapsed)
            .expect("builds transcript");
        assert!(!tx.cds_start_incomplete);
    }

    #[test]
    fn cds_start_nf_tag_other_value_leaves_flag_false() {
        let build = raw_genome_build_with_tag(Some("MANE_Select"));
        let raw = raw_cdot_transcript_for_tag_test();
        let tx = raw
            .from_genome_build(&build, CodonBoundSpace::GapCollapsed)
            .expect("builds transcript");
        assert!(!tx.cds_start_incomplete);
    }

    /// Builds a plus-strand `RawGenomeBuild` with three contiguous exons whose
    /// middle row (`101..200`, exon 1) is replaced by `middle_row`, and a genomic
    /// CDS spanning the outer exons. Used to exercise the malformed-row refusal in
    /// `from_genome_build` (#1924): with the intact six-field middle row the whole
    /// well-formed table loads, and any malformed substitute must refuse the
    /// transcript rather than drop the row and serve a two-exon table.
    fn raw_genome_build_with_middle_row(middle_row: Vec<serde_json::Value>) -> RawGenomeBuild {
        use serde_json::json;
        RawGenomeBuild {
            contig: "NC_000001.11".to_string(),
            strand: Some("+".to_string()),
            exons: vec![
                vec![
                    json!(1000),
                    json!(1100),
                    json!(0),
                    json!(1),
                    json!(100),
                    json!(null),
                ],
                middle_row,
                vec![
                    json!(1200),
                    json!(1300),
                    json!(2),
                    json!(201),
                    json!(300),
                    json!(null),
                ],
            ],
            cds_start: Some(1010),
            cds_end: Some(1250),
            tag: None,
        }
    }

    /// The well-formed three-exon table loads with all three exons and a CDS
    /// derived from the genomic fallback. This is the control the two refusal
    /// cases below are measured against — it must stay green so the refusal is
    /// shown to be specific to malformed rows, not a blanket rejection (#1924).
    #[test]
    fn well_formed_exon_table_loads_with_every_exon() {
        use serde_json::json;
        let build = raw_genome_build_with_middle_row(vec![
            json!(1100),
            json!(1200),
            json!(1),
            json!(101),
            json!(200),
            json!(null),
        ]);
        let raw = raw_cdot_transcript_for_tag_test();
        let tx = raw
            .from_genome_build(&build, CodonBoundSpace::GapCollapsed)
            .expect("a well-formed cdot exon table must load");
        assert_eq!(tx.exons.len(), 3, "every exon row must be kept");
        assert_eq!((tx.cds_start, tx.cds_end), (Some(10), Some(250)));
    }

    /// A row that legitimately omits only the optional `gap_info` field (five
    /// fields, not six) is still well-formed and must load — the refusal keys on
    /// the *placement* coordinates, not on a full six-field count, so a missing
    /// CIGAR slot is not malformed (#1924).
    #[test]
    fn exon_row_without_gap_info_field_still_loads() {
        use serde_json::json;
        let build = raw_genome_build_with_middle_row(vec![
            json!(1100),
            json!(1200),
            json!(1),
            json!(101),
            json!(200),
        ]);
        let raw = raw_cdot_transcript_for_tag_test();
        let tx = raw
            .from_genome_build(&build, CodonBoundSpace::GapCollapsed)
            .expect("a five-field row (no gap_info) is well-formed and must load");
        assert_eq!(tx.exons.len(), 3);
        assert_eq!((tx.cds_start, tx.cds_end), (Some(10), Some(250)));
    }

    /// A truncated exon row (fewer than the five leading placement fields) must
    /// refuse the whole transcript. Before #1924 it was silently dropped, leaving
    /// a two-exon table with a synthetic gap and a displaced-looking CDS derived
    /// from the partial table — corruption that looks well-formed and in-bounds.
    #[test]
    fn truncated_exon_row_refuses_the_transcript() {
        use serde_json::json;
        let build = raw_genome_build_with_middle_row(vec![json!(1100), json!(1200), json!(1)]);
        let raw = raw_cdot_transcript_for_tag_test();
        assert!(
            raw.from_genome_build(&build, CodonBoundSpace::GapCollapsed)
                .is_none(),
            "a truncated exon row must refuse the transcript, not drop the row"
        );
    }

    /// The same refusal covers an *inconsistent* row: a full six-field row whose
    /// placement coordinate is non-numeric cannot be parsed into an exon and used
    /// to be silently dropped by the `?`-in-`filter_map`, opening the same gap as
    /// a truncated row. It must refuse the transcript too (#1924).
    #[test]
    fn non_numeric_exon_coordinate_refuses_the_transcript() {
        use serde_json::json;
        let build = raw_genome_build_with_middle_row(vec![
            json!(1100),
            json!(1200),
            json!(1),
            json!("not-a-number"),
            json!(200),
            json!(null),
        ]);
        let raw = raw_cdot_transcript_for_tag_test();
        assert!(
            raw.from_genome_build(&build, CodonBoundSpace::GapCollapsed)
                .is_none(),
            "a non-numeric exon coordinate must refuse the transcript, not drop the row"
        );
    }

    fn sample_transcript() -> CdotTranscript {
        // Simple transcript with 3 exons on + strand
        // Exons: [genome_start, genome_end, tx_start, tx_end]
        CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("TEST".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Plus,
            exons: vec![
                [1000, 1100, 0, 100],   // Exon 1: 100bp
                [2000, 2200, 100, 300], // Exon 2: 200bp
                [3000, 3150, 300, 450], // Exon 3: 150bp
            ],
            cds_start: Some(50), // CDS starts 50bp into transcript
            cds_end: Some(400),  // CDS ends 400bp into transcript
            exon_cigars: Vec::new(),
            gene_id: None,
            protein: None,
        }
    }

    fn minus_strand_transcript() -> CdotTranscript {
        // Transcript on - strand
        CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("MINUS".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Minus,
            exons: vec![
                [3000, 3150, 0, 150],   // Exon 1 (most 3' on genome)
                [2000, 2200, 150, 350], // Exon 2
                [1000, 1100, 350, 450], // Exon 3 (most 5' on genome)
            ],
            cds_start: Some(50),
            cds_end: Some(400),
            exon_cigars: Vec::new(),
            gene_id: None,
            protein: None,
        }
    }

    // CdotTranscript tests
    #[test]
    fn test_transcript_length() {
        let tx = sample_transcript();
        assert_eq!(tx.transcript_length(), 450);
    }

    #[test]
    fn test_cds_length() {
        let tx = sample_transcript();
        assert_eq!(tx.cds_length(), Some(350));
    }

    #[test]
    fn test_exon_for_tx_pos() {
        let tx = sample_transcript();

        // Position in first exon
        let exon = tx.exon_for_tx_pos(50).unwrap();
        assert_eq!(exon.number, 1);

        // Position in second exon
        let exon = tx.exon_for_tx_pos(150).unwrap();
        assert_eq!(exon.number, 2);

        // Position in third exon
        let exon = tx.exon_for_tx_pos(350).unwrap();
        assert_eq!(exon.number, 3);

        // Position beyond transcript
        assert!(tx.exon_for_tx_pos(500).is_none());
    }

    #[test]
    fn test_exon_for_genome_pos() {
        let tx = sample_transcript();

        // Position in first exon
        let exon = tx.exon_for_genome_pos(1050).unwrap();
        assert_eq!(exon.number, 1);

        // Position in second exon
        let exon = tx.exon_for_genome_pos(2100).unwrap();
        assert_eq!(exon.number, 2);

        // Position in intron
        assert!(tx.exon_for_genome_pos(1500).is_none());
    }

    #[test]
    fn test_tx_to_genome_plus_strand() {
        let tx = sample_transcript();

        // First exon
        assert_eq!(tx.tx_to_genome(0), Some(1000));
        assert_eq!(tx.tx_to_genome(50), Some(1050));
        assert_eq!(tx.tx_to_genome(99), Some(1099));

        // Second exon
        assert_eq!(tx.tx_to_genome(100), Some(2000));
        assert_eq!(tx.tx_to_genome(200), Some(2100));

        // Third exon
        assert_eq!(tx.tx_to_genome(300), Some(3000));
    }

    #[test]
    fn test_tx_to_genome_minus_strand() {
        let tx = minus_strand_transcript();

        // First exon (3' on genome)
        assert_eq!(tx.tx_to_genome(0), Some(3149));
        assert_eq!(tx.tx_to_genome(50), Some(3099));
        assert_eq!(tx.tx_to_genome(149), Some(3000));

        // Second exon
        assert_eq!(tx.tx_to_genome(150), Some(2199));
    }

    #[test]
    fn test_tx_to_genome_extending_polya_plus_strand() {
        let tx = sample_transcript(); // last exon [3000, 3150, 300, 450]

        // In-exon positions delegate to the unchanged `tx_to_genome`.
        assert_eq!(tx.tx_to_genome_extending_polya(300), Some(3000));
        assert_eq!(tx.tx_to_genome_extending_polya(449), Some(3149));

        // Poly-A region (past the 3'-terminal exon end): contiguous downstream
        // genome walk. `genome_end` (3150) is exclusive, so it is already the
        // first downstream base.
        assert_eq!(tx.tx_to_genome_extending_polya(450), Some(3150));
        assert_eq!(tx.tx_to_genome_extending_polya(460), Some(3160));
    }

    #[test]
    fn test_tx_to_genome_extending_polya_minus_strand() {
        let tx = minus_strand_transcript(); // last exon [1000, 1100, 350, 450]

        // In-exon positions delegate to `tx_to_genome` (genome_end-1-offset).
        assert_eq!(tx.tx_to_genome_extending_polya(350), Some(1099));
        assert_eq!(tx.tx_to_genome_extending_polya(449), Some(1000));

        // Poly-A region: walk *down* in genome from genome_start - 1.
        assert_eq!(tx.tx_to_genome_extending_polya(450), Some(999));
        assert_eq!(tx.tx_to_genome_extending_polya(460), Some(989));
    }

    #[test]
    fn test_tx_to_genome_extending_polya_minus_underflow_declines() {
        // A minus-strand transcript whose 3'-terminal exon abuts genome
        // position 1 — extending into the poly-A region would underflow below
        // the 1-based genome origin, so it must decline rather than emit g.0.
        let tx = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("EDGE".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Minus,
            exons: vec![[1, 6, 0, 5]], // genome_start = 1, tx_end = 5
            cds_start: Some(0),
            cds_end: Some(3),
            exon_cigars: Vec::new(),
            gene_id: None,
            protein: None,
        };
        // tx 5 → genome_start - 1 - 0 = 0 → invalid (1-based) → None.
        assert_eq!(tx.tx_to_genome_extending_polya(5), None);
        // tx 6 would be even further below → None.
        assert_eq!(tx.tx_to_genome_extending_polya(6), None);
        // In-exon position still maps fine.
        assert_eq!(tx.tx_to_genome_extending_polya(0), Some(5));
    }

    #[test]
    fn test_tx_to_genome_extending_polya_plus_overflow_declines() {
        // A plus-strand transcript whose 3'-terminal exon abuts the very top of
        // the u64 coordinate range — extending into the poly-A region would
        // overflow `genome_end + delta`, so it must decline (via `checked_add`)
        // rather than wrap/panic before the caller's contig-bound check.
        let tx = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("EDGE".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Plus,
            // genome_end == u64::MAX, tx_end == 5.
            exons: vec![[u64::MAX - 5, u64::MAX, 0, 5]],
            cds_start: Some(0),
            cds_end: Some(3),
            exon_cigars: Vec::new(),
            gene_id: None,
            protein: None,
        };
        // tx 5 → genome_end + 0 == u64::MAX (no overflow): still a coordinate.
        assert_eq!(tx.tx_to_genome_extending_polya(5), Some(u64::MAX));
        // tx 6 → genome_end + 1 overflows → None (declines, no panic/wrap).
        assert_eq!(tx.tx_to_genome_extending_polya(6), None);
        // In-exon position still maps fine.
        assert_eq!(tx.tx_to_genome_extending_polya(0), Some(u64::MAX - 5));
    }

    #[test]
    fn test_tx_to_genome_extending_polya_intronic_hole_declines() {
        // A `tx_pos` that has no exon but is BEFORE the terminal exon's end is a
        // gap/hole, not the poly-A region — must not be extended. Construct a tx
        // with a transcript-coordinate gap between exons (non-contiguous tx),
        // which never occurs in real cdot but guards the branch.
        let tx = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("GAP".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Plus,
            exons: vec![
                [1000, 1100, 0, 100],
                // tx gap: 100..200 has no exon; next exon starts at tx 200.
                [2000, 2100, 200, 300],
            ],
            cds_start: Some(10),
            cds_end: Some(250),
            exon_cigars: Vec::new(),
            gene_id: None,
            protein: None,
        };
        // tx 150 falls in the tx-coordinate hole (< terminal tx_end 300) → None.
        assert_eq!(tx.tx_to_genome_extending_polya(150), None);
        // tx 300 is past the terminal exon end → poly-A extension applies.
        assert_eq!(tx.tx_to_genome_extending_polya(300), Some(2100));
    }

    #[test]
    fn test_genome_to_tx_plus_strand() {
        let tx = sample_transcript();

        // First exon
        assert_eq!(tx.genome_to_tx(1000), Some(0));
        assert_eq!(tx.genome_to_tx(1050), Some(50));

        // Second exon
        assert_eq!(tx.genome_to_tx(2000), Some(100));

        // Intron
        assert!(tx.genome_to_tx(1500).is_none());
    }

    #[test]
    fn test_genome_to_tx_minus_strand() {
        let tx = minus_strand_transcript();

        // First exon (3' on genome)
        assert_eq!(tx.genome_to_tx(3149), Some(0));
        assert_eq!(tx.genome_to_tx(3000), Some(149));

        // Second exon
        assert_eq!(tx.genome_to_tx(2199), Some(150));
    }

    /// c15 early-termination relies on the cdot sort invariant — exons are
    /// in `tx_start`-ascending order, which means `genome_start` is
    /// monotonically increasing on plus-strand and decreasing on
    /// minus-strand. These tests pin both the off-transcript None return and
    /// the in-transcript Some return so a future change to either the sort
    /// invariant or the early-break condition is caught.
    #[test]
    fn test_exon_for_genome_pos_plus_strand_early_term() {
        let tx = sample_transcript(); // exons at [1000,1100), [2000,2200), [3000,3150)
                                      // Below all exons → None.
        assert!(tx.exon_for_genome_pos(500).is_none());
        // Between exon 0 and 1 (intronic) → None.
        assert!(tx.exon_for_genome_pos(1500).is_none());
        // Above all exons → None.
        assert!(tx.exon_for_genome_pos(5000).is_none());
        // Inside each exon → Some(...).
        assert!(tx.exon_for_genome_pos(1050).is_some());
        assert!(tx.exon_for_genome_pos(2100).is_some());
        assert!(tx.exon_for_genome_pos(3100).is_some());
    }

    #[test]
    fn test_exon_for_genome_pos_minus_strand_early_term() {
        let tx = minus_strand_transcript();
        // The minus-strand fixture has exons (in tx-order, i.e. high→low
        // genome): [3000,3150), [2000,2200), [1000,1100).
        assert!(tx.exon_for_genome_pos(5000).is_none()); // above all
        assert!(tx.exon_for_genome_pos(2500).is_none()); // intronic between 3000 and 2200
        assert!(tx.exon_for_genome_pos(500).is_none()); // below all
        assert!(tx.exon_for_genome_pos(3050).is_some()); // first exon (highest)
        assert!(tx.exon_for_genome_pos(2100).is_some()); // middle exon
        assert!(tx.exon_for_genome_pos(1050).is_some()); // last exon (lowest)
    }

    #[test]
    fn test_locate_genome_pos_matches_exon_lookup() {
        // `locate_genome_pos` must agree with `exon_for_genome_pos` +
        // `genome_to_tx` on which exon (and what tx position) a query maps
        // to. Sweep a representative range of positions and require either
        // both succeed with the same exon number or both return None.
        for tx in [sample_transcript(), minus_strand_transcript()] {
            for pos in (500..5500).step_by(37) {
                let combined = tx.locate_genome_pos(pos);
                let separate = match (tx.genome_to_tx(pos), tx.exon_for_genome_pos(pos)) {
                    (Some(tp), Some(ex)) => Some((tp, ex)),
                    _ => None,
                };
                assert_eq!(
                    combined.map(|(tp, ex)| (tp, ex.number)),
                    separate.map(|(tp, ex)| (tp, ex.number)),
                    "disagreement at pos {pos} for {:?}-strand",
                    tx.strand
                );
            }
        }
    }

    #[test]
    fn test_cds_to_tx() {
        let tx = sample_transcript();

        // Normal CDS position
        assert_eq!(tx.cds_to_tx(1), Some(50)); // c.1 -> tx pos 50
        assert_eq!(tx.cds_to_tx(100), Some(149)); // c.100 -> tx pos 149

        // 5' UTR
        assert_eq!(tx.cds_to_tx(-1), Some(49)); // c.-1 -> tx pos 49
        assert_eq!(tx.cds_to_tx(-50), Some(0)); // c.-50 -> tx pos 0

        // Position 0 invalid
        assert!(tx.cds_to_tx(0).is_none());
    }

    #[test]
    fn test_tx_to_cds() {
        let tx = sample_transcript();

        // 5' UTR
        assert_eq!(tx.tx_to_cds(0), Some(CdsPosition::FivePrimeUtr(50)));
        assert_eq!(tx.tx_to_cds(49), Some(CdsPosition::FivePrimeUtr(1)));

        // CDS
        assert_eq!(tx.tx_to_cds(50), Some(CdsPosition::Cds(1)));
        assert_eq!(tx.tx_to_cds(149), Some(CdsPosition::Cds(100)));
        assert_eq!(tx.tx_to_cds(399), Some(CdsPosition::Cds(350)));

        // 3' UTR
        assert_eq!(tx.tx_to_cds(400), Some(CdsPosition::ThreePrimeUtr(1)));
        assert_eq!(tx.tx_to_cds(449), Some(CdsPosition::ThreePrimeUtr(50)));
    }

    // Exon tests
    #[test]
    fn test_exon_len() {
        let exon = Exon::from_array(1, [1000, 1100, 0, 100]);
        assert_eq!(exon.len(), 100);
        assert!(!exon.is_empty());
    }

    #[test]
    fn test_exon_contains() {
        let exon = Exon::from_array(1, [1000, 1100, 0, 100]);

        assert!(exon.contains_genome_pos(1000));
        assert!(exon.contains_genome_pos(1099));
        assert!(!exon.contains_genome_pos(1100));

        assert!(exon.contains_tx_pos(0));
        assert!(exon.contains_tx_pos(99));
        assert!(!exon.contains_tx_pos(100));
    }

    // CdotMapper tests
    #[test]
    fn test_mapper_new() {
        let mapper = CdotMapper::new();
        assert_eq!(mapper.transcript_count(), 0);
    }

    #[test]
    fn test_mapper_add_transcript() {
        let mut mapper = CdotMapper::new();
        mapper.add_transcript("NM_000088.3".to_string(), sample_transcript());

        assert_eq!(mapper.transcript_count(), 1);
        assert!(mapper.get_transcript("NM_000088.3").is_some());
        // Version fallback: NM_000088.4 falls back to NM_000088.3
        assert!(mapper.get_transcript("NM_000088.4").is_some());
        // Completely different accession should return None
        assert!(mapper.get_transcript("NM_999999.1").is_none());
    }

    #[test]
    fn test_mapper_contig_index() {
        let mut mapper = CdotMapper::new();
        mapper.add_transcript("NM_000088.3".to_string(), sample_transcript());
        mapper.add_transcript("NM_000088.4".to_string(), sample_transcript());

        let tx_ids = mapper.transcripts_on_contig("NC_000001.11");
        assert_eq!(tx_ids.len(), 2);
        assert!(tx_ids.contains(&"NM_000088.3"));
        assert!(tx_ids.contains(&"NM_000088.4"));

        let tx_ids = mapper.transcripts_on_contig("NC_000002.12");
        assert!(tx_ids.is_empty());
    }

    #[test]
    fn test_contig_alias_lookup_grch38() {
        // Transcripts indexed by RefSeq accession should also be found by UCSC name.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();

        // Lookup by RefSeq accession (canonical key)
        assert_eq!(mapper.transcripts_on_contig("NC_000017.11").len(), 1);
        // Lookup by UCSC alias
        assert_eq!(mapper.transcripts_on_contig("chr17").len(), 1);
        // Lookup by Ensembl alias
        assert_eq!(mapper.transcripts_on_contig("17").len(), 1);
        // Non-existent contig
        assert!(mapper.transcripts_on_contig("chr99").is_empty());
    }

    #[test]
    fn test_contig_alias_lookup_grch37() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000017.10",
                            "strand": "+",
                            "exons": [[48263025, 48263098, 1, 0, 73, "M73"]]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 60
                }
            }
        }
        "#;
        let mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh37").unwrap();

        assert_eq!(mapper.transcripts_on_contig("NC_000017.10").len(), 1);
        assert_eq!(mapper.transcripts_on_contig("chr17").len(), 1);
        assert_eq!(mapper.transcripts_on_contig("17").len(), 1);

        // Verify the transcript was fully parsed (not dropped due to bad exon format)
        let tx = mapper.get_transcript("NM_000088.3").unwrap();
        assert_eq!(tx.exons.len(), 1);
        // #742: exons are stored in the HGVS convention (genome 1-based), so the
        // raw cdot 0-based `alt_start`/`alt_end` (48263025, 48263098) load as
        // 1-based `genome_start`/`genome_end` (+1 each).
        assert_eq!(tx.exons[0][0], 48263026); // genome_start (1-based incl)
        assert_eq!(tx.exons[0][1], 48263099); // genome_end (1-based excl)
    }

    #[test]
    fn test_merge_primary_build_adds_ensembl_alongside_refseq() {
        // A RefSeq cdot mapper (NM_) ...
        let refseq = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let mut mapper = CdotMapper::from_reader(refseq.as_bytes()).unwrap();
        assert!(mapper.get_transcript("NM_000088.3").is_some());
        assert!(mapper.get_transcript("ENST00000375549.8").is_none());

        // ... merged with an Ensembl cdot file (ENST, distinct accession on the
        // same primary build) resolves BOTH through the primary lookup path.
        let ensembl = r#"
        {
            "transcripts": {
                "ENST00000375549.8": {
                    "gene_name": "EDN1",
                    "contig": "NC_000006.12",
                    "strand": "+",
                    "exons": [[12290360, 12290460, 0, 100]],
                    "cds_start": 5,
                    "cds_end": 95
                }
            }
        }
        "#;
        let merged = mapper
            .merge_primary_build_from_reader(ensembl.as_bytes())
            .unwrap();
        assert_eq!(merged, 1, "one Ensembl transcript merged");

        // RefSeq still resolves; Ensembl now resolves too.
        assert!(mapper.get_transcript("NM_000088.3").is_some());
        let enst = mapper
            .get_transcript("ENST00000375549.8")
            .expect("merged ENST resolves");
        assert_eq!(enst.gene_name.as_deref(), Some("EDN1"));

        // Version-fallback (base -> highest version) works for the merged ENST.
        assert!(mapper.get_transcript("ENST00000375549").is_some());
        // The Ensembl contig was indexed alongside the RefSeq one.
        assert_eq!(mapper.transcripts_on_contig("NC_000006.12").len(), 1);
        assert_eq!(mapper.transcripts_on_contig("NC_000017.11").len(), 1);
    }

    #[test]
    fn test_from_transcripts_populates_contig_aliases_grch38() {
        use crate::reference::transcript::{Exon, ManeStatus, Transcript};
        use crate::reference::Strand as TxStrand;
        use std::sync::OnceLock;

        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(11),
            cds_end: Some(60),
            exons: vec![Exon::with_genomic(1, 1, 73, 50184096, 50184168)],
            chromosome: Some("NC_000017.11".to_string()),
            genomic_start: Some(50184096),
            genomic_end: Some(50184168),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let mapper = CdotMapper::from_transcripts(std::iter::once(&tx));

        // Canonical RefSeq lookup works.
        assert_eq!(mapper.transcripts_on_contig("NC_000017.11").len(), 1);
        // UCSC alias resolution (default GRCh38).
        assert_eq!(mapper.transcripts_on_contig("chr17").len(), 1);
        // Ensembl alias resolution.
        assert_eq!(mapper.transcripts_on_contig("17").len(), 1);
    }

    #[test]
    fn test_from_transcripts_with_build_grch37_aliases() {
        use crate::reference::transcript::{Exon, ManeStatus, Transcript};
        use crate::reference::Strand as TxStrand;
        use std::sync::OnceLock;

        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(11),
            cds_end: Some(60),
            exons: vec![Exon::with_genomic(1, 1, 73, 48263025, 48263097)],
            chromosome: Some("NC_000017.10".to_string()),
            genomic_start: Some(48263025),
            genomic_end: Some(48263097),
            genome_build: GenomeBuild::GRCh37,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let mapper = CdotMapper::from_transcripts_with_build(std::iter::once(&tx), "GRCh37");

        assert_eq!(mapper.transcripts_on_contig("NC_000017.10").len(), 1);
        assert_eq!(mapper.transcripts_on_contig("chr17").len(), 1);
        assert_eq!(mapper.transcripts_on_contig("17").len(), 1);
    }

    #[test]
    fn test_from_transcripts_skips_missing_chromosome() {
        use crate::reference::transcript::{Exon, ManeStatus, Transcript};
        use crate::reference::Strand as TxStrand;
        use std::sync::OnceLock;

        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_NOCHR.1".to_string(),
            gene_symbol: Some("X".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::with_genomic(1, 1, 9, 1000, 1008)],
            chromosome: None, // ← missing chromosome
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let mapper = CdotMapper::from_transcripts(std::iter::once(&tx));
        assert_eq!(
            mapper.transcript_count(),
            0,
            "transcript with no chromosome must be skipped, not silently coerced"
        );
    }

    #[test]
    fn test_from_transcripts_skips_exon_missing_genomic_coords() {
        use crate::reference::transcript::{Exon, ManeStatus, Transcript};
        use crate::reference::Strand as TxStrand;
        use std::sync::OnceLock;

        // Exon::new(...) leaves genomic_start/genomic_end as None.
        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_NOGENOMIC.1".to_string(),
            gene_symbol: Some("X".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::new(1, 1, 9)],
            chromosome: Some("chr1".to_string()),
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let mapper = CdotMapper::from_transcripts(std::iter::once(&tx));
        assert_eq!(
            mapper.transcript_count(),
            0,
            "transcript with exon missing genomic coords must be skipped"
        );
    }

    #[test]
    fn test_from_transcripts_skips_exon_with_zero_start() {
        use crate::reference::transcript::{Exon, ManeStatus, Transcript};
        use crate::reference::Strand as TxStrand;
        use std::sync::OnceLock;

        // Exon.start is documented as 1-based; 0 is invalid. We must NOT
        // silently coerce it to tx_start = 0 (it would collide with a real
        // first exon and break downstream coordinate math).
        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_ZEROSTART.1".to_string(),
            gene_symbol: Some("X".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::with_genomic(1, 0, 9, 1000, 1008)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1008),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let mapper = CdotMapper::from_transcripts(std::iter::once(&tx));
        assert_eq!(
            mapper.transcript_count(),
            0,
            "transcript with 1-based start=0 must be skipped"
        );
    }

    #[test]
    fn test_from_transcripts_skips_inverted_exon() {
        use crate::reference::transcript::{Exon, ManeStatus, Transcript};
        use crate::reference::Strand as TxStrand;
        use std::sync::OnceLock;

        // end < start on either axis is invalid (empty or inverted interval).
        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_INVERTED.1".to_string(),
            gene_symbol: Some("X".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(1),
            cds_end: Some(9),
            // Genomic end (1000) < genomic start (1008).
            exons: vec![Exon::with_genomic(1, 1, 9, 1008, 1000)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1008),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let mapper = CdotMapper::from_transcripts(std::iter::once(&tx));
        assert_eq!(
            mapper.transcript_count(),
            0,
            "transcript with inverted exon genomic interval must be skipped"
        );
    }

    #[test]
    fn test_from_transcripts_cds_start_zero_yields_none() {
        use crate::reference::transcript::{Exon, ManeStatus, Transcript};
        use crate::reference::Strand as TxStrand;
        use std::sync::OnceLock;

        // tx.cds_start is documented as 1-based; if upstream feeds Some(0)
        // we should yield None instead of wrapping to u64::MAX via saturating_sub.
        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_CDSZERO.1".to_string(),
            gene_symbol: Some("X".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(0),
            cds_end: Some(9),
            exons: vec![Exon::with_genomic(1, 1, 9, 1000, 1008)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1008),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let mapper = CdotMapper::from_transcripts(std::iter::once(&tx));
        let stored = mapper
            .get_transcript("NM_CDSZERO.1")
            .expect("transcript should be present (exon coords are valid)");
        assert_eq!(
            stored.cds_start, None,
            "cds_start=Some(0) must become None, not a wrapped u64"
        );
    }

    /// #972: `cds_start_incomplete` must survive the reverse
    /// `Transcript` → `CdotTranscript` construction. The projector's decline
    /// gate reads the *cdot* transcript first (`projector.rs`
    /// `terminus_multiaxis_projection`), so a dropped flag here silently
    /// shadows a correct `true` on the source `Transcript` and re-enables the
    /// `c.`/`p.`/`r.` axes for a `cds_start_NF` transcript.
    #[test]
    fn test_from_transcripts_propagates_cds_start_incomplete() {
        use crate::reference::transcript::{Exon, ManeStatus, Transcript};
        use crate::reference::Strand as TxStrand;
        use std::sync::OnceLock;

        let make_tx = |incomplete: bool| Transcript {
            cds_start_incomplete: incomplete,
            id: "NM_CDSNF.1".to_string(),
            gene_symbol: Some("X".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::with_genomic(1, 1, 9, 1000, 1008)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1008),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        // `from_transcripts` (defaults to GRCh38) must carry the flag through.
        let incomplete = make_tx(true);
        let mapper = CdotMapper::from_transcripts(std::iter::once(&incomplete));
        assert!(
            mapper
                .get_transcript("NM_CDSNF.1")
                .expect("transcript should be present (exon coords are valid)")
                .cds_start_incomplete,
            "cds_start_incomplete=true must survive Transcript -> CdotTranscript"
        );

        // `from_transcripts_with_build` is the underlying constructor; pin it
        // directly so a future refactor of the `from_transcripts` wrapper
        // cannot quietly reintroduce the drop on the build-specific path.
        let mapper =
            CdotMapper::from_transcripts_with_build(std::iter::once(&incomplete), "GRCh37");
        assert!(
            mapper
                .get_transcript("NM_CDSNF.1")
                .expect("transcript should be present (exon coords are valid)")
                .cds_start_incomplete,
            "cds_start_incomplete=true must survive from_transcripts_with_build too"
        );

        // Guardrail: the flag is propagated, not hardcoded the other way. Cover
        // both constructors here too, so a hardcode in the opposite direction on
        // the build-specific path is caught from either side.
        let complete = make_tx(false);
        let mapper = CdotMapper::from_transcripts(std::iter::once(&complete));
        assert!(
            !mapper
                .get_transcript("NM_CDSNF.1")
                .expect("transcript should be present (exon coords are valid)")
                .cds_start_incomplete,
            "cds_start_incomplete=false must stay false (propagated, not forced true)"
        );
        let mapper = CdotMapper::from_transcripts_with_build(std::iter::once(&complete), "GRCh37");
        assert!(
            !mapper
                .get_transcript("NM_CDSNF.1")
                .expect("transcript should be present (exon coords are valid)")
                .cds_start_incomplete,
            "cds_start_incomplete=false must stay false on from_transcripts_with_build too"
        );
    }

    #[test]
    fn test_contig_alias_transcripts_at_position() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();

        // Position within transcript, looked up by UCSC alias
        let results = mapper.transcripts_at_position("chr17", 50184100);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].0, "NM_000088.3");

        // Position outside transcript
        let results = mapper.transcripts_at_position("chr17", 99999999);
        assert!(results.is_empty());
    }

    #[test]
    fn test_contig_alias_chrm() {
        let json = r#"
        {
            "transcripts": {
                "NM_MITO.1": {
                    "gene_name": "MT_TEST",
                    "contig": "NC_012920.1",
                    "strand": "+",
                    "exons": [[100, 200, 0, 100]],
                    "cds_start": 10,
                    "cds_end": 90
                }
            }
        }
        "#;
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();

        assert_eq!(mapper.transcripts_on_contig("NC_012920.1").len(), 1);
        assert_eq!(mapper.transcripts_on_contig("chrM").len(), 1);
        assert_eq!(mapper.transcripts_on_contig("MT").len(), 1);
    }

    #[test]
    fn test_mapper_transcripts_at_position() {
        let mut mapper = CdotMapper::new();
        mapper.add_transcript("NM_000088.3".to_string(), sample_transcript());

        // Position within transcript
        let results = mapper.transcripts_at_position("NC_000001.11", 2050);
        assert_eq!(results.len(), 1);

        // Position outside transcript
        let results = mapper.transcripts_at_position("NC_000001.11", 5000);
        assert!(results.is_empty());
    }

    #[test]
    fn test_mapper_from_json() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [
                        [50184096, 50184169, 0, 73],
                        [50185022, 50185148, 73, 199]
                    ],
                    "cds_start": 149,
                    "cds_end": 4544
                }
            }
        }
        "#;

        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();
        assert_eq!(mapper.transcript_count(), 1);

        let tx = mapper.get_transcript("NM_000088.3").unwrap();
        assert_eq!(tx.gene_name.as_deref(), Some("COL1A1"));
        assert_eq!(tx.strand, Strand::Plus);
        assert_eq!(tx.exons.len(), 2);
    }

    // =========================================================================
    // Bincode serialization tests
    // =========================================================================

    #[test]
    fn test_bincode_roundtrip() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [
                        [50184096, 50184169, 0, 73],
                        [50185022, 50185148, 73, 199]
                    ],
                    "cds_start": 149,
                    "cds_end": 4544
                },
                "NM_000059.4": {
                    "gene_name": "BRCA2",
                    "contig": "NC_000013.11",
                    "strand": "+",
                    "exons": [[32315474, 32315667, 0, 193]],
                    "cds_start": 40,
                    "cds_end": 150
                }
            }
        }
        "#;
        let original = CdotMapper::from_reader(json.as_bytes()).unwrap();
        assert_eq!(original.transcript_count(), 2);

        // Roundtrip through bincode file
        let temp_dir = tempfile::TempDir::new().unwrap();
        let bin_path = temp_dir.path().join("roundtrip.bin");
        original.to_bincode_file(&bin_path).unwrap();
        let decoded = CdotMapper::from_bincode_file(&bin_path).unwrap();

        assert_eq!(decoded.transcript_count(), 2);
        let tx = decoded.get_transcript("NM_000088.3").unwrap();
        assert_eq!(tx.gene_name.as_deref(), Some("COL1A1"));
        assert_eq!(tx.contig, "NC_000017.11");
        assert_eq!(tx.strand, Strand::Plus);
        assert_eq!(tx.exons.len(), 2);

        let tx2 = decoded.get_transcript("NM_000059.4").unwrap();
        assert_eq!(tx2.gene_name.as_deref(), Some("BRCA2"));

        // Contig index should be preserved
        assert_eq!(decoded.transcripts_on_contig("NC_000017.11").len(), 1);
        assert_eq!(decoded.transcripts_on_contig("NC_000013.11").len(), 1);

        // Base-to-versioned index should be preserved
        assert!(decoded.get_transcript("NM_000088.4").is_some()); // falls back to .3
    }

    #[test]
    fn test_bincode_file_roundtrip() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let original = CdotMapper::from_reader(json.as_bytes()).unwrap();

        let temp_dir = tempfile::TempDir::new().unwrap();
        let bin_path = temp_dir.path().join("test.bin");

        original.to_bincode_file(&bin_path).unwrap();
        assert!(bin_path.exists());

        let loaded = CdotMapper::from_bincode_file(&bin_path).unwrap();
        assert_eq!(loaded.transcript_count(), 1);
        assert!(loaded.get_transcript("NM_000088.3").is_some());
    }

    #[test]
    fn test_concurrent_to_bincode_file_same_path() {
        // Multiple threads writing the same cache path concurrently must not
        // collide on their temp siblings or leave a half-written file: the
        // final cache must always be loadable and complete.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let original = std::sync::Arc::new(CdotMapper::from_reader(json.as_bytes()).unwrap());

        let temp_dir = tempfile::TempDir::new().unwrap();
        let bin_path = std::sync::Arc::new(temp_dir.path().join("concurrent.bin"));

        let handles: Vec<_> = (0..8)
            .map(|_| {
                let original = std::sync::Arc::clone(&original);
                let bin_path = std::sync::Arc::clone(&bin_path);
                std::thread::spawn(move || original.to_bincode_file(bin_path.as_path()))
            })
            .collect();
        for handle in handles {
            handle
                .join()
                .unwrap()
                .expect("concurrent write should succeed");
        }

        // The final cache is complete and loadable, and no temp siblings leaked.
        let loaded = CdotMapper::from_bincode_file(bin_path.as_path()).unwrap();
        assert_eq!(loaded.transcript_count(), 1);
        assert!(loaded.get_transcript("NM_000088.3").is_some());

        let leftover_tmp: Vec<_> = std::fs::read_dir(temp_dir.path())
            .unwrap()
            .filter_map(|e| e.ok())
            .filter(|e| e.file_name().to_string_lossy().contains(".tmp."))
            .collect();
        assert!(
            leftover_tmp.is_empty(),
            "temp siblings leaked: {:?}",
            leftover_tmp
        );
    }

    #[test]
    fn test_concurrent_to_rkyv_file_same_path() {
        // Multiple threads writing the same rkyv cache path concurrently must
        // not collide on their temp siblings or leave a half-written archive:
        // the final cache must always be loadable and complete.  Mirrors the
        // bincode variant above; `to_rkyv_file` uses the same pid-counter-rename
        // pattern.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let original = std::sync::Arc::new(CdotMapper::from_reader(json.as_bytes()).unwrap());

        let temp_dir = tempfile::TempDir::new().unwrap();
        let rkyv_path = std::sync::Arc::new(temp_dir.path().join("concurrent.rkyv"));

        let handles: Vec<_> = (0..8)
            .map(|_| {
                let original = std::sync::Arc::clone(&original);
                let rkyv_path = std::sync::Arc::clone(&rkyv_path);
                std::thread::spawn(move || original.to_rkyv_file(rkyv_path.as_path()))
            })
            .collect();
        for handle in handles {
            handle
                .join()
                .unwrap()
                .expect("concurrent rkyv write should succeed");
        }

        // The final archive is complete and loadable, and no temp siblings leaked.
        assert!(
            CdotMapper::rkyv_is_current(rkyv_path.as_path()),
            "rkyv cache must be current after concurrent writes"
        );
        let loaded = CdotMapper::from_rkyv_file(rkyv_path.as_path()).unwrap();
        assert_eq!(loaded.transcript_count(), 1);
        assert!(loaded.get_transcript("NM_000088.3").is_some());

        let leftover_tmp: Vec<_> = std::fs::read_dir(temp_dir.path())
            .unwrap()
            .filter_map(|e| e.ok())
            .filter(|e| e.file_name().to_string_lossy().contains(".tmp."))
            .collect();
        assert!(
            leftover_tmp.is_empty(),
            "temp siblings leaked: {:?}",
            leftover_tmp
        );
    }

    #[test]
    fn test_load_prefers_bincode() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let original = CdotMapper::from_reader(json.as_bytes()).unwrap();

        // Mutate the mapper so bincode content differs from JSON
        let mut from_bin = original.clone();
        from_bin
            .transcripts
            .get_mut("NM_000088.3")
            .unwrap()
            .gene_name = Some("FROM_BIN".to_string());

        let temp_dir = tempfile::TempDir::new().unwrap();
        let json_path = temp_dir.path().join("cdot.json");
        let bin_path = temp_dir.path().join("cdot.bin");

        // Write JSON file (gene_name = "COL1A1")
        std::fs::write(&json_path, json).unwrap();

        // Write bincode file (gene_name = "FROM_BIN")
        from_bin.to_bincode_file(&bin_path).unwrap();

        // load() given the JSON path should find and use the .bin sibling
        let loaded = CdotMapper::load(&json_path).unwrap();
        assert_eq!(loaded.transcript_count(), 1);
        assert_eq!(
            loaded
                .get_transcript("NM_000088.3")
                .unwrap()
                .gene_name
                .as_deref(),
            Some("FROM_BIN"),
            "load() should prefer bincode over JSON"
        );
    }

    #[test]
    fn test_load_prefers_rkyv_over_bincode() {
        // When both a .rkyv sibling and a .bin sibling exist, load() must pick
        // the .rkyv one. Each on-disk representation carries a unique sentinel in
        // gene_name so the returned value identifies which path was taken.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let original = CdotMapper::from_reader(json.as_bytes()).unwrap();

        // Build distinct mappers for each on-disk format.
        let mut from_bin = original.clone();
        from_bin
            .transcripts
            .get_mut("NM_000088.3")
            .unwrap()
            .gene_name = Some("FROM_BIN".to_string());

        let mut from_rkyv = original.clone();
        from_rkyv
            .transcripts
            .get_mut("NM_000088.3")
            .unwrap()
            .gene_name = Some("FROM_RKYV".to_string());

        let temp_dir = tempfile::TempDir::new().unwrap();
        let json_path = temp_dir.path().join("cdot.json");
        let bin_path = temp_dir.path().join("cdot.bin");
        let rkyv_path = temp_dir.path().join("cdot.rkyv");

        std::fs::write(&json_path, json).unwrap();
        from_bin.to_bincode_file(&bin_path).unwrap();
        from_rkyv.to_rkyv_file(&rkyv_path).unwrap();

        // With all three siblings present, load() must prefer .rkyv.
        let loaded = CdotMapper::load(&json_path).unwrap();
        assert_eq!(
            loaded
                .get_transcript("NM_000088.3")
                .unwrap()
                .gene_name
                .as_deref(),
            Some("FROM_RKYV"),
            "load() should prefer .rkyv over .bin and JSON"
        );
    }

    #[test]
    fn test_load_skips_stale_rkyv_and_reparses_json() {
        // A sibling .rkyv OLDER than the source JSON must not be served: a
        // re-`prepare` that rewrites the JSON under the same name would
        // otherwise be masked by the stale archive. load() must skip it, reparse
        // the JSON, and refresh the cache.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let original = CdotMapper::from_reader(json.as_bytes()).unwrap();

        // A stale rkyv carrying a sentinel gene_name distinct from the JSON.
        let mut stale = original.clone();
        stale.transcripts.get_mut("NM_000088.3").unwrap().gene_name =
            Some("FROM_STALE_RKYV".to_string());

        let temp_dir = tempfile::TempDir::new().unwrap();
        let json_path = temp_dir.path().join("cdot.json");
        let rkyv_path = temp_dir.path().join("cdot.rkyv");

        std::fs::write(&json_path, json).unwrap();
        stale.to_rkyv_file(&rkyv_path).unwrap();

        // Backdate the rkyv so it is strictly older than the JSON source.
        let backdated = std::time::SystemTime::now() - std::time::Duration::from_secs(60);
        std::fs::File::options()
            .write(true)
            .open(&rkyv_path)
            .unwrap()
            .set_modified(backdated)
            .unwrap();

        // load() must ignore the stale rkyv and reparse the JSON (COL1A1).
        let loaded = CdotMapper::load(&json_path).unwrap();
        assert_eq!(
            loaded
                .get_transcript("NM_000088.3")
                .unwrap()
                .gene_name
                .as_deref(),
            Some("COL1A1"),
            "load() must skip an rkyv cache older than its source JSON"
        );

        // Self-heal: the stale archive should have been refreshed from JSON, so
        // reading the rkyv directly now yields the JSON's value, not the stale
        // sentinel.
        let refreshed = CdotMapper::from_rkyv_file(&rkyv_path).unwrap();
        assert_eq!(
            refreshed
                .get_transcript("NM_000088.3")
                .unwrap()
                .gene_name
                .as_deref(),
            Some("COL1A1"),
            "load() should refresh the stale rkyv after reparsing the JSON"
        );
    }

    // -------------------------------------------------------------------------
    // Load-source observability (the #585 perf-regression gate). These assert
    // the `CdotLoadSource` tag, not just the data — so a silent fast-path →
    // JSON-fallback regression fails the build deterministically, with no
    // reference data and no timing thresholds.
    // -------------------------------------------------------------------------

    /// A fresh sibling archive is taken AND reported as `Archive`, and the data
    /// round-trips through it. Guards "layout drifted but load still claims the
    /// fast path" (#585): a load that quietly fell back to JSON would report
    /// `JsonFallback` and fail this.
    #[test]
    fn load_with_source_reports_archive_for_fresh_rkyv() {
        let json = multi_build_cdot_json();
        let expected = CdotMapper::from_reader(json.as_bytes()).unwrap();

        let temp_dir = tempfile::TempDir::new().unwrap();
        let json_path = temp_dir.path().join("cdot.json");
        let rkyv_path = temp_dir.path().join("cdot.rkyv");

        // Write the JSON first, then the sibling archive — so the archive is at
        // least as new as the source and `load` prefers it.
        std::fs::write(&json_path, json).unwrap();
        expected.to_rkyv_file(&rkyv_path).unwrap();

        let (loaded, source) = CdotMapper::load_with_source(&json_path).unwrap();
        assert_eq!(
            source,
            CdotLoadSource::Archive,
            "a fresh sibling .rkyv must load via the fast archive path"
        );
        // Data round-trips through the archive.
        assert_eq!(loaded.transcript_count(), expected.transcript_count());
        assert_eq!(loaded.primary_build, expected.primary_build);
    }

    /// A stale archive is observably *not* served: the load falls back to JSON
    /// and reports `JsonFallback` (rather than silently re-parsing forever as in
    /// #585), and the side-effecting self-heal makes the *next* load report
    /// `Archive`.
    #[test]
    fn load_with_source_reports_json_fallback_then_self_heals() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let original = CdotMapper::from_reader(json.as_bytes()).unwrap();

        // A stale rkyv carrying a sentinel distinct from the JSON.
        let mut stale = original.clone();
        stale.transcripts.get_mut("NM_000088.3").unwrap().gene_name =
            Some("FROM_STALE_RKYV".to_string());

        let temp_dir = tempfile::TempDir::new().unwrap();
        let json_path = temp_dir.path().join("cdot.json");
        let rkyv_path = temp_dir.path().join("cdot.rkyv");

        std::fs::write(&json_path, json).unwrap();
        stale.to_rkyv_file(&rkyv_path).unwrap();

        // Backdate the rkyv so it is strictly older than the JSON source.
        let backdated = std::time::SystemTime::now() - std::time::Duration::from_secs(60);
        std::fs::File::options()
            .write(true)
            .open(&rkyv_path)
            .unwrap()
            .set_modified(backdated)
            .unwrap();

        // First load: stale archive skipped → slow JSON path, observably tagged.
        let (first, first_source) = CdotMapper::load_with_source(&json_path).unwrap();
        assert_eq!(
            first_source,
            CdotLoadSource::JsonFallback,
            "a stale archive must surface as a JSON fallback, not be silently served"
        );
        assert_eq!(
            first
                .get_transcript("NM_000088.3")
                .unwrap()
                .gene_name
                .as_deref(),
            Some("COL1A1"),
            "the fallback must serve the real JSON data, not the stale sentinel"
        );

        // Second load: the self-heal refreshed the archive → fast path restored.
        let (_second, second_source) = CdotMapper::load_with_source(&json_path).unwrap();
        assert_eq!(
            second_source,
            CdotLoadSource::Archive,
            "after self-heal the next load must take the fast archive path \
             (not re-parse JSON forever, the #585 failure)"
        );
    }

    #[test]
    fn test_load_bin_upgrades_to_rkyv() {
        // When only a .bin sibling is present (no .rkyv), load() must load from
        // .bin and then write a .rkyv sibling for future runs.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let original = CdotMapper::from_reader(json.as_bytes()).unwrap();

        let temp_dir = tempfile::TempDir::new().unwrap();
        let json_path = temp_dir.path().join("cdot.json");
        let bin_path = temp_dir.path().join("cdot.bin");
        let rkyv_path = temp_dir.path().join("cdot.rkyv");

        std::fs::write(&json_path, json).unwrap();
        original.to_bincode_file(&bin_path).unwrap();

        // No .rkyv exists yet.
        assert!(!rkyv_path.exists(), ".rkyv must not exist before load()");

        let loaded = CdotMapper::load(&json_path).unwrap();
        assert_eq!(loaded.transcript_count(), 1);
        assert!(loaded.get_transcript("NM_000088.3").is_some());

        // load() must have written the .rkyv promotion.
        assert!(
            CdotMapper::rkyv_is_current(&rkyv_path),
            "load() should promote .bin to a valid .rkyv sibling"
        );
    }

    #[test]
    fn test_load_falls_back_to_json() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let temp_dir = tempfile::TempDir::new().unwrap();
        let json_path = temp_dir.path().join("cdot.json");

        // Write only JSON, no bincode
        std::fs::write(&json_path, json).unwrap();

        let loaded = CdotMapper::load(&json_path).unwrap();
        assert_eq!(loaded.transcript_count(), 1);
    }

    #[test]
    fn test_load_falls_back_to_json_on_corrupt_bincode() {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73]],
                    "cds_start": 10,
                    "cds_end": 60
                }
            }
        }
        "#;
        let temp_dir = tempfile::TempDir::new().unwrap();
        let json_path = temp_dir.path().join("cdot.json");
        let bin_path = temp_dir.path().join("cdot.bin");
        let rkyv_path = temp_dir.path().join("cdot.rkyv");

        // Write valid JSON and a corrupt bincode cache; no rkyv cache yet.
        std::fs::write(&json_path, json).unwrap();
        std::fs::write(&bin_path, b"not valid bincode data").unwrap();

        // load() should fall back to JSON despite the corrupt .bin.
        let loaded = CdotMapper::load(&json_path).unwrap();
        assert_eq!(loaded.transcript_count(), 1);
        assert!(loaded.get_transcript("NM_000088.3").is_some());

        // Self-heal now writes the fast rkyv cache, so a second load takes the
        // fast path.
        assert!(
            CdotMapper::rkyv_is_current(&rkyv_path),
            "an rkyv cache should be written after the JSON fallback"
        );
        let reloaded = CdotMapper::from_rkyv_file(&rkyv_path).unwrap();
        assert_eq!(reloaded.transcript_count(), 1);
        assert!(reloaded.get_transcript("NM_000088.3").is_some());
    }

    #[test]
    fn test_bincode_roundtrip_preserves_alt_build() {
        // A transcript with both GRCh37 and GRCh38 alignments. Primary build is
        // GRCh38, so GRCh37 lives in the alt-build map. The fast (bincode) path
        // must preserve it, or NG/NC-parent build resolution (#332) silently
        // breaks whenever the cache is used.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000017.10",
                            "strand": "+",
                            "exons": [[48263025, 48263098, 1, 0, 73, "M73"]]
                        },
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "+",
                            "exons": [[50184096, 50184169, 1, 0, 73, "M73"]]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 60
                }
            }
        }
        "#;
        let from_json = CdotMapper::from_reader(json.as_bytes()).unwrap();
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.bin");
        from_json.to_bincode_file(&p).unwrap();
        let from_bin = CdotMapper::from_bincode_file(&p).unwrap();

        // GRCh37 (alt-build) resolution must be identical across both paths.
        let want = from_json
            .get_transcript_on_build("NM_000088.3", "GRCh37")
            .map(|t| (t.contig.clone(), t.cds_start));
        let got = from_bin
            .get_transcript_on_build("NM_000088.3", "GRCh37")
            .map(|t| (t.contig.clone(), t.cds_start));
        assert_eq!(
            want, got,
            "alt-build resolution must survive bincode roundtrip"
        );
        assert_eq!(got, Some(("NC_000017.10".to_string(), Some(10))));
    }

    #[test]
    fn test_rkyv_roundtrip_preserves_data() {
        // Same transcript as the bincode test, plus a per-exon CIGAR ("M73"),
        // so the rkyv path is verified to preserve exons, strand, CDS, the
        // per-exon cigar, AND the alt-build (GRCh37) map.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000017.10",
                            "strand": "-",
                            "exons": [[48263025, 48263098, 1, 0, 73, "M73"]]
                        },
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "-",
                            "exons": [[50184096, 50184169, 1, 0, 73, "M73"]]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 60
                }
            }
        }
        "#;
        let from_json = CdotMapper::from_reader(json.as_bytes()).unwrap();
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.rkyv");
        from_json.to_rkyv_file(&p).unwrap();
        assert!(CdotMapper::rkyv_is_current(&p));
        let from_rkyv = CdotMapper::from_rkyv_file(&p).unwrap();

        // Primary-build transcript must be byte-identical across the roundtrip,
        // including strand, exons, CDS, and the per-exon cigars.
        let a = from_json.get_transcript("NM_000088.3").unwrap();
        let b = from_rkyv.get_transcript("NM_000088.3").unwrap();
        assert_eq!(a.contig, b.contig);
        assert_eq!(a.strand, b.strand);
        assert_eq!(a.exons, b.exons);
        assert_eq!((a.cds_start, a.cds_end), (b.cds_start, b.cds_end));
        assert_eq!(a.exon_cigars, b.exon_cigars);
        assert_eq!(a.gene_name, b.gene_name);

        // Alt-build (GRCh37) resolution must survive too.
        let want = from_json
            .get_transcript_on_build("NM_000088.3", "GRCh37")
            .map(|t| (t.contig.clone(), t.strand, t.cds_start));
        let got = from_rkyv
            .get_transcript_on_build("NM_000088.3", "GRCh37")
            .map(|t| (t.contig.clone(), t.strand, t.cds_start));
        assert_eq!(want, got, "alt-build must survive the rkyv roundtrip");
    }

    #[test]
    fn test_rkyv_rejects_invalid_strand_tag() {
        // A structurally valid, current-version archive whose strand byte is out
        // of range must never be coerced to Strand::Unknown and served as if it
        // were real data.
        //
        // Since #974 the transcript corpus is materialized lazily, so the
        // rejection surfaces when the record is *touched* rather than when the
        // archive is opened: the load succeeds and the bad accession simply does
        // not resolve.
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.rkyv");
        let bytes = rkyv_cache::archive_bytes_with_tags(7, 0);
        std::fs::write(&p, &bytes).unwrap();

        // The archive itself is current — rejection comes from the tag check.
        assert!(CdotMapper::rkyv_is_current(&p));
        let mapper = CdotMapper::from_rkyv_file(&p).expect("lazy load defers tag validation");
        assert!(
            mapper.get_transcript("NM_000088.3").is_none(),
            "a transcript with an out-of-range strand tag must not resolve"
        );
    }

    #[test]
    fn from_rkyv_file_rejects_a_truncated_or_corrupt_archive() {
        // The checked `rkyv::access` validation at open rejects a structurally
        // invalid archive up front, which is what makes the unchecked `root()`
        // re-access sound. Before it, a corrupt-but-large-enough archive passed
        // the shallow length/version glance and could drive an out-of-bounds read
        // on the first lookup.
        let temp = tempfile::TempDir::new().unwrap();
        let good = rkyv_cache::archive_bytes_with_tags(1, 0);

        // Control: a valid, current-version archive opens.
        let p_good = temp.path().join("good.rkyv");
        std::fs::write(&p_good, &good).unwrap();
        assert!(CdotMapper::from_rkyv_file(&p_good).is_ok());

        // Truncated to half its length — rejected at open.
        let p_trunc = temp.path().join("trunc.rkyv");
        std::fs::write(&p_trunc, &good[..good.len() / 2]).unwrap();
        assert!(
            CdotMapper::from_rkyv_file(&p_trunc).is_err(),
            "a truncated archive must be rejected at open"
        );

        // Full length, all-garbage bytes — rejected by the checked access, which
        // a shallow length/version check would have missed.
        let p_corr = temp.path().join("corrupt.rkyv");
        std::fs::write(&p_corr, vec![0xFFu8; good.len()]).unwrap();
        assert!(
            CdotMapper::from_rkyv_file(&p_corr).is_err(),
            "a full-length but corrupt archive must be rejected at open"
        );
    }

    #[test]
    fn absorbing_an_archive_backed_secondary_keeps_its_transcripts() {
        // Regression for the #974 absorb bug: `absorb_secondary_build`
        // destructured `other` with `..`, dropping `other.archive`, so a
        // secondary build loaded from a `.rkyv` cache (archive-backed, its
        // transcripts in the mmap rather than the `transcripts` overlay) silently
        // contributed ZERO transcripts.
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("secondary.rkyv");
        std::fs::write(&p, rkyv_cache::archive_bytes_with_tags(1, 0)).unwrap();
        let secondary = CdotMapper::from_rkyv_file(&p).expect("archive-backed load");

        let mut primary = CdotMapper::new();
        primary.absorb_secondary_build(secondary, "GRCh37");
        assert!(
            primary
                .get_transcript_on_build("NM_000088.3", "GRCh37")
                .is_some(),
            "an archive-backed secondary's transcripts must survive absorb, not be silently dropped"
        );
    }

    #[test]
    fn test_rkyv_rejects_invalid_cigar_op_tag() {
        // Same as above, but for an out-of-range per-exon cigar op tag.
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.rkyv");
        let bytes = rkyv_cache::archive_bytes_with_tags(1, 9);
        std::fs::write(&p, &bytes).unwrap();

        assert!(CdotMapper::rkyv_is_current(&p));
        let mapper = CdotMapper::from_rkyv_file(&p).expect("lazy load defers tag validation");
        assert!(
            mapper.get_transcript("NM_000088.3").is_none(),
            "a transcript with an out-of-range cigar op tag must not resolve"
        );
    }

    #[test]
    fn test_rkyv_invalid_tag_is_only_reported_once() {
        // The poison set exists so a corrupt record is not re-decoded (and
        // re-warned about) on every lookup. Probing repeatedly must stay
        // consistently unresolved.
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.rkyv");
        std::fs::write(&p, rkyv_cache::archive_bytes_with_tags(7, 0)).unwrap();

        let mapper = CdotMapper::from_rkyv_file(&p).unwrap();
        for _ in 0..3 {
            assert!(mapper.get_transcript("NM_000088.3").is_none());
        }
    }

    /// Two transcripts on the same contig, so laziness and the derived indexes
    /// can both be exercised.
    #[cfg(test)]
    fn two_transcript_cdot_json() -> &'static str {
        r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "-",
                            "exons": [[50184096, 50184169, 1, 0, 73, "M73"]]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 60
                },
                "NM_000089.4": {
                    "gene_name": "COL1A2",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "+",
                            "exons": [[50284096, 50284169, 1, 0, 73, "M73"]]
                        }
                    },
                    "start_codon": 5,
                    "stop_codon": 55
                }
            }
        }
        "#
    }

    /// Write `json` out as an rkyv archive and return (tempdir, path).
    #[cfg(test)]
    fn archive_from_json(json: &str) -> (tempfile::TempDir, PathBuf) {
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.rkyv");
        CdotMapper::from_reader(json.as_bytes())
            .unwrap()
            .to_rkyv_file(&p)
            .unwrap();
        (temp, p)
    }

    #[test]
    fn lazy_archive_materializes_only_touched_transcripts() {
        // The whole point of #974: opening an archive must not decode its
        // corpus, and each lookup must decode exactly one record, once.
        let (_t, p) = archive_from_json(two_transcript_cdot_json());
        let mapper = CdotMapper::from_rkyv_file(&p).unwrap();

        assert_eq!(
            mapper.materialized_len(),
            Some(0),
            "opening an archive must decode nothing"
        );

        mapper.get_transcript("NM_000088.3").unwrap();
        assert_eq!(
            mapper.materialized_len(),
            Some(1),
            "a lookup must decode only the requested transcript"
        );

        mapper.get_transcript("NM_000088.3").unwrap();
        assert_eq!(
            mapper.materialized_len(),
            Some(1),
            "a repeat lookup must be served from the cache"
        );

        mapper.get_transcript("NM_000089.4").unwrap();
        assert_eq!(mapper.materialized_len(), Some(2));
    }

    #[test]
    fn lazy_archive_reports_counts_without_materializing() {
        // Presence and cardinality are answerable from the archive's index
        // alone; answering them by decoding would defeat the point.
        let (_t, p) = archive_from_json(two_transcript_cdot_json());
        let mapper = CdotMapper::from_rkyv_file(&p).unwrap();

        assert_eq!(mapper.transcript_count(), 2);
        assert!(mapper.has_transcript_exact("NM_000088.3"));
        assert!(!mapper.has_transcript_exact("NM_999999.1"));
        let mut ids: Vec<&str> = mapper.transcript_ids().collect();
        ids.sort_unstable();
        assert_eq!(ids, vec!["NM_000088.3", "NM_000089.4"]);

        assert_eq!(
            mapper.materialized_len(),
            Some(0),
            "counting and presence checks must not decode records"
        );
    }

    #[test]
    fn lazy_archive_builds_stab_index_without_materializing() {
        // The stab-query and genome-span indexes need only exon bounds. If they
        // were built by materializing transcripts, the first genomic query
        // would silently decode the entire corpus (#974).
        let (_t, p) = archive_from_json(two_transcript_cdot_json());
        let mapper = CdotMapper::from_rkyv_file(&p).unwrap();

        // Exons are stored in the HGVS convention (genome 1-based), so the
        // archived bounds are the source JSON's 0-based values plus one.
        let span = mapper.transcript_genome_span("NM_000088.3").unwrap();
        assert_eq!(span, (50184097, 50184170));
        assert_eq!(
            mapper.materialized_len(),
            Some(0),
            "genome spans must be folded from the archive, not decoded"
        );

        let hits = mapper.transcripts_at_position("NC_000017.11", 50184100);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].0, "NM_000088.3");
        // The hit itself is returned as &CdotTranscript, so exactly the one
        // overlapping record is decoded — not the whole contig.
        assert_eq!(mapper.materialized_len(), Some(1));
    }

    #[test]
    fn lazy_archive_agrees_with_eager_json_load() {
        // Equivalence is the real contract: an archive-backed mapper must be
        // indistinguishable from one built directly from the same source.
        let json = two_transcript_cdot_json();
        let eager = CdotMapper::from_reader(json.as_bytes()).unwrap();
        let (_t, p) = archive_from_json(json);
        let lazy = CdotMapper::from_rkyv_file(&p).unwrap();

        assert_eq!(eager.transcript_count(), lazy.transcript_count());
        for acc in ["NM_000088.3", "NM_000089.4", "NM_999999.1"] {
            let want = eager.get_transcript(acc);
            let got = lazy.get_transcript(acc);
            assert_eq!(
                want.map(|t| (&t.contig, t.strand, t.cds_start, &t.exons)),
                got.map(|t| (&t.contig, t.strand, t.cds_start, &t.exons)),
                "lazy and eager must agree for {acc}"
            );
            assert_eq!(
                eager.transcript_genome_span(acc),
                lazy.transcript_genome_span(acc),
                "spans must agree for {acc}"
            );
        }
        assert_eq!(
            eager
                .transcripts_at_position("NC_000017.11", 50184100)
                .len(),
            lazy.transcripts_at_position("NC_000017.11", 50184100).len(),
        );
    }

    #[test]
    fn overlay_transcript_shadows_the_archived_one() {
        // `add_transcript` on an archive-backed mapper must win over the
        // archived record of the same accession, or runtime injections (#790)
        // would be silently ignored.
        let (_t, p) = archive_from_json(two_transcript_cdot_json());
        let mut mapper = CdotMapper::from_rkyv_file(&p).unwrap();

        let mut replacement = mapper.get_transcript("NM_000088.3").unwrap().clone();
        replacement.gene_name = Some("OVERLAY".to_string());
        mapper.add_transcript("NM_000088.3".to_string(), replacement);

        assert_eq!(
            mapper.get_transcript("NM_000088.3").unwrap().gene_name,
            Some("OVERLAY".to_string())
        );
        // Shadowing must not inflate the corpus size.
        assert_eq!(mapper.transcript_count(), 2);
        let mut ids: Vec<&str> = mapper.transcript_ids().collect();
        ids.sort_unstable();
        assert_eq!(ids, vec!["NM_000088.3", "NM_000089.4"]);
    }

    #[test]
    fn clone_shares_the_archive_rather_than_copying_it() {
        // `ferro project` clones the mapper; sharing is what stops that from
        // duplicating the corpus. Observable via the shared decode cache.
        let (_t, p) = archive_from_json(two_transcript_cdot_json());
        let original = CdotMapper::from_rkyv_file(&p).unwrap();
        let copy = original.clone();

        assert_eq!(original.materialized_len(), Some(0));
        copy.get_transcript("NM_000088.3").unwrap();
        assert_eq!(
            original.materialized_len(),
            Some(1),
            "clones must share one decode cache, not copy the corpus"
        );
    }

    #[test]
    fn clone_keeps_overlays_independent() {
        // Sharing the immutable archive must not make runtime mutations leak
        // between clones.
        let (_t, p) = archive_from_json(two_transcript_cdot_json());
        let original = CdotMapper::from_rkyv_file(&p).unwrap();
        let mut copy = original.clone();

        let mut replacement = original.get_transcript("NM_000088.3").unwrap().clone();
        replacement.gene_name = Some("ONLY_ON_COPY".to_string());
        copy.add_transcript("NM_000088.3".to_string(), replacement);

        assert_eq!(
            copy.get_transcript("NM_000088.3").unwrap().gene_name,
            Some("ONLY_ON_COPY".to_string())
        );
        assert_eq!(
            original.get_transcript("NM_000088.3").unwrap().gene_name,
            Some("COL1A1".to_string()),
            "a clone's overlay must not mutate the original"
        );
    }

    #[test]
    fn rewriting_an_archive_backed_mapper_preserves_the_whole_corpus() {
        // The transcripts map is an overlay once an archive is attached, so a
        // write path that only serialized it would emit a near-empty cache.
        let (_t, p) = archive_from_json(two_transcript_cdot_json());
        let mapper = CdotMapper::from_rkyv_file(&p).unwrap();

        let out = tempfile::TempDir::new().unwrap();
        let rkyv_out = out.path().join("rewritten.rkyv");
        mapper.to_rkyv_file(&rkyv_out).unwrap();
        let reloaded = CdotMapper::from_rkyv_file(&rkyv_out).unwrap();
        assert_eq!(reloaded.transcript_count(), 2);
        assert!(reloaded.get_transcript("NM_000089.4").is_some());

        let bin_out = out.path().join("rewritten.bin");
        mapper.to_bincode_file(&bin_out).unwrap();
        let from_bin = CdotMapper::from_bincode_file(&bin_out).unwrap();
        assert_eq!(from_bin.transcript_count(), 2);
        assert!(from_bin.get_transcript("NM_000089.4").is_some());
    }

    #[test]
    fn test_bincode_header_roundtrip_and_staleness() {
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.bin");

        let mut m = CdotMapper::new();
        m.add_transcript("NM_000001.1".to_string(), sample_transcript());
        m.to_bincode_file(&p).unwrap();

        // A freshly written cache carries the current magic+version and loads.
        assert!(CdotMapper::bincode_is_current(&p));
        assert_eq!(
            CdotMapper::from_bincode_file(&p)
                .unwrap()
                .transcript_count(),
            1
        );

        // A legacy / headerless cache is detected as not-current and rejected
        // cleanly, rather than mis-deserialized.
        std::fs::write(&p, b"legacy-bincode-without-any-header-bytes").unwrap();
        assert!(!CdotMapper::bincode_is_current(&p));
        assert!(CdotMapper::from_bincode_file(&p).is_err());

        // Correct magic but a past or future schema version is also rejected,
        // with a message that says how to rebuild the cache.
        for version in [CDOT_BINCODE_VERSION - 1, CDOT_BINCODE_VERSION + 1] {
            let mut wrong_version = Vec::new();
            wrong_version.extend_from_slice(&CDOT_BINCODE_MAGIC);
            wrong_version.extend_from_slice(&version.to_le_bytes());
            wrong_version.extend_from_slice(&[0u8; 16]);
            std::fs::write(&p, &wrong_version).unwrap();
            assert!(!CdotMapper::bincode_is_current(&p));
            let error = CdotMapper::from_bincode_file(&p)
                .expect_err("another schema version must be refused")
                .to_string();
            assert!(
                error.contains(CDOT_CACHE_REBUILD_HINT),
                "v{version}: {error}"
            );
        }
    }

    /// A 0-based start of `u64::MAX` has no 1-based value, so the flat
    /// coordinates are refused rather than overflowing; `0` becomes `1`.
    #[test]
    fn flat_coordinates_refuse_an_overflowing_start() {
        let tx = |exons: Vec<[u64; 4]>, cds_start: Option<u64>| CdotTranscript {
            exons,
            cds_start,
            cds_end: Some(9),
            exon_cigars: Vec::new(),
            ..sample_transcript()
        };
        let flat = tx(vec![[100, 110, 0, 10]], Some(0))
            .flat_coordinates()
            .expect("in range");
        assert_eq!((flat.exons[0].start, flat.cds_start), (1, Some(1)));
        assert!(tx(vec![[100, 110, 0, 10]], Some(u64::MAX))
            .flat_coordinates()
            .is_none());
        assert!(tx(vec![[100, 110, u64::MAX, 10]], Some(0))
            .flat_coordinates()
            .is_none());
    }

    /// A flat cdot row that does not name its build is loaded under the
    /// loader's build without an established build; one that names the loader's
    /// build is established; one that names another build is that build's
    /// alignment only. `add_transcript` (whose caller states the build) marks a
    /// record established.
    #[test]
    fn flat_rows_record_whether_their_build_is_established() {
        let json = r#"{"transcripts": {
            "NM_UNNAMED.1": {"contig": "chr7", "strand": "+", "exons": [[1000, 1010, 0, 10]]},
            "NM_NAMED38.1": {"contig": "chr7", "strand": "+", "exons": [[1000, 1010, 0, 10]], "genome_build": "GRCh38"},
            "NM_NAMED37.1": {"contig": "chr7", "strand": "+", "exons": [[2000, 2010, 0, 10]], "genome_build": "GRCh37"}
        }}"#;
        let mut mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
        let established = |m: &CdotMapper, acc: &str, build: &str| {
            m.get_transcript_on_build_with_provenance(acc, build, true)
                .map(|(tx, established)| (tx.exons[0][0], established))
        };
        assert_eq!(
            established(&mapper, "NM_UNNAMED.1", "GRCh38"),
            Some((1000, false))
        );
        assert_eq!(
            established(&mapper, "NM_NAMED38.1", "GRCh38"),
            Some((1000, true))
        );
        assert_eq!(established(&mapper, "NM_NAMED38.1", "GRCh37"), None);
        assert_eq!(
            established(&mapper, "NM_NAMED37.1", "GRCh37"),
            Some((2000, true))
        );
        assert_eq!(established(&mapper, "NM_NAMED37.1", "GRCh38"), None);
        // The inexact lookup reports the record it resolved to.
        assert_eq!(
            mapper
                .get_transcript_with_provenance("NM_UNNAMED.9", false)
                .map(|(_, established)| established),
            Some(false)
        );

        let tx = mapper.get_transcript("NM_UNNAMED.1").unwrap().clone();
        mapper.add_transcript("NM_UNNAMED.1".to_string(), tx);
        assert_eq!(
            established(&mapper, "NM_UNNAMED.1", "GRCh38"),
            Some((1000, true))
        );
    }

    /// The deferred Ensembl source is read with the default build, so its
    /// rows are established only for a mapper on that build. A row
    /// established on another build is not this mapper's record; a row that
    /// names no build is returned unestablished.
    #[test]
    fn deferred_ensembl_rows_are_established_only_on_their_build() {
        let temp = tempfile::TempDir::new().unwrap();
        let ensembl = temp.path().join("ensembl.json");
        std::fs::write(
            &ensembl,
            r#"{"transcripts": {
                "ENST00000000001.1": {"genome_builds": {"GRCh38": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 1, 1, 10, "M10"]]}}},
                "ENST00000000004.1": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 0, 10]]}
            }}"#,
        )
        .unwrap();
        for (build, named, unnamed) in [
            ("GRCh38", Some(true), Some(false)),
            ("GRCh37", None, Some(false)),
        ] {
            let mut mapper =
                CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), build)
                    .unwrap();
            mapper.defer_ensembl_primary_merge(ensembl.clone());
            let established = |accession: &str| {
                mapper
                    .get_transcript_with_provenance(accession, true)
                    .map(|(_, established)| established)
            };
            assert_eq!(established("ENST00000000001.1"), named, "{build} mapper");
            assert_eq!(established("ENST00000000004.1"), unnamed, "{build} mapper");
        }
    }

    /// A deferred secondary source places its unnamed flat rows on the build it
    /// was deferred as, like an eager `load_secondary_build`, and keeps a row
    /// naming another build off it. JSON, rkyv and bincode sources agree.
    #[test]
    fn deferred_secondary_sources_place_unnamed_rows_on_their_build() {
        let temp = tempfile::TempDir::new().unwrap();
        let json = r#"{"transcripts": {
            "NM_UNNAMED.1": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 0, 10]]},
            "NM_NAMED38.1": {"contig": "chr7", "strand": "+", "exons": [[1999, 2009, 0, 10]], "genome_build": "GRCh38"}
        }}"#;
        let json_path = temp.path().join("grch37.json");
        std::fs::write(&json_path, json).unwrap();
        let loaded = CdotMapper::from_reader(json.as_bytes()).unwrap();
        let rkyv_path = temp.path().join("grch37.rkyv");
        loaded.to_rkyv_file(&rkyv_path).unwrap();
        let bincode_path = temp.path().join("grch37.bin");
        loaded.to_bincode_file(&bincode_path).unwrap();
        for path in [json_path, rkyv_path, bincode_path] {
            let mut mapper =
                CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), "GRCh38")
                    .unwrap();
            mapper.defer_secondary_build("GRCh37", path.clone());
            assert_eq!(
                mapper
                    .get_transcript_on_build_with_provenance("NM_UNNAMED.1", "GRCh37", true)
                    .map(|(tx, established)| (tx.exons[0][0], established)),
                Some((999, true)),
                "{}",
                path.display()
            );
            assert!(
                mapper
                    .get_transcript_on_build("NM_NAMED38.1", "GRCh37")
                    .is_none(),
                "{}",
                path.display()
            );
        }
    }

    /// A deferred Ensembl row that names a build is found on that build, and
    /// established there, whatever build the mapper or the Ensembl source was
    /// read with. A row that names no build stays unestablished.
    #[test]
    fn deferred_ensembl_rows_naming_a_build_are_found_on_it() {
        let temp = tempfile::TempDir::new().unwrap();
        let ensembl = temp.path().join("ensembl.json");
        std::fs::write(
            &ensembl,
            r#"{"transcripts": {
                "ENST00000000002.1": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 0, 10]], "genome_build": "GRCh37"},
                "ENST00000000003.1": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 0, 10]]}
            }}"#,
        )
        .unwrap();
        for build in ["GRCh37", "GRCh38"] {
            let mut mapper =
                CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), build)
                    .unwrap();
            mapper.defer_ensembl_primary_merge(ensembl.clone());
            let lookup = |accession: &str, on: &str| {
                mapper
                    .get_transcript_on_build_with_provenance(accession, on, true)
                    .map(|(_, established)| established)
            };
            assert_eq!(lookup("ENST00000000002.1", "GRCh37"), Some(true), "{build}");
            assert_eq!(lookup("ENST00000000002.1", "GRCh38"), None, "{build}");
            assert_ne!(lookup("ENST00000000003.1", build), Some(true), "{build}");
            // The lookups without provenance find the same record.
            for (accession, on, exact, sibling) in [
                ("ENST00000000002.1", "GRCh37", true, true),
                ("ENST00000000002.9", "GRCh37", false, true),
                ("ENST00000000002.1", "GRCh38", false, false),
            ] {
                assert_eq!(
                    mapper
                        .get_transcript_on_build_exact(accession, on)
                        .is_some(),
                    exact,
                    "{build} mapper, exact {accession} on {on}"
                );
                assert_eq!(
                    mapper.get_transcript_on_build(accession, on).is_some(),
                    sibling,
                    "{build} mapper, {accession} on {on}"
                );
            }
        }
    }

    /// On a GRCh37 mapper, a deferred Ensembl row naming GRCh37 sits in the
    /// Ensembl source's alternate view. The primary-build accessors find it
    /// there, as the provenance lookup does.
    #[test]
    fn primary_accessors_find_a_deferred_ensembl_row_naming_the_mapper_build() {
        let temp = tempfile::TempDir::new().unwrap();
        let ensembl = temp.path().join("ensembl.json");
        std::fs::write(
            &ensembl,
            r#"{"transcripts": {
                "ENST00000000002.1": {"contig": "chr7", "strand": "+", "exons": [[999, 1009, 0, 10]], "genome_build": "GRCh37"}
            }}"#,
        )
        .unwrap();
        let mut mapper =
            CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), "GRCh37")
                .unwrap();
        mapper.defer_ensembl_primary_merge(ensembl);
        let accession = "ENST00000000002.1";
        let start = |tx: Option<&CdotTranscript>| tx.map(|tx| tx.exons[0][0]);
        assert_eq!(start(mapper.get_transcript(accession)), Some(999));
        assert_eq!(start(mapper.get_transcript("ENST00000000002.2")), Some(999));
        assert_eq!(start(mapper.get_transcript_exact(accession)), Some(999));
        assert_eq!(
            start(mapper.get_transcript_exact("ENST00000000002.2")),
            None
        );
        assert!(mapper.has_transcript_exact(accession));
        assert!(!mapper.has_transcript_exact("ENST00000000002.2"));
        assert_eq!(mapper.transcript_genome_span(accession), Some((999, 1009)));
        assert_eq!(
            mapper
                .get_transcript_with_provenance(accession, true)
                .map(|(tx, established)| (tx.exons[0][0], established)),
            Some((999, true))
        );
    }

    /// The keyed lookups reach a deferred Ensembl row naming the mapper's build
    /// in the source's alternate view, and return its raw loaded key: a
    /// recognized PAR-Y ID falls back only within its own versions, never to
    /// its untagged twin, and the twin never to the PAR-Y row.
    #[test]
    fn keyed_lookups_find_a_deferred_ensembl_par_y_row_naming_the_mapper_build() {
        let temp = tempfile::TempDir::new().unwrap();
        let ensembl = temp.path().join("ensembl.json");
        std::fs::write(
            &ensembl,
            r#"{"transcripts": {
                "ENST00000000003.2_PAR_Y": {"contig": "chrY", "strand": "+", "exons": [[999, 1009, 0, 10]], "genome_build": "GRCh37"},
                "ENST00000000003.5": {"contig": "chrX", "strand": "+", "exons": [[4999, 5009, 0, 10]], "genome_build": "GRCh37"}
            }}"#,
        )
        .unwrap();
        let mut mapper =
            CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), "GRCh37")
                .unwrap();
        mapper.defer_ensembl_primary_merge(ensembl);
        let key = |hit: Option<(&str, &CdotTranscript)>| {
            hit.map(|(key, tx)| (key.to_string(), tx.exons[0][0]))
        };
        for (requested, expected) in [
            ("ENST00000000003.2_PAR_Y", ("ENST00000000003.2_PAR_Y", 999)),
            ("ENST00000000003.1_PAR_Y", ("ENST00000000003.2_PAR_Y", 999)),
            ("ENST00000000003.5", ("ENST00000000003.5", 4999)),
            ("ENST00000000003.1", ("ENST00000000003.5", 4999)),
        ] {
            let expected = Some((expected.0.to_string(), expected.1));
            assert_eq!(
                key(mapper.get_transcript_with_key(requested)),
                expected,
                "{requested}"
            );
            assert_eq!(
                key(mapper.get_transcript_on_build_with_key(requested, "GRCh37")),
                expected,
                "{requested}"
            );
        }
        assert_eq!(
            key(mapper.get_transcript_exact_with_key("ENST00000000003.2_PAR_Y")),
            Some(("ENST00000000003.2_PAR_Y".to_string(), 999))
        );
        assert_eq!(
            key(mapper.get_transcript_exact_with_key("ENST00000000003.1_PAR_Y")),
            None
        );
    }

    /// `merge_primary_build` reads the source with the default build, so a row
    /// naming the destination's own build arrives in the source's alternate
    /// view. It is merged into the primary map unless the destination already
    /// has that record.
    #[test]
    fn merging_keeps_rows_that_name_the_destination_build() {
        let temp = tempfile::TempDir::new().unwrap();
        let source = temp.path().join("source.json");
        std::fs::write(
            &source,
            r#"{"transcripts": {
                "NM_NEW.1": {"contig": "chr7", "strand": "+", "exons": [[1000, 1010, 0, 10]], "genome_build": "GRCh37"},
                "NM_KEEP.1": {"contig": "chr7", "strand": "+", "exons": [[2000, 2010, 0, 10]], "genome_build": "GRCh37"}
            }}"#,
        )
        .unwrap();
        let mut mapper = CdotMapper::from_reader_with_build(
            r#"{"transcripts": {"NM_KEEP.1": {"contig": "chr7", "strand": "+", "exons": [[5000, 5010, 0, 10]], "genome_build": "GRCh37"}}}"#.as_bytes(),
            "GRCh37",
        )
        .unwrap();
        let kept = mapper
            .get_transcript_exact("NM_KEEP.1")
            .unwrap()
            .exons
            .clone();
        assert_eq!(mapper.merge_primary_build(&source).unwrap(), 1);
        assert_eq!(
            mapper
                .get_transcript_on_build_with_provenance("NM_NEW.1", "GRCh37", true)
                .map(|(tx, established)| (tx.exons[0][0], established)),
            Some((1000, true))
        );
        assert_eq!(
            mapper.get_transcript_exact("NM_KEEP.1").unwrap().exons,
            kept
        );
    }

    /// Two alternate-build siblings with the same numeric version resolve the
    /// same way in either source order: the canonical spelling wins.
    #[test]
    fn equal_version_alternate_siblings_resolve_deterministically() {
        let row = |start: u64| {
            format!(
                r#"{{"start_codon": 0, "stop_codon": 9, "genome_builds": {{"GRCh37": {{"contig": "chr7", "strand": "+", "exons": [[{start}, {}, 1, 1, 10, "M10"]]}}}}}}"#,
                start + 10
            )
        };
        for order in [["NM_TIE.1", "NM_TIE.01"], ["NM_TIE.01", "NM_TIE.1"]] {
            let starts = |id: &str| if id == "NM_TIE.1" { 999 } else { 1999 };
            let json = format!(
                r#"{{"transcripts": {{"{}": {}, "{}": {}}}}}"#,
                order[0],
                row(starts(order[0])),
                order[1],
                row(starts(order[1]))
            );
            let mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
            assert_eq!(
                mapper
                    .get_transcript_on_build("NM_TIE", "GRCh37")
                    .map(|tx| tx.exons[0][0]),
                Some(1000),
                "{order:?}"
            );
        }
    }

    /// A mapper with no primary build reads only its primary map, so a merge
    /// keeps every merged row there, unestablished.
    #[test]
    fn merging_into_a_mapper_without_a_build_keeps_rows_reachable() {
        let json = r#"{"transcripts": {
            "NM_NESTED38.1": {"genome_builds": {"GRCh38": {"contig": "chr7", "strand": "+", "exons": [[3000, 3010, 1, 1, 10, "M10"]]}}}
        }}"#;
        let mut mapper = CdotMapper::new();
        mapper.primary_build = None;
        mapper.absorb_primary_build(CdotMapper::from_reader(json.as_bytes()).unwrap());
        assert_eq!(
            mapper
                .get_transcript_on_build_with_provenance("NM_NESTED38.1", "GRCh38", true)
                .map(|(tx, established)| (tx.exons[0][0], established)),
            Some((3001, false))
        );
    }

    /// A source read with the default build and layered as another build
    /// contributes only the rows that did not name a build; a source merged
    /// into a primary build of its own keeps its established rows on their
    /// build and its unnamed rows unestablished.
    #[test]
    fn layered_sources_keep_each_row_on_its_build() {
        let json = r#"{"transcripts": {
            "NM_UNNAMED.1": {"contig": "chr7", "strand": "+", "exons": [[1000, 1010, 0, 10]]},
            "NM_NESTED38.1": {"genome_builds": {"GRCh38": {"contig": "chr7", "strand": "+", "exons": [[3000, 3010, 1, 1, 10, "M10"]]}}}
        }}"#;

        let mut layered =
            CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), "GRCh38")
                .unwrap();
        let source = CdotMapper::from_reader(json.as_bytes()).unwrap();
        layered.absorb_secondary_build(source, "GRCh37");
        assert!(layered
            .get_transcript_on_build_exact("NM_UNNAMED.1", "GRCh37")
            .is_some());
        assert!(
            layered
                .get_transcript_on_build_exact("NM_NESTED38.1", "GRCh37")
                .is_none(),
            "a GRCh38 alignment must not be layered as GRCh37"
        );

        let mut merged =
            CdotMapper::from_reader_with_build(r#"{"transcripts": {}}"#.as_bytes(), "GRCh37")
                .unwrap();
        let source = CdotMapper::from_reader(json.as_bytes()).unwrap();
        merged.absorb_primary_build(source);
        assert_eq!(
            merged
                .get_transcript_on_build_with_provenance("NM_UNNAMED.1", "GRCh37", true)
                .map(|(_, established)| established),
            Some(false)
        );
        assert!(merged
            .get_transcript_on_build_exact("NM_NESTED38.1", "GRCh37")
            .is_none());
        assert_eq!(
            merged
                .get_transcript_on_build_exact("NM_NESTED38.1", "GRCh38")
                .map(|tx| tx.exons[0][0]),
            // cdot's nested exon starts are 0-based.
            Some(3001)
        );
    }

    /// #972 round-trip: `cds_start_incomplete = true` must survive the legacy
    /// bincode snapshot (`CdotTranscriptSnapshotRef` write -> `CdotTranscriptSnapshot`
    /// read -> `From`). Without this the flag is silently dropped by the `.bin`
    /// cache and every transcript loaded from it rehydrates as "complete"
    /// regardless of the source JSON.
    #[test]
    fn test_bincode_cds_start_incomplete_round_trips() {
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.bin");

        let mut tx = sample_transcript();
        tx.cds_start_incomplete = true;

        let mut m = CdotMapper::new();
        m.add_transcript("NM_000001.1".to_string(), tx);
        m.to_bincode_file(&p).unwrap();

        let loaded = CdotMapper::from_bincode_file(&p).unwrap();
        let loaded_tx = loaded.get_transcript("NM_000001.1").unwrap();
        assert!(loaded_tx.cds_start_incomplete);
    }

    // =========================================================================
    // CIGAR parsing tests
    // =========================================================================

    #[test]
    fn test_parse_cigar_simple_match() {
        let ops = parse_cigar("M185").unwrap();
        assert_eq!(ops, vec![CigarOp::Match(185)]);
    }

    #[test]
    fn test_parse_cigar_with_insertion() {
        let ops = parse_cigar("M185 I3 M250").unwrap();
        assert_eq!(
            ops,
            vec![
                CigarOp::Match(185),
                CigarOp::Insertion(3),
                CigarOp::Match(250),
            ]
        );
    }

    #[test]
    fn test_parse_cigar_with_deletion() {
        let ops = parse_cigar("M504 D2 M123").unwrap();
        assert_eq!(
            ops,
            vec![
                CigarOp::Match(504),
                CigarOp::Deletion(2),
                CigarOp::Match(123),
            ]
        );
    }

    #[test]
    fn test_parse_cigar_complex() {
        let ops = parse_cigar("M6 D1 M4 I2 M3").unwrap();
        assert_eq!(
            ops,
            vec![
                CigarOp::Match(6),
                CigarOp::Deletion(1),
                CigarOp::Match(4),
                CigarOp::Insertion(2),
                CigarOp::Match(3),
            ]
        );
    }

    #[test]
    fn test_parse_cigar_empty() {
        let ops = parse_cigar("").unwrap();
        assert!(ops.is_empty());
    }

    #[test]
    fn test_parse_cigar_whitespace_only() {
        let ops = parse_cigar("   ").unwrap();
        assert!(ops.is_empty());
    }

    #[test]
    fn test_parse_cigar_invalid_operation() {
        let result = parse_cigar("X5");
        assert!(result.is_err());
    }

    #[test]
    fn test_parse_cigar_invalid_length() {
        let result = parse_cigar("Mabc");
        assert!(result.is_err());
    }

    #[test]
    fn test_parse_cigar_too_short_token() {
        let result = parse_cigar("M");
        assert!(result.is_err());
    }

    // -------------------------------------------------------------------------
    // Issue #332: multi-build retention. A cdot JSON with `genome_builds` for
    // both GRCh37 and GRCh38 must yield a mapper that can return the
    // transcript on either build via `get_transcript_on_build`.
    // -------------------------------------------------------------------------

    fn multi_build_cdot_json() -> &'static str {
        r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000017.10",
                            "strand": "+",
                            "exons": [[48263025, 48263098, 1, 0, 73, "M73"]]
                        },
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "+",
                            "exons": [[50184096, 50184169, 1, 0, 73, "M73"]]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 60
                }
            }
        }
        "#
    }

    #[test]
    fn test_get_transcript_on_build_returns_correct_contig() {
        let json = multi_build_cdot_json();
        // Primary build = GRCh38.
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();

        let tx38 = mapper
            .get_transcript_on_build("NM_000088.3", "GRCh38")
            .expect("GRCh38 view must be present");
        assert_eq!(tx38.contig, "NC_000017.11");

        let tx37 = mapper
            .get_transcript_on_build("NM_000088.3", "GRCh37")
            .expect("GRCh37 view must be retained even when GRCh38 is primary");
        assert_eq!(tx37.contig, "NC_000017.10");
    }

    #[test]
    fn load_secondary_build_counts_genome_builds_nested_transcripts() {
        // Regression for the misleading "Loaded 0 GRCh37 transcripts" log. Real
        // cdot files nest their alignments under `genome_builds`, and the
        // path-based `load_secondary_build` loads via `load()` using the default
        // build — so a GRCh37-nested file's *primary* (default-build) view is
        // empty and the transcripts arrive through the alt-build fold. The
        // reported count must reflect what is actually queryable for the build,
        // not the empty primary view (which previously logged "0").
        let secondary_grch37_json = r#"
        {
            "transcripts": {
                "NM_000001.1": {
                    "gene_name": "GENE_A",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000001.10",
                            "strand": "+",
                            "exons": [[100, 200, 1, 0, 100, "M100"]]
                        }
                    }
                },
                "NM_000002.1": {
                    "gene_name": "GENE_B",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000001.10",
                            "strand": "+",
                            "exons": [[300, 400, 1, 0, 100, "M100"]]
                        }
                    }
                }
            }
        }
        "#;
        // Primary mapper on GRCh38; write the GRCh37 secondary to a temp file
        // (no sibling cache) so `load_secondary_build` parses the JSON via the
        // default-build `load()` path that exhibited the miscount.
        let mut mapper = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        let temp_dir = tempfile::TempDir::new().unwrap();
        let path = temp_dir.path().join("grch37.json");
        std::fs::write(&path, secondary_grch37_json).unwrap();

        let count = mapper.load_secondary_build(&path, "GRCh37").unwrap();
        assert_eq!(
            count, 2,
            "secondary load must count the GRCh37-nested transcripts, not the empty primary view"
        );
        // And the data is genuinely queryable on GRCh37 (not just counted).
        assert!(
            mapper
                .get_transcript_on_build("NM_000002.1", "GRCh37")
                .is_some(),
            "GRCh37-nested transcript must be resolvable after secondary load"
        );
    }

    #[test]
    fn test_get_transcript_on_build_primary_build_grch37() {
        let json = multi_build_cdot_json();
        // Primary build = GRCh37.
        let mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh37").unwrap();

        let tx37 = mapper
            .get_transcript_on_build("NM_000088.3", "GRCh37")
            .expect("primary build access via get_transcript_on_build");
        assert_eq!(tx37.contig, "NC_000017.10");

        let tx38 = mapper
            .get_transcript_on_build("NM_000088.3", "GRCh38")
            .expect("non-primary GRCh38 view must be retained");
        assert_eq!(tx38.contig, "NC_000017.11");
    }

    #[test]
    fn test_available_builds_for_multi_build_input() {
        let json = multi_build_cdot_json();
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();
        let mut builds = mapper.available_builds_for("NM_000088.3");
        builds.sort();
        assert_eq!(builds, vec!["GRCh37".to_string(), "GRCh38".to_string()]);
    }

    #[test]
    fn test_available_builds_for_unknown_accession() {
        let json = multi_build_cdot_json();
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();
        assert!(mapper.available_builds_for("NM_999999.1").is_empty());
    }

    #[test]
    fn test_available_builds_for_includes_deferred_build() {
        let secondary_grch37_json = r#"
        {
            "transcripts": {
                "NM_000001.1": {
                    "gene_name": "GENE_A",
                    "genome_builds": {
                        "GRCh37": { "contig": "NC_000001.10", "strand": "+", "exons": [[100, 200, 1, 0, 100, "M100"]] }
                    }
                }
            }
        }
        "#;
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("grch37.json");
        std::fs::write(&path, secondary_grch37_json).unwrap();

        let mut lazy = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        lazy.defer_secondary_build("GRCh37", path);

        let mut builds = lazy.available_builds_for("NM_000001.1");
        builds.sort();
        assert_eq!(
            builds,
            vec!["GRCh37".to_string()],
            "deferred GRCh37 must be the sole available build"
        );
    }

    // ---- #964: deferred Ensembl primary merge -----------------------------

    /// Primary RefSeq mapper (NM_000088.3 on NC_000001.11, exon2 [2000,2200])
    /// with a deferred Ensembl cdot (ENST00000375549.8 on the same contig,
    /// overlapping exon [2000,2200]). Returns the mapper plus the `TempDir`
    /// backing the deferred file — kept alive so the deferred path stays valid.
    fn deferred_ensembl_fixture() -> (CdotMapper, tempfile::TempDir) {
        let ensembl_json = r#"
        {
            "transcripts": {
                "ENST00000375549.8": {
                    "gene_name": "SDHD",
                    "genome_builds": {
                        "GRCh38": { "contig": "NC_000001.11", "strand": "+", "exons": [[2000, 2200, 1, 0, 200, "M200"]] }
                    }
                }
            }
        }
        "#;
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("cdot-ensembl.GRCh38.json");
        std::fs::write(&path, ensembl_json).unwrap();

        let mut mapper = CdotMapper::new();
        mapper.add_transcript("NM_000088.3".to_string(), sample_transcript());
        mapper.defer_ensembl_primary_merge(path);
        (mapper, dir)
    }

    #[test]
    fn deferred_ensembl_resolves_lazily_and_refseq_never_triggers() {
        let (mapper, _dir) = deferred_ensembl_fixture();

        // Nothing materialized at construction.
        assert!(
            !mapper.deferred_ensembl_loaded(),
            "deferring must not load the Ensembl cdot up front"
        );

        // A RefSeq hit resolves without materializing the Ensembl mapper.
        assert!(mapper.get_transcript("NM_000088.3").is_some());
        assert!(
            !mapper.deferred_ensembl_loaded(),
            "a RefSeq lookup must not materialize the deferred Ensembl mapper"
        );

        // A RefSeq MISS (non-ENS*) also must not trigger it.
        assert!(mapper.get_transcript("NM_999999.9").is_none());
        assert!(
            !mapper.deferred_ensembl_loaded(),
            "a non-Ensembl miss must not materialize the deferred Ensembl mapper"
        );

        // The first ENS* lookup resolves via the deferred mapper, materializing
        // it exactly once.
        let enst = mapper.get_transcript("ENST00000375549.8");
        assert_eq!(
            enst.and_then(|t| t.gene_name.as_deref()),
            Some("SDHD"),
            "deferred Ensembl transcript must resolve on first ENS* use"
        );
        assert!(
            mapper.deferred_ensembl_loaded(),
            "first ENS* use materializes the deferred Ensembl mapper"
        );
    }

    #[test]
    fn deferred_ensembl_version_fallback() {
        let (mapper, _dir) = deferred_ensembl_fixture();
        // An unversioned Ensembl accession resolves via the deferred mapper's own
        // base->versioned fallback (ENST00000375549 -> .8).
        assert!(
            mapper.get_transcript("ENST00000375549").is_some(),
            "deferred Ensembl lookup must apply the mapper's version fallback"
        );
    }

    #[test]
    fn has_transcript_exact_consults_deferred_ensembl() {
        let (mapper, _dir) = deferred_ensembl_fixture();
        // The exact-presence probe must agree with `get_transcript_exact` for a
        // versioned Ensembl accession resolved via the deferred mapper (#964) —
        // otherwise a presence check false-negatives while the lookup succeeds.
        assert!(
            mapper.has_transcript_exact("ENST00000375549.8"),
            "has_transcript_exact must consult the deferred Ensembl mapper"
        );
        // Exact means exact: an unversioned ENST is not a hit (no version fallback).
        assert!(
            !mapper.has_transcript_exact("ENST00000375549"),
            "has_transcript_exact must not apply version fallback"
        );
        // A non-Ensembl exact probe is unaffected (and never materializes Ensembl).
        assert!(!mapper.has_transcript_exact("NM_999999.9"));
    }

    #[test]
    fn a_poisoned_record_reports_absent_so_presence_agrees_with_lookup() {
        // A record that fails tag validation on materialization is poisoned and
        // the lookup declines it. Presence must follow: the index-only
        // `contains` used to still report the accession present, so
        // `has_transcript_exact` claimed a record `get_transcript_exact` then
        // refused — the exact disagreement the #331 base-synthesis caller keys
        // on must never happen.
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path().join("cdot.rkyv");
        // Strand tag 7 is out of range: a structurally valid archive whose one
        // record fails tag validation when touched.
        std::fs::write(&p, rkyv_cache::archive_bytes_with_tags(7, 0)).unwrap();
        let mapper = CdotMapper::from_rkyv_file(&p).expect("lazy load defers tag validation");

        // Materializing the record poisons it; the lookup returns None.
        assert!(
            mapper.get_transcript_exact("NM_000088.3").is_none(),
            "an out-of-range strand tag must not resolve"
        );
        // Presence now agrees with the lookup rather than contradicting it.
        assert!(
            !mapper.has_transcript_exact("NM_000088.3"),
            "a poisoned record must report absent once its decode has failed"
        );
        // The count and the enumeration exclude it too, so all three presence
        // surfaces agree with the lookup rather than only `contains`.
        assert_eq!(
            mapper.transcript_count(),
            0,
            "a poisoned record must not be counted"
        );
        assert!(
            mapper.transcript_ids().next().is_none(),
            "a poisoned record must not be enumerated"
        );
    }

    #[test]
    fn clone_preserves_a_loaded_deferred_ensembl_mapper() {
        // #1156: cloning must carry the resolved deferred Ensembl mapper, not
        // reset it. A reset makes the clone re-read (and re-parse) the deferred
        // cdot from disk on its next ENS* lookup; `ferro project` clones the
        // mapper per call, so that cost would repeat every time.
        let (mapper, _dir) = deferred_ensembl_fixture();
        assert!(mapper.get_transcript("ENST00000375549.8").is_some());
        assert!(
            mapper.deferred_ensembl_loaded(),
            "precondition: the deferred Ensembl mapper is loaded before the clone"
        );

        let copy = mapper.clone();
        assert!(
            copy.deferred_ensembl_loaded(),
            "a clone must carry the already-loaded deferred Ensembl mapper, not reset it"
        );
        assert_eq!(
            copy.get_transcript("ENST00000375549.8")
                .and_then(|t| t.gene_name.as_deref()),
            Some("SDHD"),
            "the carried-over deferred mapper still resolves"
        );
    }

    #[test]
    fn a_degenerate_genome_span_is_declined_on_the_overlay_path() {
        // #1156 outside-diff: the archive branch drops a transcript whose exons
        // fold to a degenerate span (`max <= min`), so the overlay (JSON) branch
        // must too — otherwise `transcript_genome_span` answers `None` for an
        // archive-backed mapper and `Some((lo, lo))` for a JSON-loaded one on
        // the same data, and `project_single_inner` could decline on one path
        // and project on the other.
        let mut mapper = CdotMapper::new();
        mapper.add_transcript("NM_000088.3".to_string(), sample_transcript());
        let degenerate = CdotTranscript {
            gene_name: None,
            contig: "NC_000001.11".to_string(),
            strand: Strand::Plus,
            exons: vec![[500, 500, 0, 0]], // zero-width: start == end
            cds_start: None,
            cds_end: None,
            exon_cigars: Vec::new(),
            gene_id: None,
            protein: None,
            cds_start_incomplete: false,
        };
        mapper.add_transcript("NM_DEGEN.1".to_string(), degenerate);

        assert!(
            mapper.transcript_genome_span("NM_000088.3").is_some(),
            "a transcript with a real span keeps it"
        );
        assert_eq!(
            mapper.transcript_genome_span("NM_DEGEN.1"),
            None,
            "a degenerate span is declined on the overlay path, matching the archive path"
        );
    }

    #[test]
    fn a_degenerate_overlay_shadowing_an_archived_accession_drops_the_stale_span() {
        // #1156 review: the archive loop inserts a span for every archived
        // accession. If a runtime overlay then shadows one with a degenerate
        // record (`max <= min`), `build_transcript_genome_spans` must drop the
        // stale archived entry rather than leave it behind. Otherwise
        // `transcript_genome_span` returns the archived extents while
        // `get_transcript` returns the degenerate overlay record, so the span
        // and the record disagree.
        let (_t, p) = archive_from_json(two_transcript_cdot_json());
        let mut mapper = CdotMapper::from_rkyv_file(&p).unwrap();

        // Shadow the archived accession at runtime with a zero-width record.
        let degenerate = CdotTranscript {
            gene_name: Some("OVERLAY".to_string()),
            contig: "NC_000017.11".to_string(),
            strand: Strand::Minus,
            exons: vec![[50184096, 50184096, 0, 0]], // zero-width: start == end
            cds_start: None,
            cds_end: None,
            exon_cigars: Vec::new(),
            gene_id: None,
            protein: None,
            cds_start_incomplete: false,
        };
        mapper.add_transcript("NM_000088.3".to_string(), degenerate);

        // The overlay record is what `get_transcript` returns...
        assert_eq!(
            mapper
                .get_transcript("NM_000088.3")
                .unwrap()
                .gene_name
                .as_deref(),
            Some("OVERLAY"),
            "the overlay must shadow the archived record",
        );
        // ...so the span table must agree and not retain the archived span.
        assert_eq!(
            mapper.transcript_genome_span("NM_000088.3"),
            None,
            "a degenerate overlay shadowing an archived accession must drop the stale archived span",
        );
        // The untouched archived accession keeps its span.
        assert!(
            mapper.transcript_genome_span("NM_000089.4").is_some(),
            "an unshadowed archived accession keeps its real span",
        );
    }

    #[test]
    fn genomic_enumeration_does_not_consult_deferred_ensembl() {
        let (mapper, _dir) = deferred_ensembl_fixture();
        // Genomic-overlap enumeration is RefSeq-scoped (#933), so it must NOT
        // consult (or materialize) the deferred Ensembl mapper — even at a
        // position an Ensembl transcript overlaps. Only the primary RefSeq hit
        // is returned, and the Ensembl cdot stays unloaded.
        let hits = mapper.transcripts_at_position("NC_000001.11", 2050);
        let ids: Vec<&str> = hits.iter().map(|(id, _)| *id).collect();
        assert_eq!(
            ids,
            vec!["NM_000088.3"],
            "enumeration returns only the RefSeq overlap: {ids:?}"
        );
        assert!(
            !mapper.deferred_ensembl_loaded(),
            "genomic enumeration must not materialize the deferred Ensembl mapper"
        );
    }

    #[test]
    fn transcript_genome_span_resolves_deferred_ensembl() {
        let (mapper, _dir) = deferred_ensembl_fixture();
        // A DIRECT span lookup for a known Ensembl transcript must consult the
        // deferred Ensembl mapper, mirroring `get_transcript` (this is not the
        // RefSeq-scoped genomic *enumeration* of #933). Before the fix the span
        // side-table was built only from the primary RefSeq map, so every ENST
        // returned `None` — which made genome-pivot projection onto any Ensembl
        // transcript fail with `ReferenceNotFound`.
        // Value reflects ferro's stored 1-based exon coordinates (the raw 0-based
        // cdot `[2000, 2200]` is `+1`-converted on ingestion) — the SAME builder
        // and convention RefSeq spans use, so Ensembl is consistent with RefSeq.
        assert_eq!(
            mapper.transcript_genome_span("ENST00000375549.8"),
            Some((2001, 2201)),
            "Ensembl transcript genome span must resolve via the deferred mapper"
        );
        // The primary RefSeq span still resolves, and a non-Ensembl miss stays None.
        assert!(mapper.transcript_genome_span("NM_000088.3").is_some());
        assert_eq!(mapper.transcript_genome_span("NM_999999.9"), None);
        // The build-aware variant on the primary build agrees.
        assert_eq!(
            mapper.transcript_genome_span_on_build("ENST00000375549.8", "GRCh38"),
            Some((2001, 2201)),
        );
    }

    #[test]
    fn test_get_transcript_on_build_version_fallback_in_alt() {
        // NM_000088.4 falls back to NM_000088.3 inside the alt-build map too.
        let json = multi_build_cdot_json();
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();
        let tx37 = mapper
            .get_transcript_on_build("NM_000088.4", "GRCh37")
            .expect("version fallback inside alt-build map");
        assert_eq!(tx37.contig, "NC_000017.10");
    }

    #[test]
    fn test_get_transcript_on_build_alt_version_fallback_picks_highest() {
        // When the alt-build map holds multiple versions of the same base
        // (e.g. NM_000088.3 and NM_000088.4), the version fallback must
        // deterministically prefer the highest numeric version. Pre-fix this
        // iterated the HashMap and returned whichever versioned key the hasher
        // landed on first.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000017.10",
                            "strand": "+",
                            "exons": [[48263025, 48263098, 1, 0, 73, "M73"]]
                        },
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "+",
                            "exons": [[50184096, 50184169, 1, 0, 73, "M73"]]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 60
                },
                "NM_000088.4": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000017.10",
                            "strand": "+",
                            "exons": [[48263025, 48263198, 1, 0, 173, "M173"]]
                        },
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "+",
                            "exons": [[50184096, 50184269, 1, 0, 173, "M173"]]
                        }
                    },
                    "start_codon": 20,
                    "stop_codon": 160
                }
            }
        }
        "#;
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();
        // Primary build = GRCh38, so the GRCh37 alt map holds both .3 and .4.
        // Querying with .2 (absent) forces the version fallback.
        let tx = mapper
            .get_transcript_on_build("NM_000088.2", "GRCh37")
            .expect("version fallback must find a sibling");
        assert_eq!(
            tx.cds_start,
            Some(20),
            "alt-build fallback must deterministically pick the highest version (.4 over .3)"
        );
    }

    #[test]
    fn test_get_transcript_primary_version_fallback_picks_highest() {
        // Same determinism guarantee as the alt-build path, but for the primary
        // build's base->versioned fallback. The cdot file deserializes its
        // transcripts into a HashMap, so `add_transcript` runs in a
        // nondeterministic order; `base_to_versioned` must still map a base
        // accession to its highest version rather than whichever the hasher
        // inserted last. Pre-fix, requesting an absent version (.2) resolved to
        // .3 or .4 arbitrarily across runs, shifting CDS coordinates downstream.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "+",
                            "exons": [[50184096, 50184169, 1, 0, 73, "M73"]]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 60
                },
                "NM_000088.4": {
                    "gene_name": "COL1A1",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000017.11",
                            "strand": "+",
                            "exons": [[50184096, 50184269, 1, 0, 173, "M173"]]
                        }
                    },
                    "start_codon": 20,
                    "stop_codon": 160
                }
            }
        }
        "#;
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();
        // .2 is absent, forcing the base->versioned fallback on the primary build.
        let tx = mapper
            .get_transcript("NM_000088.2")
            .expect("version fallback must find a sibling");
        assert_eq!(
            tx.cds_start,
            Some(20),
            "primary-build base->version fallback must deterministically pick \
             the highest version (.4 over .3)"
        );
    }

    /// JSON with only `NM_000088.3` and `.4` present (no `.2`), used to contrast
    /// fuzzy vs. exact resolution.
    fn version_skew_mapper() -> CdotMapper {
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": { "GRCh38": {
                        "contig": "NC_000017.11", "strand": "+",
                        "exons": [[50184096, 50184169, 1, 0, 73, "M73"]]
                    }},
                    "start_codon": 10, "stop_codon": 60
                },
                "NM_000088.4": {
                    "gene_name": "COL1A1",
                    "genome_builds": { "GRCh38": {
                        "contig": "NC_000017.11", "strand": "+",
                        "exons": [[50184096, 50184269, 1, 0, 173, "M173"]]
                    }},
                    "start_codon": 20, "stop_codon": 160
                }
            }
        }
        "#;
        CdotMapper::from_reader(json.as_bytes()).unwrap()
    }

    // #714: `get_transcript_exact` must NOT substitute a sibling version. An
    // absent exact version returns `None`, where the fuzzy `get_transcript`
    // returns a different version — pairing that frame with the requested
    // version's sequence is what silently mis-normalizes `c.` variants.
    #[test]
    fn test_get_transcript_exact_does_not_version_fuzz() {
        let mapper = version_skew_mapper();
        // Absent exact version: fuzzy finds a sibling, exact returns None.
        assert!(
            mapper.get_transcript("NM_000088.2").is_some(),
            "fuzzy get_transcript still resolves an absent version to a sibling"
        );
        assert!(
            mapper.get_transcript_exact("NM_000088.2").is_none(),
            "exact lookup must NOT substitute a sibling version (#714)"
        );
        // Present exact versions resolve to their OWN frame.
        assert_eq!(
            mapper
                .get_transcript_exact("NM_000088.3")
                .map(|t| t.cds_start),
            Some(Some(10)),
            "exact .3 must return .3's own CDS frame"
        );
        assert_eq!(
            mapper
                .get_transcript_exact("NM_000088.4")
                .map(|t| t.cds_start),
            Some(Some(20)),
            "exact .4 must return .4's own CDS frame"
        );
    }

    // #714: the build-aware exact lookup is also version-exact on the primary
    // build (the path the normalize transcript resolution uses with no hint).
    #[test]
    fn test_get_transcript_on_build_exact_no_version_fuzz_primary() {
        let mapper = version_skew_mapper();
        assert!(
            mapper
                .get_transcript_on_build_exact("NM_000088.2", "GRCh38")
                .is_none(),
            "build-exact lookup must not substitute a sibling on the primary build (#714)"
        );
        assert_eq!(
            mapper
                .get_transcript_on_build_exact("NM_000088.4", "GRCh38")
                .map(|t| t.cds_start),
            Some(Some(20)),
            "build-exact lookup resolves the exact version when present"
        );
    }

    // #718: cross-build version-exact lookup finds a version present only in a
    // secondary build (its build-independent CDS frame), without fuzzing to a
    // sibling in the primary build.
    #[test]
    fn test_get_transcript_exact_any_build_finds_secondary_build_version() {
        // .3 is in the primary (GRCh38) build; .2 is ONLY in the alt (GRCh37)
        // build. .2 must be found with its OWN CDS (start_codon 5), never .3's.
        let json = r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "genome_builds": { "GRCh38": {
                        "contig": "NC_000017.11", "strand": "+",
                        "exons": [[50184096, 50184169, 1, 0, 73, "M73"]]
                    }},
                    "start_codon": 20, "stop_codon": 60
                },
                "NM_000088.2": {
                    "gene_name": "COL1A1",
                    "genome_builds": { "GRCh37": {
                        "contig": "NC_000017.10", "strand": "+",
                        "exons": [[48263025, 48263098, 1, 0, 73, "M73"]]
                    }},
                    "start_codon": 5, "stop_codon": 60
                }
            }
        }
        "#;
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();
        // Primary (GRCh38) exact lookup does not see .2 (it lives only in GRCh37).
        assert!(
            mapper.get_transcript_exact("NM_000088.2").is_none(),
            "primary-build exact lookup must not see a secondary-build-only version"
        );
        // Cross-build exact lookup finds .2's OWN frame (start_codon 5), not .3's (20).
        assert_eq!(
            mapper
                .get_transcript_exact_any_build("NM_000088.2")
                .map(|t| t.cds_start),
            Some(Some(5)),
            "must return .2's own CDS from the secondary build, never a sibling's (#718)"
        );
        // A version present in NO build is still not invented.
        assert!(
            mapper
                .get_transcript_exact_any_build("NM_000088.9")
                .is_none(),
            "must not resolve a version absent from every build"
        );
    }

    #[test]
    fn test_accession_version_parsing() {
        assert_eq!(accession_version("NM_003002.4"), Some(4));
        assert_eq!(accession_version("NM_003002.10"), Some(10));
        assert_eq!(accession_version("NM_003002"), None);
        assert_eq!(accession_version("LRG_1t1"), None);
        // Versionless accessions both yield `None`; the `>` tie-break comparison
        // in `base_to_versioned` insertion evaluates to `false`, so the existing
        // entry is kept — the fallback is stable for unversioned ids.
        assert_eq!(accession_version("LRG_1t2"), accession_version("LRG_1t1"));
    }

    #[test]
    fn test_protein_accession_parsed_from_cdot() {
        // cdot records the CDS protein accession per transcript. The loader
        // must surface it on `CdotTranscript.protein` so the projector emits
        // the correct `p.` accession (here NP_000068.1). Without it the
        // projector falls back to the transcript id (#310); it never infers
        // NP_000077.4 from NM_000077.4 by preserving the number, which is wrong
        // whenever the NP number differs from the NM number (#808).
        let json = r#"
        {
            "transcripts": {
                "NM_000077.4": {
                    "gene_name": "CDKN2A",
                    "protein": "NP_000068.1",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000009.12",
                            "strand": "+",
                            "exons": [[21967750, 21968240, 1, 0, 490, "M490"]]
                        }
                    },
                    "start_codon": 10,
                    "stop_codon": 60
                }
            }
        }
        "#;
        let mapper = CdotMapper::from_reader(json.as_bytes()).unwrap();
        let tx = mapper
            .get_transcript_on_build("NM_000077.4", "GRCh38")
            .expect("transcript present");
        assert_eq!(
            tx.protein.as_deref(),
            Some("NP_000068.1"),
            "cdot `protein` field must be plumbed onto CdotTranscript.protein"
        );
    }

    // -------------------------------------------------------------------------
    // #389 follow-up: primary_build() returns Option, and bincode loads that
    // pre-date the primary_build field must surface as None rather than
    // fabricating "GRCh38" (which mis-stamps GRCh37 snapshots).
    // -------------------------------------------------------------------------

    /// Legacy archives can lack primary-build provenance. The service must
    /// not resolve their chromosome aliases using the client's build label.
    #[cfg(feature = "web-service")]
    #[tokio::test]
    async fn service_unknown_build_requires_independent_contig_identity() {
        use crate::service::config::ServiceConfig;
        use crate::service::handlers::vcf_convert::vcf_to_hgvs;
        use crate::service::server::{AppState, HealthCache};
        use crate::service::tools::ToolManager;
        use crate::service::types::{GenomeBuild, VcfToHgvsRequest};
        use axum::{extract::State, response::Json};
        use std::sync::Arc;

        for contig in ["chr7", "NC_000007.14", "NC_000007.13"] {
            for build in [GenomeBuild::GRCh37, GenomeBuild::GRCh38] {
                let mut mapper = CdotMapper::new();
                // Simulate the legacy archive state without changing public APIs.
                mapper.primary_build = None;
                mapper.add_transcript(
                    "NM_LEGACY.1".to_string(),
                    CdotTranscript {
                        cds_start_incomplete: false,
                        gene_name: None,
                        contig: contig.to_string(),
                        strand: Strand::Plus,
                        exons: vec![[1000, 1010, 0, 10]],
                        cds_start: Some(2),
                        cds_end: Some(10),
                        gene_id: None,
                        protein: Some("NP_LEGACY.1".to_string()),
                        exon_cigars: Vec::new(),
                    },
                );
                let state = AppState {
                    tool_manager: Arc::new(ToolManager::empty()),
                    config: Arc::new(ServiceConfig::default()),
                    cdot: Some(Arc::new(mapper)),
                    reference: None,
                    liftover: None,
                    health_cache: HealthCache::default(),
                };
                let request = VcfToHgvsRequest {
                    chrom: "chr7".to_string(),
                    pos: 1003,
                    ref_allele: "A".to_string(),
                    alt: "G".to_string(),
                    build,
                    transcript: Some("NM_LEGACY.1".to_string()),
                };
                let Json(response) = vcf_to_hgvs(State(state), Json(request)).await.unwrap();
                let accession = if build == GenomeBuild::GRCh38 {
                    "NC_000007.14"
                } else {
                    "NC_000007.13"
                };
                assert_eq!(response.hgvs_g, Some(format!("{accession}:g.1003A>G")));
                if contig == accession {
                    assert_eq!(response.hgvs_c.as_deref(), Some("NM_LEGACY.1:c.2A>G"));
                    // No sequence provider: c. without a protein prediction.
                    assert_eq!(response.hgvs_p, None);
                    assert_eq!(
                        response.error.as_deref(),
                        Some(
                            "Protein prediction unavailable: reference provider is not configured"
                        )
                    );
                } else {
                    assert_eq!(
                        (response.hgvs_c, response.hgvs_p),
                        (None, None),
                        "{contig} / {build}"
                    );
                    let error = response.error.expect("refusal must explain why");
                    if contig == "chr7" {
                        assert!(
                            error.contains("unknown") && error.contains("chr7"),
                            "{error}"
                        );
                    } else {
                        assert!(
                            error.contains(contig) && error.contains(accession),
                            "{error}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_primary_build_known_after_explicit_build_load() {
        let mapper =
            CdotMapper::from_reader_with_build(multi_build_cdot_json().as_bytes(), "GRCh37")
                .unwrap();
        assert_eq!(mapper.primary_build(), Some("GRCh37"));
    }

    #[test]
    fn test_bincode_roundtrip_preserves_primary_build_grch37() {
        // Persist a GRCh37-primary mapper to bincode and read it back; the
        // build name must survive the round-trip so downstream callers
        // don't mis-stamp transcripts as GRCh38.
        let mapper =
            CdotMapper::from_reader_with_build(multi_build_cdot_json().as_bytes(), "GRCh37")
                .unwrap();
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("roundtrip.bin");
        mapper.to_bincode_file(&path).expect("write bincode");
        let reloaded = CdotMapper::from_bincode_file(&path).expect("read bincode");
        assert_eq!(
            reloaded.primary_build(),
            Some("GRCh37"),
            "primary_build must survive bincode round-trip; pre-fix this returned \"GRCh38\""
        );
    }

    #[test]
    fn test_bincode_roundtrip_preserves_primary_build_grch38() {
        // Symmetric to the GRCh37 case — verifies the field is persisted
        // (rather than constant-defaulted) by exercising the non-default
        // value above and the default value here.
        let mapper = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("roundtrip.bin");
        mapper.to_bincode_file(&path).expect("write bincode");
        let reloaded = CdotMapper::from_bincode_file(&path).expect("read bincode");
        assert_eq!(reloaded.primary_build(), Some("GRCh38"));
    }

    // -------------------------------------------------------------------------
    // #389 follow-up: build-specific lookups carry the LRG fallback.
    // Pre-fix, asking for an LRG transcript on a non-primary build returned
    // None even when the mapped RefSeq transcript existed in the alt-build
    // map; `get_transcript_on_build` short-circuited before LRG resolution.
    // -------------------------------------------------------------------------

    #[test]
    fn test_get_transcript_on_build_resolves_lrg_to_refseq_on_alt_build() {
        // Build a multi-build mapper and register an LRG → RefSeq mapping.
        let mut mapper =
            CdotMapper::from_reader_with_build(multi_build_cdot_json().as_bytes(), "GRCh38")
                .unwrap();
        mapper
            .lrg_to_refseq
            .insert("LRG_1t1".to_string(), "NM_000088.3".to_string());

        // Primary build: LRG lookup works via the get_transcript LRG path.
        let tx38 = mapper
            .get_transcript_on_build("LRG_1t1", "GRCh38")
            .expect("LRG → RefSeq on primary build");
        assert_eq!(tx38.contig, "NC_000017.11");

        // Alt build (the regression): LRG lookup must resolve to the
        // RefSeq accession before consulting alt_build_transcripts.
        let tx37 = mapper
            .get_transcript_on_build("LRG_1t1", "GRCh37")
            .expect("LRG → RefSeq must work on alt build too (pre-fix this returned None)");
        assert_eq!(tx37.contig, "NC_000017.10");
    }

    /// Single-exon transcript with a CIGAR `M3 D4 M3`: exon genome `[1000, 1010)`
    /// (10 genome bases), tx `[0, 6)` (6 tx bases). Genome offsets 3..=6 are the
    /// deletion gap; offsets 0..=2 and 7..=9 are matched.
    fn cigar_deletion_transcript(strand: Strand) -> CdotTranscript {
        CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("GAP".to_string()),
            contig: "NC_000001.11".to_string(),
            strand,
            exons: vec![[1000, 1010, 0, 6]],
            cds_start: Some(0),
            cds_end: Some(6),
            exon_cigars: vec![Some(vec![
                CigarOp::Match(3),
                CigarOp::Deletion(4),
                CigarOp::Match(3),
            ])],
            gene_id: None,
            protein: None,
        }
    }

    #[test]
    fn cigar_deletion_gap_detects_inside_only_plus() {
        let tx = cigar_deletion_transcript(Strand::Plus);
        // Inside the deletion: genome positions 1003..=1006.
        for g in 1003..=1006 {
            let gap = tx
                .cigar_deletion_gap_at_genome_pos(0, g)
                .unwrap_or_else(|| panic!("genome {g} should be inside the deletion gap"));
            assert_eq!(gap.kind, CigarGapKind::Deletion);
            assert_eq!(gap.length, 4);
        }
        // Matched (outside the gap): 1000..=1002 and 1007..=1009.
        for g in [1000, 1001, 1002, 1007, 1008, 1009] {
            assert!(
                tx.cigar_deletion_gap_at_genome_pos(0, g).is_none(),
                "genome {g} is matched and must not report a gap"
            );
        }
    }

    #[test]
    fn cigar_deletion_gap_detects_inside_only_minus() {
        let tx = cigar_deletion_transcript(Strand::Minus);
        // On minus strand the CIGAR walks the genome from genome_end-1 down.
        // Deletion genome offsets 3..=6 → positions 1009-6..=1009-3 = 1003..=1006.
        for g in 1003..=1006 {
            let gap = tx
                .cigar_deletion_gap_at_genome_pos(0, g)
                .unwrap_or_else(|| panic!("minus genome {g} should be inside the gap"));
            assert_eq!(gap.kind, CigarGapKind::Deletion);
        }
        for g in [1000, 1001, 1002, 1007, 1008, 1009] {
            assert!(tx.cigar_deletion_gap_at_genome_pos(0, g).is_none());
        }
    }

    #[test]
    fn cigar_deletion_gap_none_without_cigar() {
        let tx = sample_transcript(); // no exon_cigars
        for g in [1000, 1050, 1099] {
            assert!(tx.cigar_deletion_gap_at_genome_pos(0, g).is_none());
        }
    }

    #[test]
    fn cigar_insertion_gap_detects_inside_only() {
        // CIGAR `M3 I2 M15`: exon genome `[1000, 1018)` (18 genome bases),
        // tx `[0, 20)` (20 tx bases). Tx offsets 3..=4 are the insertion gap
        // (transcript bases with no genome counterpart).
        let tx = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("INS".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Plus,
            exons: vec![[1000, 1018, 0, 20]],
            cds_start: Some(0),
            cds_end: Some(20),
            exon_cigars: vec![Some(vec![
                CigarOp::Match(3),
                CigarOp::Insertion(2),
                CigarOp::Match(15),
            ])],
            gene_id: None,
            protein: None,
        };
        // Inside the insertion: tx positions 3 and 4.
        for t in [3, 4] {
            let gap = tx
                .cigar_insertion_gap_at_tx_pos(0, t)
                .unwrap_or_else(|| panic!("tx {t} should be inside the insertion gap"));
            assert_eq!(gap.kind, CigarGapKind::Insertion);
            assert_eq!(gap.length, 2);
        }
        // Matched positions before (0..=2) and after (5..) the insertion.
        for t in [0, 1, 2, 5, 6, 19] {
            assert!(
                tx.cigar_insertion_gap_at_tx_pos(0, t).is_none(),
                "tx {t} is matched and must not report an insertion gap"
            );
        }
    }

    // -------------------------------------------------------------------------
    // Multi-build overlap discovery: `transcripts_at_position` must route by
    // contig to the build that owns it. GRCh37 and GRCh38 have distinct contig
    // accessions (NC_000017.10 vs .11), so the contig disambiguates the build.
    // Pre-fix, the stab index was built from the primary build's `contig_index`
    // only, so a GRCh37 contig query returned empty.
    // -------------------------------------------------------------------------

    #[test]
    fn test_transcripts_at_position_routes_to_owning_build_by_contig() {
        // Primary build = GRCh38; the same NM lives on GRCh37 in the alt map.
        let mapper = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();

        // Primary (GRCh38) contig: a position inside the GRCh38 exon must hit.
        let hits38 = mapper.transcripts_at_position("NC_000017.11", 50184100);
        let ids38: Vec<&str> = hits38.iter().map(|(acc, _)| *acc).collect();
        assert_eq!(
            ids38,
            vec!["NM_000088.3"],
            "primary-build overlap must still resolve"
        );
        // The returned transcript carries the GRCh38 alignment.
        assert_eq!(hits38[0].1.contig, "NC_000017.11");

        // Alt (GRCh37) contig: a position inside the GRCh37 exon must hit, and
        // the returned transcript must carry the GRCh37 alignment.
        let hits37 = mapper.transcripts_at_position("NC_000017.10", 48263050);
        let ids37: Vec<&str> = hits37.iter().map(|(acc, _)| *acc).collect();
        assert_eq!(
            ids37,
            vec!["NM_000088.3"],
            "alt-build overlap must resolve via the contig (pre-fix returned empty)"
        );
        assert_eq!(hits37[0].1.contig, "NC_000017.10");

        // A contig owned by neither build resolves to empty.
        assert!(
            mapper
                .transcripts_at_position("NC_000099.9", 1000)
                .is_empty(),
            "unknown contig must return empty"
        );

        // A position outside the alt-build exon on a known alt contig is empty.
        assert!(
            mapper
                .transcripts_at_position("NC_000017.10", 1_000)
                .is_empty(),
            "position outside the alt-build exon must return empty"
        );
    }

    // -------------------------------------------------------------------------
    // Loading a second, single-build cdot file as a non-primary build. The
    // real manifest ships GRCh37 and GRCh38 cdot files separately (single-build
    // each, not nested `genome_builds`), so the loader must be able to layer a
    // second file onto an already-loaded primary mapper.
    // -------------------------------------------------------------------------

    fn single_build_grch38_json() -> &'static str {
        r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.11",
                    "strand": "+",
                    "exons": [[50184096, 50184169, 0, 73, "M73"]],
                    "start_codon": 10,
                    "stop_codon": 60
                }
            }
        }
        "#
    }

    fn single_build_grch37_json() -> &'static str {
        r#"
        {
            "transcripts": {
                "NM_000088.3": {
                    "gene_name": "COL1A1",
                    "contig": "NC_000017.10",
                    "strand": "+",
                    "exons": [[48263025, 48263098, 0, 73, "M73"]],
                    "start_codon": 10,
                    "stop_codon": 60
                }
            }
        }
        "#
    }

    #[test]
    fn test_load_secondary_build_layers_second_cdot_file() {
        // Primary build = GRCh38, loaded from a single-build file.
        let mut mapper = CdotMapper::from_reader(single_build_grch38_json().as_bytes()).unwrap();
        // Sanity: only GRCh38 known before layering.
        assert_eq!(
            mapper.available_builds_for("NM_000088.3"),
            vec!["GRCh38".to_string()]
        );

        // Layer GRCh37 on top.
        let count = mapper
            .load_secondary_build_from_reader(single_build_grch37_json().as_bytes(), "GRCh37")
            .unwrap();
        assert_eq!(count, 1, "one GRCh37 transcript loaded");

        // Both builds now available, and each returns its own contig.
        let mut builds = mapper.available_builds_for("NM_000088.3");
        builds.sort();
        assert_eq!(builds, vec!["GRCh37".to_string(), "GRCh38".to_string()]);

        assert_eq!(
            mapper
                .get_transcript_on_build("NM_000088.3", "GRCh38")
                .unwrap()
                .contig,
            "NC_000017.11"
        );
        assert_eq!(
            mapper
                .get_transcript_on_build("NM_000088.3", "GRCh37")
                .unwrap()
                .contig,
            "NC_000017.10"
        );

        // The primary `transcripts` map must NOT be clobbered: the GRCh38
        // record's contig is unchanged (collision safety).
        assert_eq!(
            mapper.get_transcript("NM_000088.3").unwrap().contig,
            "NC_000017.11"
        );

        // Overlap discovery routes by contig to the freshly-loaded GRCh37 build.
        let hits = mapper.transcripts_at_position("NC_000017.10", 48263050);
        let ids: Vec<&str> = hits.iter().map(|(acc, _)| *acc).collect();
        assert_eq!(ids, vec!["NM_000088.3"]);
        assert_eq!(hits[0].1.contig, "NC_000017.10");
    }

    #[test]
    fn all_build_transcript_ids_surfaces_alt_build_only_versions() {
        use std::collections::HashSet;
        // Reproduces the #802 reference shape: GRCh38 cdot carries only the
        // current version of an accession, while GRCh37 cdot retains an older
        // version GRCh38 superseded. (NM_002001.2 is GRCh37-only; GRCh38 has
        // .3/.4.) The version-aware backfill must treat that GRCh37-only version
        // as "in cdot" so its deposited mRNA is fetched rather than declined.
        let grch38_only_new = r#"
        {
            "transcripts": {
                "NM_002001.4": {
                    "gene_name": "FCER1A",
                    "contig": "NC_000001.11",
                    "strand": "+",
                    "exons": [[159283895, 159283897, 0, 2, "M2"]]
                }
            }
        }
        "#;
        let grch37_retains_old = r#"
        {
            "transcripts": {
                "NM_002001.2": {
                    "gene_name": "FCER1A",
                    "contig": "NC_000001.10",
                    "strand": "+",
                    "exons": [[159253685, 159253687, 0, 2, "M2"]]
                }
            }
        }
        "#;
        let mut mapper = CdotMapper::from_reader(grch38_only_new.as_bytes()).unwrap();
        mapper
            .load_secondary_build_from_reader(grch37_retains_old.as_bytes(), "GRCh37")
            .unwrap();

        // Primary-only `transcript_ids` sees just the GRCh38 version...
        let primary: HashSet<&str> = mapper.transcript_ids().collect();
        assert!(primary.contains("NM_002001.4"));
        assert!(
            !primary.contains("NM_002001.2"),
            "transcript_ids must not surface the GRCh37-only old version"
        );

        // ...while `all_build_transcript_ids` also surfaces the GRCh37-only
        // old version, the predicate the backfill keys on.
        let all: HashSet<&str> = mapper.all_build_transcript_ids().collect();
        assert!(all.contains("NM_002001.4"));
        assert!(
            all.contains("NM_002001.2"),
            "all_build_transcript_ids must surface the GRCh37-only old version (#802)"
        );
    }

    #[test]
    fn all_build_transcript_ids_surfaces_standalone_grch37_file_load() {
        use std::collections::HashSet;
        // Pins the exact path `load_cdot_versions` (#802 backfill) takes: it
        // loads the GRCh37 cdot file *standalone* via `CdotMapper::load`/
        // `from_reader`, which always uses GRCh38 as the primary build. A
        // single-build GRCh37 cdot file nests all its data under
        // `genome_builds["GRCh37"]`, so with a GRCh38 primary the primary
        // `transcripts` map is empty and every GRCh37 transcript lands in the
        // alt map. `transcript_ids` (primary only) therefore returns nothing;
        // `all_build_transcript_ids` is the predicate that actually sees the
        // GRCh37-only version.
        let grch37_only_nested = r#"
        {
            "transcripts": {
                "NM_002001.2": {
                    "gene_name": "FCER1A",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000001.10",
                            "strand": "+",
                            "exons": [[159253685, 159253687, 1, 0, 2, "M2"]]
                        }
                    }
                }
            }
        }
        "#;
        // `from_reader` == the default-GRCh38-primary standalone load.
        let mapper = CdotMapper::from_reader(grch37_only_nested.as_bytes()).unwrap();

        let primary: HashSet<&str> = mapper.transcript_ids().collect();
        assert!(
            primary.is_empty(),
            "a standalone GRCh37 file loaded with a GRCh38 primary has an empty primary map"
        );

        let all: HashSet<&str> = mapper.all_build_transcript_ids().collect();
        assert!(
            all.contains("NM_002001.2"),
            "all_build_transcript_ids must surface the GRCh37-only version from a standalone load (#802)"
        );
    }

    // -------------------------------------------------------------------------
    // Deferred secondary-build: lazy-load tests
    // -------------------------------------------------------------------------

    #[test]
    fn deferred_alt_mapper_loads_once_on_first_access() {
        let secondary_grch37_json = r#"
        {
            "transcripts": {
                "NM_000001.1": {
                    "gene_name": "GENE_A",
                    "genome_builds": {
                        "GRCh37": { "contig": "NC_000001.10", "strand": "+", "exons": [[100, 200, 1, 0, 100, "M100"]] }
                    }
                }
            }
        }
        "#;
        let mut mapper = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("grch37.json");
        std::fs::write(&path, secondary_grch37_json).unwrap();

        mapper.defer_secondary_build("GRCh37", path);
        assert!(
            !mapper.deferred_alt_loaded("GRCh37"),
            "deferral must not load eagerly"
        );

        let tx = mapper
            .deferred_alt_mapper("GRCh37")
            .and_then(|m| m.get_transcript_on_build("NM_000001.1", "GRCh37"));
        assert!(
            tx.is_some(),
            "deferred mapper must expose its GRCh37 transcript"
        );
        assert!(
            mapper.deferred_alt_loaded("GRCh37"),
            "first access must load it"
        );

        assert!(mapper.deferred_alt_mapper("GRCh37").is_some());
        assert!(mapper.deferred_alt_loaded("GRCh37"));
    }

    #[test]
    fn deferred_alt_mapper_missing_source_resolves_to_none() {
        let mut mapper = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        mapper.defer_secondary_build("GRCh37", PathBuf::from("/no/such/cdot.json"));
        assert!(
            mapper.deferred_alt_mapper("GRCh37").is_none(),
            "missing source -> None, no panic"
        );
        assert!(mapper.deferred_alt_loaded("GRCh37"));
        assert!(mapper.deferred_alt_mapper("GRCh99").is_none());
    }

    #[test]
    fn get_transcript_on_build_deferred_matches_eager() {
        let secondary_grch37_json = r#"
        {
            "transcripts": {
                "NM_000001.1": {
                    "gene_name": "GENE_A",
                    "genome_builds": {
                        "GRCh37": { "contig": "NC_000001.10", "strand": "+", "exons": [[100, 200, 1, 0, 100, "M100"]] }
                    }
                }
            }
        }
        "#;
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("grch37.json");
        std::fs::write(&path, secondary_grch37_json).unwrap();

        let mut eager = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        eager.load_secondary_build(&path, "GRCh37").unwrap();

        let mut lazy = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        lazy.defer_secondary_build("GRCh37", path.clone());

        let e = eager
            .get_transcript_on_build("NM_000001.1", "GRCh37")
            .unwrap();
        let l = lazy
            .get_transcript_on_build("NM_000001.1", "GRCh37")
            .unwrap();
        assert_eq!(e.contig, l.contig);
        assert_eq!(e.contig, "NC_000001.10");
        assert_eq!(e.strand, l.strand);
        assert_eq!(e.exons, l.exons);

        let mut lazy2 = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        lazy2.defer_secondary_build("GRCh37", path);
        // A GRCh37 lookup satisfied by the PRIMARY cdot's own eager GRCh37 alt view
        // must NOT spill into (load) the deferred secondary.
        let _ = lazy2
            .get_transcript_on_build("NM_000088.3", "GRCh37")
            .unwrap();
        assert!(
            !lazy2.deferred_alt_loaded("GRCh37"),
            "an eagerly-satisfiable GRCh37 lookup must not load the deferred secondary"
        );
    }

    #[test]
    fn test_overlap_index_includes_deferred_grch37_contigs() {
        let secondary_grch37_json = r#"
        {
            "transcripts": {
                "NM_000001.1": {
                    "gene_name": "GENE_A",
                    "genome_builds": {
                        "GRCh37": { "contig": "NC_000001.10", "strand": "+", "exons": [[100, 200, 1, 0, 100, "M100"]] }
                    }
                }
            }
        }
        "#;
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("grch37.json");
        std::fs::write(&path, secondary_grch37_json).unwrap();

        let mut eager = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        eager.load_secondary_build(&path, "GRCh37").unwrap();
        let eager_hits = eager.transcripts_at_position("NC_000001.10", 150);

        let mut lazy = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        lazy.defer_secondary_build("GRCh37", path);
        let lazy_hits = lazy.transcripts_at_position("NC_000001.10", 150);

        let mut e: Vec<&str> = eager_hits.iter().map(|(a, _)| *a).collect();
        let mut l: Vec<&str> = lazy_hits.iter().map(|(a, _)| *a).collect();
        e.sort();
        l.sort();
        assert_eq!(e, l, "deferred overlap must match eager overlap");
        assert!(
            lazy.deferred_alt_loaded("GRCh37"),
            "an overlap query must force-load the deferred secondary"
        );
        assert!(
            l.contains(&"NM_000001.1"),
            "overlap result must include NM_000001.1 at position 150"
        );
    }

    #[test]
    fn test_overlap_merges_eager_and_deferred_same_contig() {
        // The primary (multi_build) cdot puts NM_000088.3 on GRCh37 contig
        // NC_000017.10 (eager alt view). A deferred GRCh37 file adds another
        // transcript on the SAME contig. Both must appear in an overlap query —
        // the deferred index must MERGE with, not replace, the eager contig stab.
        //
        // Regression: the old `index_one_build`-based approach called
        // `HashMap::insert` per contig, so the deferred pass silently overwrote
        // the eager stab for NC_000017.10, discarding NM_000088.3.
        let secondary_grch37_json = r#"
        {
            "transcripts": {
                "NM_999999.1": {
                    "gene_name": "GENE_X",
                    "genome_builds": {
                        "GRCh37": { "contig": "NC_000017.10", "strand": "+", "exons": [[48263025, 48263098, 1, 0, 73, "M73"]] }
                    }
                }
            }
        }
        "#;
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("grch37.json");
        std::fs::write(&path, secondary_grch37_json).unwrap();

        let mut lazy = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        lazy.defer_secondary_build("GRCh37", path);

        // A position inside NM_000088.3's GRCh37 exon (NC_000017.10:48263025-48263098).
        // NM_999999.1 has an identical exon, so both transcripts overlap pos 48263050.
        let hits = lazy.transcripts_at_position("NC_000017.10", 48263050);
        let mut accs: Vec<&str> = hits.iter().map(|(a, _)| *a).collect();
        accs.sort();
        assert!(
            accs.contains(&"NM_000088.3"),
            "eager GRCh37 transcript must not be dropped by the deferred merge; got: {accs:?}"
        );
        assert!(
            accs.contains(&"NM_999999.1"),
            "deferred GRCh37 transcript must be present; got: {accs:?}"
        );
    }

    #[test]
    fn deferred_grch37_not_loaded_for_grch38_only_sequence() {
        let secondary_grch37_json = r#"
        {
            "transcripts": {
                "NM_000001.1": {
                    "gene_name": "GENE_A",
                    "genome_builds": {
                        "GRCh37": { "contig": "NC_000001.10", "strand": "+", "exons": [[100, 200, 1, 0, 100, "M100"]] }
                    }
                }
            }
        }
        "#;
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("grch37.json");
        std::fs::write(&path, secondary_grch37_json).unwrap();

        // A sequence of GRCh38 / primary-build-only lookups must NOT load the deferred GRCh37 mapper.
        let mut m = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        m.defer_secondary_build("GRCh37", path);
        let _ = m.get_transcript("NM_000088.3");
        let _ = m.get_transcript_on_build("NM_000088.3", "GRCh38");
        assert!(
            !m.deferred_alt_loaded("GRCh37"),
            "GRCh38/primary lookups must not load the GRCh37 secondary"
        );
    }

    #[test]
    fn deferred_grch37_loads_once_under_concurrency() {
        use std::sync::Arc;
        let secondary_grch37_json = r#"
        {
            "transcripts": {
                "NM_000001.1": {
                    "gene_name": "GENE_A",
                    "genome_builds": {
                        "GRCh37": { "contig": "NC_000001.10", "strand": "+", "exons": [[100, 200, 1, 0, 100, "M100"]] }
                    }
                }
            }
        }
        "#;
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("grch37.json");
        std::fs::write(&path, secondary_grch37_json).unwrap();
        let mut mapper = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        mapper.defer_secondary_build("GRCh37", path);
        let shared = Arc::new(mapper);

        let mut handles = Vec::new();
        for _ in 0..8 {
            let m = Arc::clone(&shared);
            handles.push(std::thread::spawn(move || {
                m.get_transcript_on_build("NM_000001.1", "GRCh37")
                    .map(|t| t.contig.clone())
            }));
        }
        for h in handles {
            assert_eq!(h.join().unwrap().as_deref(), Some("NC_000001.10"));
        }
        assert!(shared.deferred_alt_loaded("GRCh37"));
    }

    #[test]
    fn deferred_state_is_not_serialized() {
        // The deferred source is runtime-only: serializing and reloading drops it
        // (from_manifest re-establishes it). Round-trip must not panic and must yield
        // a mapper with no deferred state, while primary data survives.
        let mut mapper = CdotMapper::from_reader(multi_build_cdot_json().as_bytes()).unwrap();
        mapper.defer_secondary_build("GRCh37", PathBuf::from("/tmp/whatever.json"));

        let dir = tempfile::TempDir::new().unwrap();
        let rkyv_path = dir.path().join("m.rkyv");
        mapper.to_rkyv_file(&rkyv_path).unwrap();
        let reloaded = CdotMapper::from_rkyv_file(&rkyv_path).unwrap();

        // Deferred state did not survive serialization.
        assert!(
            !reloaded.deferred_alt_loaded("GRCh37"),
            "deferred state must not survive serialization"
        );
        assert!(
            reloaded.deferred_alt_mapper("GRCh37").is_none(),
            "no deferred source should be reconstructed from a snapshot"
        );
        // Primary data survives normally.
        assert!(reloaded.get_transcript("NM_000088.3").is_some());
    }

    /// #693: the genome-pivot n.→r. renumber relies on `cds_pos_from_tx_pos` to
    /// convert a 1-based transcript position to its CDS coordinate. With
    /// `cds_start = 50` (0-based), `n.51` (tx 0-based 50) is `c.1` and `n.50`
    /// (tx 0-based 49) is the 5'UTR `c.-1` — exactly the renumber a coding
    /// transcript must apply before mapping an `n.`/`r.` position to the genome.
    #[test]
    fn cds_pos_from_tx_pos_renumbers_transcript_to_cds() {
        let tx = sample_transcript();
        // First CDS base: tx 0-based 50 → c.1.
        let first = tx.cds_pos_from_tx_pos(50).expect("exonic");
        assert_eq!(first.base, 1);
        assert!(!first.utr3);
        // One base 5' of the CDS: tx 0-based 49 → c.-1.
        let utr5 = tx.cds_pos_from_tx_pos(49).expect("exonic");
        assert_eq!(utr5.base, -1);
        assert!(!utr5.utr3);
        // Worked example shape (NM_058195.3: n.204 → c.44): a base N into the
        // CDS renumbers to `N - cds_start` (1-based). tx 0-based 60 → c.11.
        let mid = tx.cds_pos_from_tx_pos(60).expect("exonic");
        assert_eq!(mid.base, 11);
    }
}
