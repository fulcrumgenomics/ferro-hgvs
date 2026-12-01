//! Transcript and exon models
//!
//! # Coordinate System
//!
//! All coordinates in this module are **1-based inclusive**:
//!
//! | Field | Basis | Notes |
//! |-------|-------|-------|
//! | `Exon.start`, `Exon.end` | 1-based | Transcript coordinates (inclusive) |
//! | `Exon.genomic_start`, `Exon.genomic_end` | 1-based | Genomic coordinates (inclusive) |
//! | `Intron.genomic_start`, `Intron.genomic_end` | 1-based | First/last intronic base |
//! | `Transcript.cds_start`, `Transcript.cds_end` | 1-based | CDS boundaries in transcript space |
//!
//! For type-safe coordinate handling, see [`crate::coords`].

use crate::data::CigarOp;
use serde::{Deserialize, Serialize};
use std::borrow::Cow;
use std::cmp::Ordering;
use std::sync::OnceLock;

/// Genome build/assembly version
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum GenomeBuild {
    /// GRCh37 / hg19
    GRCh37,
    /// GRCh38 / hg38
    #[default]
    GRCh38,
    /// Unknown build
    Unknown,
}

impl std::fmt::Display for GenomeBuild {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            GenomeBuild::GRCh37 => write!(f, "GRCh37"),
            GenomeBuild::GRCh38 => write!(f, "GRCh38"),
            GenomeBuild::Unknown => write!(f, "Unknown"),
        }
    }
}

/// Strand orientation
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[non_exhaustive]
pub enum Strand {
    #[serde(rename = "+")]
    #[default]
    Plus,
    #[serde(rename = "-")]
    Minus,
    /// Strand is unspecified or not applicable (GFF3 `.` or `?`).
    /// Transcripts with unknown strand are dropped by the loader builder (Task 1.8).
    #[serde(rename = ".", alias = "?")]
    Unknown,
}

impl std::fmt::Display for Strand {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Strand::Plus => write!(f, "+"),
            Strand::Minus => write!(f, "-"),
            Strand::Unknown => write!(f, "."),
        }
    }
}

/// An exon in a transcript
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Exon {
    /// Exon number (1-based)
    pub number: u32,
    /// Start position in transcript coordinates (1-based, inclusive)
    pub start: u64,
    /// End position in transcript coordinates (1-based, inclusive)
    pub end: u64,
    /// Genomic start position (1-based, inclusive)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genomic_start: Option<u64>,
    /// Genomic end position (1-based, inclusive)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genomic_end: Option<u64>,
}

/// An intron between two exons
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Intron {
    /// Intron number (1-based, intron 1 is between exon 1 and exon 2)
    pub number: u32,
    /// 5' exon number (upstream exon)
    pub upstream_exon: u32,
    /// 3' exon number (downstream exon)
    pub downstream_exon: u32,
    /// Genomic start position (1-based, first intronic base)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genomic_start: Option<u64>,
    /// Genomic end position (1-based, last intronic base)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genomic_end: Option<u64>,
    /// Transcript position of last exonic base before intron (5' boundary)
    pub tx_5prime_boundary: u64,
    /// Transcript position of first exonic base after intron (3' boundary)
    pub tx_3prime_boundary: u64,
}

impl Intron {
    /// Create a new intron
    pub fn new(
        number: u32,
        upstream_exon: u32,
        downstream_exon: u32,
        tx_5prime_boundary: u64,
        tx_3prime_boundary: u64,
    ) -> Self {
        Self {
            number,
            upstream_exon,
            downstream_exon,
            genomic_start: None,
            genomic_end: None,
            tx_5prime_boundary,
            tx_3prime_boundary,
        }
    }

    /// Create a new intron with genomic coordinates
    pub fn with_genomic(
        number: u32,
        upstream_exon: u32,
        downstream_exon: u32,
        tx_5prime_boundary: u64,
        tx_3prime_boundary: u64,
        genomic_start: u64,
        genomic_end: u64,
    ) -> Self {
        Self {
            number,
            upstream_exon,
            downstream_exon,
            genomic_start: Some(genomic_start),
            genomic_end: Some(genomic_end),
            tx_5prime_boundary,
            tx_3prime_boundary,
        }
    }

    /// Get the genomic length of the intron
    ///
    /// Uses saturating arithmetic to prevent overflow in edge cases.
    pub fn genomic_length(&self) -> Option<u64> {
        match (self.genomic_start, self.genomic_end) {
            (Some(start), Some(end)) if end >= start => Some((end - start).saturating_add(1)),
            _ => None,
        }
    }

    /// Check if a genomic position is within this intron
    pub fn contains_genomic(&self, pos: u64) -> bool {
        match (self.genomic_start, self.genomic_end) {
            (Some(start), Some(end)) => pos >= start && pos <= end,
            _ => false,
        }
    }
}

impl Exon {
    /// Create a new exon with transcript coordinates only
    pub fn new(number: u32, start: u64, end: u64) -> Self {
        Self {
            number,
            start,
            end,
            genomic_start: None,
            genomic_end: None,
        }
    }

    /// Create a new exon with both transcript and genomic coordinates
    pub fn with_genomic(
        number: u32,
        start: u64,
        end: u64,
        genomic_start: u64,
        genomic_end: u64,
    ) -> Self {
        Self {
            number,
            start,
            end,
            genomic_start: Some(genomic_start),
            genomic_end: Some(genomic_end),
        }
    }

    /// Length of the exon
    pub fn len(&self) -> u64 {
        if self.end >= self.start {
            self.end - self.start + 1
        } else {
            0
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Check if a position is within this exon
    pub fn contains(&self, pos: u64) -> bool {
        pos >= self.start && pos <= self.end
    }
}

/// MANE (Matched Annotation from NCBI and EBI) transcript status
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum ManeStatus {
    /// Not a MANE transcript
    #[default]
    None,
    /// MANE Select - single representative transcript per gene
    Select,
    /// MANE Plus Clinical - additional clinically relevant transcripts
    PlusClinical,
}

impl ManeStatus {
    /// Check if this is a MANE transcript of any type
    pub fn is_mane(&self) -> bool {
        !matches!(self, ManeStatus::None)
    }

    /// Check if this is MANE Select
    pub fn is_select(&self) -> bool {
        matches!(self, ManeStatus::Select)
    }

    /// Check if this is MANE Plus Clinical
    pub fn is_plus_clinical(&self) -> bool {
        matches!(self, ManeStatus::PlusClinical)
    }

    /// Get priority score for sorting (lower is better)
    pub fn priority(&self) -> u8 {
        match self {
            ManeStatus::Select => 0,
            ManeStatus::PlusClinical => 1,
            ManeStatus::None => 2,
        }
    }
}

impl std::fmt::Display for ManeStatus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ManeStatus::None => write!(f, ""),
            ManeStatus::Select => write!(f, "MANE Select"),
            ManeStatus::PlusClinical => write!(f, "MANE Plus Clinical"),
        }
    }
}

/// A transcript with its exon structure and sequence.
///
/// `Default` is provided so test fixtures and reference producers can
/// build a `Transcript` by setting only the fields they care about and
/// leaving the rest at their zero/none values via the struct-update
/// syntax `..Default::default()`. The Rust pattern avoids the 14-arg
/// constructor and keeps fixtures stable when new optional fields are
/// added.
/// True when a comma-joined GENCODE/Ensembl status-tag string marks the
/// transcript as 5′-CDS-incomplete (`cds_start_NF`). Matches the exact
/// comma-separated token, never a bare substring — a longer tag that merely
/// contains this string must not false-positive. Shared by the cdot loader
/// (`RawCdotTranscript::from_genome_build`) and the GFF/GTF annotation builder
/// so the two detection sites cannot drift apart (#972).
pub(crate) fn tags_mark_cds_start_nf(tags: &str) -> bool {
    tags.split(',').any(|t| t.trim() == "cds_start_NF")
}

#[derive(Debug, Default, Serialize, Deserialize)]
pub struct Transcript {
    /// Transcript accession (e.g., "NM_000088.3")
    pub id: String,

    /// Gene symbol (e.g., "COL1A1")
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gene_symbol: Option<String>,

    /// Strand orientation
    pub strand: Strand,

    /// Full transcript sequence. `None` when the loader has not been paired
    /// with a FASTA provider — coordinate-only callers (HGVS position math,
    /// VCF conversion, exon-structure introspection) work without sequence
    /// bases. Sequence-dependent operations (`get_sequence`, base-aware
    /// validation) return `None` / fall through in that case.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sequence: Option<String>,

    /// CDS start position (1-based, in transcript coordinates)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cds_start: Option<u64>,

    /// CDS end position (1-based, in transcript coordinates)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cds_end: Option<u64>,

    /// List of exons
    pub exons: Vec<Exon>,

    /// Chromosome name (e.g., "chr1", "1", "X")
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chromosome: Option<String>,

    /// Genomic start position of transcript (1-based, inclusive)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genomic_start: Option<u64>,

    /// Genomic end position of transcript (1-based, inclusive)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genomic_end: Option<u64>,

    /// Genome build/assembly version
    #[serde(default)]
    pub genome_build: GenomeBuild,

    /// MANE (Matched Annotation from NCBI and EBI) status
    #[serde(default)]
    pub mane_status: ManeStatus,

    /// RefSeq accession matched to this transcript (for Ensembl transcripts)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub refseq_match: Option<String>,

    /// Ensembl accession matched to this transcript (for RefSeq transcripts)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ensembl_match: Option<String>,

    /// Protein accession (e.g. "NP_000079.2"), used to drive c. → p.
    /// projection when the transcript ID does not encode a RefSeq-style
    /// `NM_*`/`XM_*` prefix. Populated by reference producers such as
    /// `ferro convert-gff` when the protein accession is known.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub protein_id: Option<String>,

    /// True when the transcript's 5′ CDS is annotated incomplete (Ensembl
    /// `cds_start_NF`): the ATG start codon is not present, so `c.1`/`p.1` are
    /// undefined and the coding axis must not be described (HGVS #972).
    #[serde(default)]
    pub cds_start_incomplete: bool,

    /// Per-exon CIGAR alignment data (from cdot gap info).
    /// Indexed in the same order as `exons`. Used for CIGAR-aware CDS→tx mapping.
    #[serde(skip)]
    pub(crate) exon_cigars: Vec<Option<Vec<CigarOp>>>,

    /// Cached introns (computed lazily from exons)
    /// This field is for internal use and will be initialized automatically.
    #[serde(skip)]
    pub(crate) cached_introns: OnceLock<Vec<Intron>>,
}

impl Clone for Transcript {
    fn clone(&self) -> Self {
        Self {
            id: self.id.clone(),
            gene_symbol: self.gene_symbol.clone(),
            strand: self.strand,
            sequence: self.sequence.clone(),
            cds_start: self.cds_start,
            cds_end: self.cds_end,
            exons: self.exons.clone(),
            chromosome: self.chromosome.clone(),
            genomic_start: self.genomic_start,
            genomic_end: self.genomic_end,
            genome_build: self.genome_build,
            mane_status: self.mane_status,
            refseq_match: self.refseq_match.clone(),
            ensembl_match: self.ensembl_match.clone(),
            protein_id: self.protein_id.clone(),
            cds_start_incomplete: self.cds_start_incomplete,
            exon_cigars: self.exon_cigars.clone(),
            // Cache is reset on clone - will be lazily re-initialized
            cached_introns: OnceLock::new(),
        }
    }
}

impl PartialEq for Transcript {
    fn eq(&self, other: &Self) -> bool {
        // Compare all fields except the cache
        self.id == other.id
            && self.gene_symbol == other.gene_symbol
            && self.strand == other.strand
            && self.sequence == other.sequence
            && self.cds_start == other.cds_start
            && self.cds_end == other.cds_end
            && self.exons == other.exons
            && self.chromosome == other.chromosome
            && self.genomic_start == other.genomic_start
            && self.genomic_end == other.genomic_end
            && self.genome_build == other.genome_build
            && self.mane_status == other.mane_status
            && self.refseq_match == other.refseq_match
            && self.ensembl_match == other.ensembl_match
            && self.protein_id == other.protein_id
            && self.cds_start_incomplete == other.cds_start_incomplete
            && self.exon_cigars == other.exon_cigars
    }
}

impl Eq for Transcript {}

impl Transcript {
    /// Create a new Transcript with the given fields.
    ///
    /// Note: `exon_cigars` is intentionally omitted from this constructor and
    /// initialized to empty. It is populated internally by reference providers
    /// (e.g., `MultiFastaProvider`) when loading cdot alignment data.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        id: String,
        gene_symbol: Option<String>,
        strand: Strand,
        sequence: impl Into<Option<String>>,
        cds_start: Option<u64>,
        cds_end: Option<u64>,
        exons: Vec<Exon>,
        chromosome: Option<String>,
        genomic_start: Option<u64>,
        genomic_end: Option<u64>,
        genome_build: GenomeBuild,
        mane_status: ManeStatus,
        refseq_match: Option<String>,
        ensembl_match: Option<String>,
    ) -> Self {
        Self {
            id,
            gene_symbol,
            strand,
            sequence: sequence.into(),
            cds_start,
            cds_end,
            exons,
            chromosome,
            genomic_start,
            genomic_end,
            genome_build,
            mane_status,
            refseq_match,
            ensembl_match,
            protein_id: None,
            cds_start_incomplete: false,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        }
    }

    /// Set the explicit protein accession for this transcript.
    ///
    /// Used by reference producers (e.g. `ferro convert-gff`) and tests
    /// to drive c. → p. projection when no RefSeq-style prefix is
    /// present on the transcript ID.
    #[must_use]
    pub fn with_protein_id(mut self, protein_id: impl Into<Option<String>>) -> Self {
        self.protein_id = protein_id.into();
        self
    }

    /// Length of the transcript in mRNA bases. Uses the cached `sequence`
    /// length when available (matches the historical contract); otherwise
    /// falls back to the sum of exon spans so coordinate-only transcripts
    /// produced by the loader still report a sensible length.
    pub fn sequence_length(&self) -> u64 {
        if let Some(s) = self.sequence.as_deref() {
            s.len() as u64
        } else {
            // Use `Exon::len()`, which saturates instead of underflowing when
            // a deserialized exon has `end < start`.
            self.exons.iter().map(Exon::len).sum()
        }
    }

    /// Check if this is a coding transcript
    pub fn is_coding(&self) -> bool {
        self.cds_start.is_some() && self.cds_end.is_some()
    }

    /// Get the CDS length
    pub fn cds_length(&self) -> Option<u64> {
        match (self.cds_start, self.cds_end) {
            (Some(start), Some(end)) if end >= start => Some(end - start + 1),
            _ => None,
        }
    }

    /// Get sequence at a position range (0-based, half-open). Returns `None` if
    /// the transcript has no cached sequence bases or the range is out of
    /// bounds.
    ///
    /// # A zero-length range is empty, not invalid (#1472)
    ///
    /// `start == end` names the interbase point before `start` and reads no
    /// bases, so it yields `""`. This used to require `start < end` and so
    /// returned `None`, which the provider reported as `Position 9-9 out of
    /// range` — and that is exactly the window an **insertion** or a
    /// **duplication** has. `apply_to_reference` therefore declined every
    /// insertion and `dup` on the transcript axes while accepting substitutions
    /// and deletions on the same record, which made a primitive documented as
    /// encoding-*invariant* answer differently for two spellings of one variant:
    /// `n.[9dup;10dup;11dup]` resolved and the `n.9_10insTAA` that ferro's own
    /// normalizer returns for it did not.
    ///
    /// The contig path (`MockProvider::get_genomic_sequence`, which rejects on
    /// `start > end`) and `FastaProvider`'s indexed read already answered `""`
    /// here, so this adopts their convention rather than inventing a third.
    ///
    /// **Zero length and out of range stay separate questions.** `start` must
    /// still name a base the sequence has, so a zero-length read at or past
    /// `len` is `None` — matching the contig path's `start >= len` guard,
    /// including at exactly `len` (the junction past the last base). An inverted
    /// range is likewise still `None`; it shared the old `start < end` test, so
    /// relaxing that test had to keep rejecting it explicitly.
    pub fn get_sequence(&self, start: u64, end: u64) -> Option<&str> {
        let seq = self.sequence.as_deref()?;
        let start = start as usize;
        let end = end as usize;
        if start < seq.len() && end <= seq.len() && start <= end {
            Some(&seq[start..end])
        } else {
            None
        }
    }

    /// Find which exon contains a position using binary search
    ///
    /// Assumes exons are sorted by start position (which they typically are).
    /// Falls back to linear search if exons are not sorted.
    pub fn exon_at(&self, pos: u64) -> Option<&Exon> {
        // Use binary search for O(log n) lookup
        self.exons
            .binary_search_by(|e| {
                if pos < e.start {
                    Ordering::Greater
                } else if pos > e.end {
                    Ordering::Less
                } else {
                    Ordering::Equal
                }
            })
            .ok()
            .map(|i| &self.exons[i])
    }

    /// Get the 5' UTR length
    pub fn utr5_length(&self) -> Option<u64> {
        self.cds_start.map(|s| s.saturating_sub(1))
    }

    /// Get the 3' UTR length
    pub fn utr3_length(&self) -> Option<u64> {
        self.cds_end
            .map(|e| self.sequence_length().saturating_sub(e))
    }

    /// Check if this transcript has genomic coordinates
    pub fn has_genomic_coords(&self) -> bool {
        self.chromosome.is_some() && self.genomic_start.is_some() && self.genomic_end.is_some()
    }

    /// Get the genomic length (span) of the transcript
    pub fn genomic_length(&self) -> Option<u64> {
        match (self.genomic_start, self.genomic_end) {
            (Some(start), Some(end)) if end >= start => Some(end - start + 1),
            _ => None,
        }
    }

    /// Check if a genomic position falls within this transcript's span
    pub fn contains_genomic_pos(&self, pos: u64) -> bool {
        match (self.genomic_start, self.genomic_end) {
            (Some(start), Some(end)) => pos >= start && pos <= end,
            _ => false,
        }
    }

    /// Check if this is a MANE Select transcript
    pub fn is_mane_select(&self) -> bool {
        self.mane_status.is_select()
    }

    /// Check if this is a MANE Plus Clinical transcript
    pub fn is_mane_plus_clinical(&self) -> bool {
        self.mane_status.is_plus_clinical()
    }

    /// Check if this is any type of MANE transcript
    pub fn is_mane(&self) -> bool {
        self.mane_status.is_mane()
    }

    /// Get cached introns, computing them lazily if not already cached
    ///
    /// This method provides O(1) access to introns after the first call,
    /// avoiding recalculation on every lookup.
    pub fn introns(&self) -> &[Intron] {
        self.cached_introns.get_or_init(|| self.compute_introns())
    }

    /// Calculate introns from exon boundaries
    ///
    /// Returns a vector of Intron structs derived from adjacent exon pairs.
    /// Exons should be sorted by transcript position.
    ///
    /// Note: This method uses caching internally. For repeated access,
    /// prefer `introns()` which returns a slice reference.
    pub fn calculate_introns(&self) -> Vec<Intron> {
        self.introns().to_vec()
    }

    /// Compute introns from exon boundaries, without the cache.
    ///
    /// [`Self::introns`] keeps whatever it computed first, so a caller that
    /// must agree with the current `exons` (which are public and can be edited
    /// after the cache is filled) computes them here instead.
    pub(crate) fn compute_introns(&self) -> Vec<Intron> {
        let mut sorted_exons: Vec<_> = self.exons.iter().collect();
        sorted_exons.sort_by_key(|e| e.start);
        sorted_exons
            .windows(2)
            .enumerate()
            .map(|(i, pair)| self.intron_between((i + 1) as u32, pair[0], pair[1]))
            .collect()
    }

    /// Derive one intron from adjacent exons in transcript order.
    fn intron_between(&self, number: u32, upstream: &Exon, downstream: &Exon) -> Intron {
        let (genomic_start, genomic_end) = match self.strand {
            Strand::Plus => (
                upstream.genomic_end.map(|e| e + 1),
                downstream.genomic_start.map(|s| s - 1),
            ),
            Strand::Minus => (
                downstream.genomic_end.map(|e| e + 1),
                upstream.genomic_start.map(|s| s - 1),
            ),
            Strand::Unknown => (None, None),
        };
        let mut intron = Intron::new(
            number,
            upstream.number,
            downstream.number,
            upstream.end,
            downstream.start,
        );
        if let (Some(start), Some(end)) = (genomic_start, genomic_end) {
            if end >= start {
                intron.genomic_start = Some(start);
                intron.genomic_end = Some(end);
            }
        }
        intron
    }

    /// Borrow the warm cache only if every derived intron still agrees with
    /// the public exon table and strand; otherwise derive fresh geometry.
    /// This avoids sorting and allocation for each record on an unchanged
    /// transcript, without trusting a cache that predates an exon edit.
    pub(crate) fn current_introns(&self) -> Cow<'_, [Intron]> {
        let cached = self.introns();
        if self.exons.is_sorted_by_key(|e| e.start)
            && cached.len() == self.exons.len().saturating_sub(1)
            && self.exons.windows(2).enumerate().all(|(i, pair)| {
                cached[i] == self.intron_between((i + 1) as u32, &pair[0], &pair[1])
            })
        {
            Cow::Borrowed(cached)
        } else {
            Cow::Owned(self.compute_introns())
        }
    }

    /// Find which intron contains a genomic position
    ///
    /// Returns the intron and the offset from the nearest exon boundary.
    /// Positive offset means downstream from 5' boundary (c.N+offset notation).
    /// Negative offset means upstream from 3' boundary (c.N-offset notation).
    pub fn find_intron_at_genomic(&self, genomic_pos: u64) -> Option<(Intron, IntronPosition)> {
        self.find_intron_at_genomic_in(&self.current_introns(), genomic_pos)
    }

    /// [`Self::find_intron_at_genomic`] over `introns`, which the caller
    /// derived from this transcript's exons (e.g. with
    /// [`Self::compute_introns`]).
    pub(crate) fn find_intron_at_genomic_in(
        &self,
        introns: &[Intron],
        genomic_pos: u64,
    ) -> Option<(Intron, IntronPosition)> {
        // Spec §9: transcripts with unknown strand cannot have meaningful intronic positions.
        if self.strand == Strand::Unknown {
            return None;
        }
        for intron in introns {
            if intron.contains_genomic(genomic_pos) {
                let (g_start, g_end) = (intron.genomic_start?, intron.genomic_end?);
                // Use saturating_add to prevent overflow at u64::MAX
                let intron_length = (g_end - g_start).saturating_add(1);

                // Calculate distance from each boundary
                // Use saturating arithmetic to prevent overflow
                let (dist_to_5prime, dist_to_3prime) = match self.strand {
                    Strand::Plus => {
                        // Plus strand: genomic start is 5' boundary
                        let from_5prime = (genomic_pos - g_start).saturating_add(1); // 1-based offset
                        let from_3prime = (g_end - genomic_pos).saturating_add(1);
                        (from_5prime, from_3prime)
                    }
                    Strand::Minus => {
                        // Minus strand: genomic end is 5' boundary
                        let from_5prime = (g_end - genomic_pos).saturating_add(1);
                        let from_3prime = (genomic_pos - g_start).saturating_add(1);
                        (from_5prime, from_3prime)
                    }
                    // SAFETY: early return at top of fn guarantees strand != Unknown.
                    Strand::Unknown => unreachable!("strand unknown — guarded by early return"),
                };

                // Determine which boundary is closer and create position
                let position = if dist_to_5prime <= dist_to_3prime {
                    // Closer to 5' boundary (or equal): use +offset notation
                    IntronPosition {
                        intron_number: intron.number,
                        boundary: IntronBoundary::FivePrime,
                        offset: dist_to_5prime as i64,
                        tx_boundary_pos: intron.tx_5prime_boundary,
                        intron_length,
                    }
                } else {
                    // Closer to 3' boundary: use -offset notation
                    IntronPosition {
                        intron_number: intron.number,
                        boundary: IntronBoundary::ThreePrime,
                        offset: -(dist_to_3prime as i64),
                        tx_boundary_pos: intron.tx_3prime_boundary,
                        intron_length,
                    }
                };

                return Some((intron.clone(), position));
            }
        }

        None
    }

    /// Get the number of introns in this transcript
    pub fn intron_count(&self) -> usize {
        if self.exons.len() > 1 {
            self.exons.len() - 1
        } else {
            0
        }
    }

    /// Find an intron given a transcript boundary position and offset
    ///
    /// This is used to convert intronic positions like c.100+5 or c.200-10
    /// to find which intron they're in.
    ///
    /// # Arguments
    /// * `tx_boundary` - The transcript position of the exon boundary
    /// * `offset` - The offset into the intron (positive = after exon, negative = before exon)
    ///
    /// # Returns
    /// The intron if found, along with whether this is a 5' or 3' boundary reference
    pub fn find_intron_at_tx_boundary(&self, tx_boundary: u64, offset: i64) -> Option<&Intron> {
        Self::find_intron_at_tx_boundary_in(self.introns(), tx_boundary, offset)
    }

    /// Look up a transcript boundary in explicitly selected intron geometry.
    pub(crate) fn find_intron_at_tx_boundary_in(
        introns: &[Intron],
        tx_boundary: u64,
        offset: i64,
    ) -> Option<&Intron> {
        if offset > 0 {
            // A one-base exon shares the previous intron's 3' boundary and
            // the next intron's 5' boundary. The exact anchor wins globally.
            if let Some(intron) = introns.iter().find(|i| i.tx_5prime_boundary == tx_boundary) {
                return Some(intron);
            }
        }
        for intron in introns {
            if offset > 0 {
                // Fallback: CDS-to-tx mapped to the first base of the downstream exon
                // (e.g., c.729 maps to tx 1054 which is 3' boundary of this intron)
                if intron.tx_3prime_boundary == tx_boundary {
                    return Some(intron);
                }
            } else if offset < 0 {
                // Negative offset: c.N-offset means we're before the 3' boundary (start of downstream exon)
                if intron.tx_3prime_boundary == tx_boundary {
                    return Some(intron);
                }
                // Fallback: CDS-to-tx mapped to the last base of the upstream exon
                if intron.tx_5prime_boundary == tx_boundary {
                    return Some(intron);
                }
            }
        }
        None
    }

    /// Convert an intronic position to a genomic coordinate
    ///
    /// # Arguments
    /// * `tx_boundary` - The transcript position of the exon boundary (the base part of c.N+offset)
    /// * `offset` - The offset into the intron
    ///
    /// # Returns
    /// The genomic position if the transcript has genomic coordinates
    pub fn intronic_to_genomic(&self, tx_boundary: u64, offset: i64) -> Option<u64> {
        let introns = self.current_introns();
        let Some(intron) = Self::find_intron_at_tx_boundary_in(&introns, tx_boundary, offset)
        else {
            // No intron matches: the offset may point *past a transcript
            // terminus* rather than into an interior intron (e.g. `c.*N+offset`
            // 3' of the last exon, or `c.-N-offset` 5' of the first). There the
            // genome continues contiguously past the terminal exon, so we extend
            // the terminal exon's genomic coordinate linearly. #760.
            return self.extend_past_terminus(tx_boundary, offset);
        };

        // Get the genomic coordinates of the intron
        let (g_start, g_end) = (intron.genomic_start?, intron.genomic_end?);

        // An offset is a *distance into this intron*, so it is judged on its
        // magnitude — never on whether it happens to equal one of the parser's
        // unknown-offset sentinels. #1765.
        //
        // `unsigned_abs` is total where `-offset` is not: `i64::MIN` has no
        // positive twin, so the old `(-offset) as u64` aborted with "attempt to
        // negate with overflow" under `debug_assertions` and wrapped silently in
        // a `--release` wheel. The checked add/sub then keep an oversized
        // magnitude from wrapping the genomic coordinate.
        let distance = offset.unsigned_abs();

        let genomic = match (self.strand, offset > 0) {
            // c.N+offset: `offset` bases 3' of the upstream exon boundary,
            // counted from the intron's first base (the offset is 1-based).
            (Strand::Plus, true) => g_start.checked_add(distance)?.checked_sub(1)?,
            // c.N-offset: `|offset|` bases 5' of the downstream exon boundary,
            // counted back from the intron's last base.
            (Strand::Plus, false) => g_end.checked_sub(distance)?.checked_add(1)?,
            // On the minus strand genomic coordinates run against transcript
            // ones, so the two arms swap which intron edge they anchor on.
            (Strand::Minus, true) => g_end.checked_sub(distance)?.checked_add(1)?,
            (Strand::Minus, false) => g_start.checked_add(distance)?.checked_sub(1)?,
            (Strand::Unknown, _) => return None,
        };

        // An offset larger than the intron it is measured into names no
        // intronic base, so it names no genomic coordinate either. Without this
        // the arithmetic stays in range for any magnitude `u64` can hold, and
        // `i64::MAX - 1` returned a coordinate-shaped number ~9.2e18 bases
        // outside the intron rather than declining. #1765.
        (g_start..=g_end).contains(&genomic).then_some(genomic)
    }

    /// Map an offset that points *past a transcript terminus* to a genomic
    /// coordinate by extending the terminal exon's genomic position linearly.
    ///
    /// This handles intron-style offsets that have no enclosing intron because
    /// they fall 3' of the last exon or 5' of the first exon — e.g.
    /// `NG_012337.1(NM_003002.2):c.*824+10`, where `c.*824` is the final
    /// transcript base and `+10` continues into the contiguous genome past the
    /// 3' terminus (#760). The offset is only honored when `tx_boundary` is the
    /// matching terminal exon edge and points *outward*:
    /// - positive offset at the last transcript base → 3' of the transcript;
    /// - negative offset at the first transcript base → 5' of the transcript.
    ///
    /// Any other (interior, non-terminal) boundary returns `None` so a genuinely
    /// unmappable offset still fails rather than being silently extrapolated.
    fn extend_past_terminus(&self, tx_boundary: u64, offset: i64) -> Option<u64> {
        if offset == 0 || self.exons.is_empty() {
            return None;
        }
        let first_exon = self.exons.iter().min_by_key(|e| e.start)?;
        let last_exon = self.exons.iter().max_by_key(|e| e.end)?;

        let (terminal_exon, beyond_three_prime) = if offset > 0 && tx_boundary == last_exon.end {
            // 3' of the transcript terminus.
            (last_exon, true)
        } else if offset < 0 && tx_boundary == first_exon.start {
            // 5' of the transcript terminus.
            (first_exon, false)
        } else {
            return None;
        };

        let (g_start, g_end) = (terminal_exon.genomic_start?, terminal_exon.genomic_end?);
        let distance = offset.unsigned_abs();

        // The genomic anchor is the terminal exon edge nearest the terminus, and
        // the direction we walk depends on strand. On the plus strand 3' is
        // increasing genomic; on the minus strand 3' is decreasing genomic.
        match (self.strand, beyond_three_prime) {
            (Strand::Plus, true) => g_end.checked_add(distance),
            (Strand::Plus, false) => g_start.checked_sub(distance),
            (Strand::Minus, true) => g_start.checked_sub(distance),
            (Strand::Minus, false) => g_end.checked_add(distance),
            (Strand::Unknown, _) => None,
        }
    }

    /// Convert a genomic position to intronic transcript notation
    ///
    /// # Arguments
    /// * `genomic_pos` - The genomic position
    ///
    /// # Returns
    /// A tuple of (tx_boundary_position, offset) where:
    /// - tx_boundary_position is the CDS/transcript position of the nearest exon boundary
    /// - offset is positive (c.N+offset) or negative (c.N-offset)
    pub fn genomic_to_intronic(&self, genomic_pos: u64) -> Option<(u64, i64)> {
        let (intron, intron_pos) = self.find_intron_at_genomic(genomic_pos)?;

        match intron_pos.boundary {
            IntronBoundary::FivePrime => {
                // Reference the 5' exon boundary with positive offset
                Some((intron.tx_5prime_boundary, intron_pos.offset))
            }
            IntronBoundary::ThreePrime => {
                // Reference the 3' exon boundary with negative offset
                Some((intron.tx_3prime_boundary, intron_pos.offset))
            }
        }
    }
}

/// Position within an intron
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IntronPosition {
    /// Intron number (1-based)
    pub intron_number: u32,
    /// Which exon boundary this position is relative to
    pub boundary: IntronBoundary,
    /// Offset from the boundary (positive for 5' boundary, negative for 3')
    pub offset: i64,
    /// Transcript position of the exon boundary
    pub tx_boundary_pos: u64,
    /// Total length of the intron in bases
    pub intron_length: u64,
}

// Every predicate below reads `offset` as a *magnitude*, via `unsigned_abs`
// rather than `abs`. `IntronPosition` is derived from genomic coordinates and
// so is bounded by its own intron in practice, but its fields are public and
// `i64::MIN.abs()` overflows — a panic under `overflow-checks` and a wrap to a
// negative value in release, which passes every `<= n` test below. Sibling
// `distance_from_donor` / `distance_from_acceptor` already used `unsigned_abs`;
// these now agree with them (#1767).
//
// Totality is not a distance claim: `offset` here is a bare `i64`, so a caller
// that may hold an unknown-offset sentinel must screen it with
// `crate::hgvs::parser::position::is_unknown_offset` first — none of these
// predicates can decline, and `is_deep_intronic` answers `true` for a sentinel,
// which is a ">50 bp" claim the input does not support.
//
// **Two of the items below are NOT `bool`, so "it cannot decline" is not the
// reason they were left (#1841).** That PR made `IntronicRegion::from_offset`
// and `EffectPredictor::classify_splice_variant` return `Option`, on the ground
// that a value naming a distance band is not a true answer for a sentinel, and
// it scoped itself to the two entry points whose return type was in the way.
// The scope, not the shape, is why these stayed:
//
// - `splice_site_type` returns `SpliceSiteType` — five distance bands, the same
//   shape as `IntronicRegion` and no more able to state one for a sentinel. It
//   would take the identical `Option` treatment; it was simply outside an
//   approved break. Do not read the `bool` argument above as covering it.
// - `distance_from_donor` / `distance_from_acceptor` ALREADY return `Option<u64>`,
//   so they had a decline channel and did not use it. **Closed by #1916**: the
//   cross-boundary arm computed `intron_length - offset.unsigned_abs()`, an
//   unchecked `u64` subtraction that underflowed for ANY magnitude exceeding the
//   intron — panicking under `overflow-checks` and wrapping to a colossal
//   "distance" in release. Both now route through `measured_offset` and decline.
//   `unsigned_abs` closed the ladder's overflow in #1767 and left that
//   subtraction untouched, so the hardening pass was incomplete there rather
//   than deliberately scoped.
//
// `splice_site_type` is not reachable from a string entry point today; it is
// reachable by a library caller, because every field of this struct is `pub`.
impl IntronPosition {
    // The predicates below are cumulative *bands* ("within n bases of the
    // exon"), while `SpliceSiteType` is a *partition* into bins. The two are
    // different shapes of the same ladder, and a band is not a rung — but it is
    // a *union of bins*, so it can still be spelled over the ladder rather than
    // as its own threshold, and the rungs live once, on
    // `SpliceSiteType::from_distance_on_side`.
    //
    // That correction matters for more than tidiness. These predicates take the
    // magnitude with `unsigned_abs` because `abs()` panics on `i64::MIN`, the
    // `-?` unknown-offset sentinel, and wraps to a *canonical splice site* in
    // release — see the note on `from_distance_on_side`. Deriving inherits that
    // totality from the one place it is written, instead of depending on four
    // copies of `unsigned_abs` all staying correct.
    //
    // `is_near_splice_site` is the exception: its 10 is on neither ladder, so
    // there is no union of bins to spell it as, and it keeps both its own
    // literal and its own `unsigned_abs`. See its documentation and #1766.

    /// Check if this is a deep intronic position (>50bp from nearest exon)
    ///
    /// Derived from [`IntronPosition::splice_site_type`] rather than restating
    /// the 50-rung. Answer-preserving against the former
    /// `offset.unsigned_abs() > 50`: that rung is the same on the donor and
    /// acceptor sides, so reading the side from `boundary` cannot change the
    /// verdict. Verified exhaustively by
    /// `the_intron_position_band_predicates_derive_from_the_one_shape_a_ladder`
    /// over every offset in `-300..=300` **plus both unknown-offset sentinels**,
    /// against both `boundary` values. The sentinels are the case that matters:
    /// the ladder's own `unsigned_abs` lands them in
    /// [`SpliceSiteType::DeepIntronic`], so this reports `true` for them exactly
    /// as the literal did — which is also what
    /// `the_unknown_offset_sentinels_do_not_panic_or_read_as_canonical` pins.
    pub fn is_deep_intronic(&self) -> bool {
        matches!(self.splice_site_type(), SpliceSiteType::DeepIntronic)
    }

    /// Check if this is at a canonical splice site (within 2bp of exon)
    ///
    /// Derived from [`IntronPosition::splice_site_type`]; see
    /// [`IntronPosition::is_deep_intronic`] for why that is answer-preserving.
    pub fn is_canonical_splice_site(&self) -> bool {
        matches!(
            self.splice_site_type(),
            SpliceSiteType::DonorCanonical | SpliceSiteType::AcceptorCanonical
        )
    }

    /// Check if this is within 10bp of an exon boundary
    ///
    /// # This is NOT [`SpliceSiteType::NearSplice`], and the 10 is UNSETTLED
    ///
    /// The `10` here appears on neither of ferro's splice ladders — shape A is
    /// donor 2/6/20/50 and acceptor 2/12/20/50, shape B is 2/8 — so unlike the
    /// three predicates beside it, this one cannot be re-expressed as a set of
    /// [`SpliceSiteType`] bins. It therefore still carries its own threshold.
    ///
    /// It **contradicts** [`SpliceSiteType::NearSplice`] in both directions:
    ///
    /// | offset | `is_near_splice_site()` | `splice_site_type()` |
    /// |---|---|---|
    /// | 5 | `true` | `DonorExtended` — not `NearSplice` |
    /// | 30 | `false` | `NearSplice` |
    ///
    /// Measured: the two disagree at **80 of the 120** non-zero offsets in
    /// `-60..=60`. They agree only where both are false (`11..=20` and `>50`).
    ///
    /// **The question is open (#1766) and is deliberately not answered here.**
    /// Either the 10 is a third, intentional band that must be renamed and
    /// documented as such, or it is a stale literal and this should become
    /// `matches!(self.splice_site_type(), SpliceSiteType::NearSplice)` — which
    /// would move the answers of a public predicate. Neither the HGVS spec nor
    /// the project's ruling ledger determines it: the spec defines splice donor
    /// and acceptor sites qualitatively (`background/glossary.md:250-256`) and
    /// states no distance threshold anywhere, so the whole ladder is ferro's
    /// house policy and picking a rung here would be a decision, not a
    /// refactor. The disagreement is pinned as undecided by two guards in
    /// `tests/it/splice_ladder_shapes.rs`, so that changing either side without
    /// recording a ruling fails the build:
    /// `is_near_splice_site_contradicts_the_near_splice_bin` pins the
    /// disagreement with that one bin and its 80/120 census, and
    /// `only_is_near_splice_site_splits_a_ladder_bin` pins the more general
    /// fact that 10 cuts the interiors of `DonorRegion` (7..=20) and
    /// `AcceptorExtended` (3..=12), so no union of bins can express it.
    pub fn is_near_splice_site(&self) -> bool {
        self.offset.unsigned_abs() <= 10
    }

    /// Check if this is in the extended splice region (within 20bp of exon)
    ///
    /// A cumulative band, so it is `true` for the canonical bins too — the
    /// canonical site is *within* 20 bases of the exon. That is why this is not
    /// simply the `*Extended`/`*Region` bins: it is every bin inside the
    /// 20-rung, which is the same set the former `offset.unsigned_abs() <= 20`
    /// selected.
    ///
    /// Written as an exhaustive `match` rather than a `matches!` on purpose: a
    /// new [`SpliceSiteType`] bin must not silently default to one side of this
    /// band, it must fail to compile until someone decides.
    pub fn is_extended_splice_region(&self) -> bool {
        match self.splice_site_type() {
            SpliceSiteType::DonorCanonical
            | SpliceSiteType::AcceptorCanonical
            | SpliceSiteType::DonorExtended
            | SpliceSiteType::AcceptorExtended
            | SpliceSiteType::DonorRegion
            | SpliceSiteType::AcceptorRegion => true,
            SpliceSiteType::NearSplice | SpliceSiteType::DeepIntronic => false,
        }
    }

    /// Get the splice site type based on position
    ///
    /// The ladder itself lives on [`SpliceSiteType::from_distance_on_side`];
    /// this only supplies the side, which is taken from `boundary` rather than
    /// from the sign of `offset` because the two are independent fields and
    /// `boundary` is the authoritative one.
    pub fn splice_site_type(&self) -> SpliceSiteType {
        SpliceSiteType::from_distance_on_side(self.offset, self.boundary)
    }

    /// `offset` read as a measured distance in bases from [`Self::boundary`],
    /// or `None` where it measures nothing (#1916).
    ///
    /// Two regimes decline, and neither is a computation that could be made to
    /// succeed by clamping — in both, *no* distance follows from the record:
    ///
    /// - **An unknown-offset sentinel** (`c.N+?` / `c.N-?`). Per
    ///   [`is_unknown_offset`] these denote a position unbounded in one
    ///   direction, "from which no distance can be derived at all". #1767
    ///   applied that to [`IntronicConsequence::from_cds_pos`] and #1841 to
    ///   [`IntronicRegion::from_offset`] and
    ///   [`EffectPredictor::classify_splice_variant`]; the two callers below
    ///   already returned `Option`, so they needed no API break to say it.
    /// - **A magnitude exceeding `intron_length`.** The record asserts a
    ///   position inside an intron of that length sitting further than that
    ///   from one of its own boundaries. No position in the intron does, so the
    ///   record is self-inconsistent and neither distance is derivable from it.
    ///   Offsets are 1-based from their boundary, so a magnitude of exactly
    ///   `intron_length` is the far-edge base and still answers; `+ 1` is the
    ///   first base of the flanking exon and declines.
    ///
    /// **Postcondition: `result <= intron_length`.** That is what makes the
    /// cross-boundary subtraction in both callers total, and it is why the
    /// magnitude test lives here rather than at the one arm that underflowed —
    /// screening only that arm would leave the two functions disagreeing about
    /// one position, `distance_from_donor() == None` beside
    /// `distance_from_acceptor() == Some(300)`.
    ///
    /// A position produced by [`Transcript::find_intron_at_genomic`] always
    /// satisfies both conditions: it maintains `dist_to_5prime + dist_to_3prime
    /// == intron_length + 1` with both terms at least 1, and never mints a
    /// sentinel. So this declines only for a record a library caller built by
    /// hand — which every field of this struct being `pub` permits.
    ///
    /// [`is_unknown_offset`]: crate::hgvs::parser::position::is_unknown_offset
    /// [`IntronicConsequence::from_cds_pos`]: crate::convert::noncoding::IntronicConsequence::from_cds_pos
    /// [`IntronicRegion::from_offset`]: crate::convert::noncoding::IntronicRegion::from_offset
    /// [`EffectPredictor::classify_splice_variant`]: crate::effect::EffectPredictor::classify_splice_variant
    fn measured_offset(&self) -> Option<u64> {
        if crate::hgvs::parser::position::is_unknown_offset(self.offset) {
            return None;
        }
        let magnitude = self.offset.unsigned_abs();
        (magnitude <= self.intron_length).then_some(magnitude)
    }

    /// Get distance from splice donor (5' end of intron)
    ///
    /// `None` when [`Self::measured_offset`] declines — the offset states no
    /// distance, so neither does this.
    pub fn distance_from_donor(&self) -> Option<u64> {
        let measured = self.measured_offset()?;
        match self.boundary {
            IntronBoundary::FivePrime => Some(measured),
            // Distance = intron_length - distance_from_3prime. Total: the
            // postcondition of `measured_offset` is `measured <= intron_length`.
            IntronBoundary::ThreePrime => Some(self.intron_length - measured),
        }
    }

    /// Get distance from splice acceptor (3' end of intron)
    ///
    /// `None` when [`Self::measured_offset`] declines — the offset states no
    /// distance, so neither does this.
    pub fn distance_from_acceptor(&self) -> Option<u64> {
        let measured = self.measured_offset()?;
        match self.boundary {
            IntronBoundary::ThreePrime => Some(measured),
            // Distance = intron_length - distance_from_5prime. Total for the
            // same reason as its mirror image above.
            IntronBoundary::FivePrime => Some(self.intron_length - measured),
        }
    }
}

/// Which boundary of an intron a position is relative to
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntronBoundary {
    /// 5' boundary (end of upstream exon) - uses + offset notation
    FivePrime,
    /// 3' boundary (start of downstream exon) - uses - offset notation
    ThreePrime,
}

/// How many intronic bases at each end of an intron form its canonical splice
/// site: the donor dinucleotide (+1, +2) and the acceptor dinucleotide (-2,
/// -1). This is the first rung of [`SpliceSiteType::from_distance_on_side`] on
/// both sides, kept here so a caller that needs the width itself (rather than
/// one position's bin) does not restate it.
pub(crate) const CANONICAL_SPLICE_SITE_WIDTH: u64 = 2;

/// Type of splice site position
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpliceSiteType {
    /// Canonical splice donor (GT, positions +1 to +2)
    DonorCanonical,
    /// Extended splice donor consensus (positions +3 to +6)
    DonorExtended,
    /// Splice donor region (positions +7 to +20)
    DonorRegion,
    /// Canonical splice acceptor (AG, positions -1 to -2)
    AcceptorCanonical,
    /// Extended splice acceptor including polypyrimidine tract (positions -3 to -12)
    AcceptorExtended,
    /// Splice acceptor region (positions -13 to -20)
    AcceptorRegion,
    /// Near splice site but not in critical region (21-50bp from exon)
    NearSplice,
    /// Deep intronic (>50bp from nearest exon)
    DeepIntronic,
}

impl SpliceSiteType {
    /// Classify a signed intronic offset into ferro's fine-grained splice bins.
    ///
    /// # Which question this answers
    ///
    /// This is **ferro's own splice-distance granularity**: donor 2/6/20/50,
    /// acceptor 2/12/20/50, with the donor and acceptor sides distinguished at
    /// every rung. The rungs themselves live in exactly one body,
    /// [`SpliceSiteType::from_distance_on_side`], which this delegates to;
    /// [`IntronPosition::splice_site_type`],
    /// [`crate::convert::noncoding::IntronicConsequence`] and
    /// [`crate::convert::noncoding::IntronicRegion`] all derive from that same
    /// body rather than restating the thresholds.
    ///
    /// The exception, named so it is not mistaken for coverage: `IntronPosition`
    /// also carries four standalone predicates — `is_canonical_splice_site`
    /// (2), `is_extended_splice_region` (20), `is_deep_intronic` (50) and
    /// `is_near_splice_site` (10, a threshold on **neither** ladder) — which
    /// still spell their thresholds inline and are not derived from here.
    ///
    /// It is deliberately **not** the SO-term consequence call. That question —
    /// "which Sequence Ontology term does VEP assign?" — is answered by
    /// [`crate::effect::SpliceRegionBin`], on a coarser ladder (2/8) that
    /// disagrees with this one by construction: offset `+10` is a `DonorRegion`
    /// here (and `-10` an `AcceptorExtended`, the acceptor side reaching to 12)
    /// while both are a plain intron variant there. The two are cross-tested at
    /// their boundary offsets in `tests/it/splice_ladder_shapes.rs`; neither is
    /// wrong, and they must not be merged.
    ///
    /// # Arguments
    ///
    /// * `offset` - signed intronic offset. Positive is the 5' end of the
    ///   intron (splice **donor** side, HGVS `+n`); zero or negative is the 3'
    ///   end (splice **acceptor** side, HGVS `-n`).
    pub fn from_signed_offset(offset: i64) -> Self {
        let side = if offset > 0 {
            IntronBoundary::FivePrime
        } else {
            IntronBoundary::ThreePrime
        };
        // Not `offset.abs()`: the callee takes the magnitude with
        // `unsigned_abs`, and `i64::MIN.abs()` panics. See the note on
        // `from_distance_on_side`.
        Self::from_distance_on_side(offset, side)
    }

    /// Classify a distance from an exon boundary against an explicit intron side.
    ///
    /// This is where the rungs live. [`SpliceSiteType::from_signed_offset`] is
    /// the thin wrapper that *derives* the side from the offset's sign and then
    /// calls this; the split exists because [`IntronPosition`] carries its side
    /// as a field rather than as the sign of its offset — and an
    /// `IntronPosition` with `offset == 0` on the 5' boundary must still
    /// classify as a donor, which reading the sign alone would get wrong.
    ///
    /// # Arguments
    ///
    /// # The magnitude is taken with `unsigned_abs`, deliberately
    ///
    /// `i64::MIN.abs()` **panics** in a debug build and wraps back to
    /// `i64::MIN` in a release one, where every `abs_offset <= n` test below
    /// would then read *true* and report a canonical splice site. That is not
    /// hypothetical input: `c.<base>-?` parses to `offset == Some(i64::MIN)`
    /// (`parser::position::OFFSET_UNKNOWN_NEGATIVE`), and this ladder is
    /// reachable from the web service's untrusted-input handler. `unsigned_abs`
    /// is total, so the sentinel lands in [`Self::DeepIntronic`] instead — still
    /// not a *meaningful* answer for an unknown offset, but a conservative one
    /// rather than a panic or a HIGH-impact claim. Declining outright for an
    /// unknown offset is a separate behaviour question, not settled here.
    ///
    /// # Arguments
    ///
    /// * `distance` - distance from the exon boundary; its sign is ignored.
    /// * `side` - which end of the intron the distance is measured from.
    pub fn from_distance_on_side(distance: i64, side: IntronBoundary) -> Self {
        let abs_offset = distance.unsigned_abs();
        if side == IntronBoundary::FivePrime {
            // 5' end of intron = splice donor site
            if abs_offset <= CANONICAL_SPLICE_SITE_WIDTH {
                Self::DonorCanonical
            } else if abs_offset <= 6 {
                Self::DonorExtended
            } else if abs_offset <= 20 {
                Self::DonorRegion
            } else if abs_offset <= 50 {
                Self::NearSplice
            } else {
                Self::DeepIntronic
            }
        } else {
            // 3' end of intron = splice acceptor site
            if abs_offset <= CANONICAL_SPLICE_SITE_WIDTH {
                Self::AcceptorCanonical
            } else if abs_offset <= 12 {
                // The 12-rung is the POLYPYRIMIDINE TRACT, which abuts the
                // acceptor (roughly -5 to -15) — not the branch point, which
                // sits further out at roughly -18 to -35 and therefore falls in
                // `AcceptorRegion`/`NearSplice`. This comment used to cite the
                // branch point, a region the threshold it annotated excludes.
                Self::AcceptorExtended
            } else if abs_offset <= 20 {
                Self::AcceptorRegion
            } else if abs_offset <= 50 {
                Self::NearSplice
            } else {
                Self::DeepIntronic
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_test_transcript() -> Transcript {
        Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            sequence: Some("ATGCATGCATGCATGCATGC".to_string()), // 20 bases
            cds_start: Some(5),
            cds_end: Some(15),
            exons: vec![
                Exon::new(1, 1, 7),
                Exon::new(2, 8, 14),
                Exon::new(3, 15, 20),
            ],
            chromosome: None,
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        }
    }

    fn make_test_transcript_with_genomic() -> Transcript {
        Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.4".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            sequence: Some("ATGCATGCATGCATGCATGC".to_string()),
            cds_start: Some(5),
            cds_end: Some(15),
            exons: vec![
                Exon::with_genomic(1, 1, 7, 50189542, 50189548),
                Exon::with_genomic(2, 8, 14, 50190100, 50190106),
                Exon::with_genomic(3, 15, 20, 50190500, 50190505),
            ],
            chromosome: Some("chr17".to_string()),
            genomic_start: Some(50189542),
            genomic_end: Some(50190505),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::Select,
            refseq_match: None,
            ensembl_match: Some("ENST00000123456.5".to_string()),
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        }
    }

    #[test]
    fn test_transcript_sequence_length() {
        let tx = make_test_transcript();
        assert_eq!(tx.sequence_length(), 20);
    }

    /// A sequence-less transcript with a malformed exon (`end < start`) must
    /// not underflow `u64`; `Exon::len()` saturates to 0 instead.
    ///
    /// Uses the `..Default::default()` pattern enabled by `Transcript: Default`
    /// to keep the fixture focused on the malformed-exon detail it actually
    /// pins; new optional fields added to `Transcript` no longer require an
    /// update here.
    #[test]
    fn test_transcript_sequence_length_fallback_handles_malformed_exon() {
        let mut bad_exon = Exon::new(1, 10, 20);
        bad_exon.end = 5; // end < start
        let tx = Transcript {
            id: "NM_BAD.1".to_string(),
            exons: vec![bad_exon, Exon::new(2, 21, 30)],
            ..Default::default()
        };
        // First exon contributes 0 (malformed); second contributes 10.
        assert_eq!(tx.sequence_length(), 10);
    }

    /// Pin `Transcript::default()` so test fixtures and reference producers
    /// can rely on the spread-update pattern (`..Default::default()`).
    ///
    /// Future field additions to `Transcript` are non-breaking for any
    /// callsite that uses the spread pattern. See #310 (where adding
    /// `protein_id` required touching every literal that didn't).
    #[test]
    fn test_transcript_default_is_minimal_and_non_coding() {
        let tx = Transcript::default();
        assert_eq!(tx.id, "");
        assert_eq!(tx.gene_symbol, None);
        assert_eq!(tx.strand, Strand::Plus);
        assert_eq!(tx.sequence, None);
        assert_eq!(tx.cds_start, None);
        assert_eq!(tx.cds_end, None);
        assert!(tx.exons.is_empty());
        assert_eq!(tx.chromosome, None);
        assert_eq!(tx.genomic_start, None);
        assert_eq!(tx.genomic_end, None);
        assert_eq!(tx.genome_build, GenomeBuild::GRCh38);
        assert_eq!(tx.mane_status, ManeStatus::None);
        assert_eq!(tx.refseq_match, None);
        assert_eq!(tx.ensembl_match, None);
        assert_eq!(tx.protein_id, None);
        assert!(tx.exon_cigars.is_empty());
        assert!(!tx.is_coding());
    }

    /// Pin the spread-update ergonomic: build a `Transcript` with only the
    /// fields that matter for the test, letting `Default` supply the rest.
    #[test]
    fn test_transcript_default_supports_spread_update() {
        let tx = Transcript {
            id: "NM_DEMO.1".to_string(),
            gene_symbol: Some("DEMO".to_string()),
            sequence: Some("ATGTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(6),
            exons: vec![Exon::new(1, 1, 6)],
            ..Default::default()
        };
        assert_eq!(tx.id, "NM_DEMO.1");
        assert_eq!(tx.gene_symbol.as_deref(), Some("DEMO"));
        assert_eq!(tx.sequence_length(), 6);
        assert!(tx.is_coding());
        // Everything else stays at the default — no boilerplate required.
        assert_eq!(tx.strand, Strand::Plus);
        assert_eq!(tx.refseq_match, None);
        assert_eq!(tx.protein_id, None);
    }

    #[test]
    fn test_transcript_is_coding() {
        let tx = make_test_transcript();
        assert!(tx.is_coding());

        let noncoding = Transcript {
            cds_start: None,
            cds_end: None,
            ..tx
        };
        assert!(!noncoding.is_coding());
    }

    #[test]
    fn test_transcript_cds_length() {
        let tx = make_test_transcript();
        assert_eq!(tx.cds_length(), Some(11));
    }

    #[test]
    fn test_exon_contains() {
        let exon = Exon::new(1, 10, 20);
        assert!(exon.contains(10));
        assert!(exon.contains(15));
        assert!(exon.contains(20));
        assert!(!exon.contains(9));
        assert!(!exon.contains(21));
    }

    #[test]
    fn test_exon_at() {
        let tx = make_test_transcript();
        let exon = tx.exon_at(10).unwrap();
        assert_eq!(exon.number, 2);
    }

    #[test]
    fn test_get_sequence() {
        let tx = make_test_transcript();
        assert_eq!(tx.get_sequence(0, 3), Some("ATG"));
    }

    /// #1472 — a zero-length range is empty, not out of bounds.
    ///
    /// Unit-level rather than only through a provider because the contract
    /// belongs to this function: the provider merely maps `None` onto
    /// `InvalidCoordinates`, so an integration assertion would be measuring the
    /// dispatch as much as the bounds test. The 20-base fixture makes each
    /// boundary explicit.
    #[test]
    fn get_sequence_treats_a_zero_length_range_as_empty() {
        let tx = make_test_transcript(); // "ATGCATGCATGCATGCATGC", 20 bases

        // Interior interbase points read no bases and are legal.
        assert_eq!(tx.get_sequence(0, 0), Some(""));
        assert_eq!(tx.get_sequence(9, 9), Some(""));
        assert_eq!(tx.get_sequence(19, 19), Some(""));

        // Non-empty reads are unaffected, bases included.
        assert_eq!(tx.get_sequence(0, 3), Some("ATG"));
        assert_eq!(tx.get_sequence(16, 20), Some("ATGC"));
    }

    /// The discriminating half of #1472: only zero *length* was relaxed, not
    /// out of *range* and not an inverted range. Both shared the old
    /// `start < end` test, so a fix that simply dropped it would pass the
    /// zero-length assertions above and break these.
    #[test]
    fn get_sequence_still_rejects_out_of_range_and_inverted_ranges() {
        let tx = make_test_transcript(); // 20 bases

        // Zero length at or past the end: `start` names no base the sequence
        // has. `20` is the junction past the last base, which the contig path
        // also refuses via its `start >= len` guard — the two must agree.
        assert_eq!(tx.get_sequence(20, 20), None);
        assert_eq!(tx.get_sequence(999, 999), None);

        // Non-empty but past the end.
        assert_eq!(tx.get_sequence(18, 21), None);

        // Inverted.
        assert_eq!(tx.get_sequence(11, 9), None);
    }

    #[test]
    fn test_strand_display() {
        assert_eq!(format!("{}", Strand::Plus), "+");
        assert_eq!(format!("{}", Strand::Minus), "-");
    }

    #[test]
    fn test_genome_build_display() {
        assert_eq!(format!("{}", GenomeBuild::GRCh37), "GRCh37");
        assert_eq!(format!("{}", GenomeBuild::GRCh38), "GRCh38");
        assert_eq!(format!("{}", GenomeBuild::Unknown), "Unknown");
    }

    #[test]
    fn test_genome_build_default() {
        assert_eq!(GenomeBuild::default(), GenomeBuild::GRCh38);
    }

    #[test]
    fn test_exon_with_genomic() {
        let exon = Exon::with_genomic(1, 1, 100, 50000, 50099);
        assert_eq!(exon.number, 1);
        assert_eq!(exon.start, 1);
        assert_eq!(exon.end, 100);
        assert_eq!(exon.genomic_start, Some(50000));
        assert_eq!(exon.genomic_end, Some(50099));
    }

    #[test]
    fn test_transcript_has_genomic_coords() {
        let tx = make_test_transcript();
        assert!(!tx.has_genomic_coords());

        let tx_genomic = make_test_transcript_with_genomic();
        assert!(tx_genomic.has_genomic_coords());
    }

    #[test]
    fn test_transcript_genomic_length() {
        let tx = make_test_transcript();
        assert_eq!(tx.genomic_length(), None);

        let tx_genomic = make_test_transcript_with_genomic();
        // 50190505 - 50189542 + 1 = 964
        assert_eq!(tx_genomic.genomic_length(), Some(964));
    }

    #[test]
    fn test_transcript_contains_genomic_pos() {
        let tx = make_test_transcript();
        assert!(!tx.contains_genomic_pos(50189542));

        let tx_genomic = make_test_transcript_with_genomic();
        assert!(tx_genomic.contains_genomic_pos(50189542)); // start
        assert!(tx_genomic.contains_genomic_pos(50190000)); // middle
        assert!(tx_genomic.contains_genomic_pos(50190505)); // end
        assert!(!tx_genomic.contains_genomic_pos(50189541)); // before
        assert!(!tx_genomic.contains_genomic_pos(50190506)); // after
    }

    #[test]
    fn test_mane_status_default() {
        assert_eq!(ManeStatus::default(), ManeStatus::None);
    }

    #[test]
    fn test_strand_deserialize_unknown_from_dot_and_question_mark() {
        // GFF3 accepts both `.` and `?` for unknown strand; `Strand::Unknown` must
        // round-trip from JSON for both forms.
        let from_dot: Strand = serde_json::from_str("\".\"").unwrap();
        let from_q: Strand = serde_json::from_str("\"?\"").unwrap();
        assert_eq!(from_dot, Strand::Unknown);
        assert_eq!(from_q, Strand::Unknown);
    }

    #[test]
    fn test_mane_status_methods() {
        assert!(!ManeStatus::None.is_mane());
        assert!(!ManeStatus::None.is_select());
        assert!(!ManeStatus::None.is_plus_clinical());

        assert!(ManeStatus::Select.is_mane());
        assert!(ManeStatus::Select.is_select());
        assert!(!ManeStatus::Select.is_plus_clinical());

        assert!(ManeStatus::PlusClinical.is_mane());
        assert!(!ManeStatus::PlusClinical.is_select());
        assert!(ManeStatus::PlusClinical.is_plus_clinical());
    }

    #[test]
    fn test_mane_status_priority() {
        assert!(ManeStatus::Select.priority() < ManeStatus::PlusClinical.priority());
        assert!(ManeStatus::PlusClinical.priority() < ManeStatus::None.priority());
    }

    #[test]
    fn test_mane_status_display() {
        assert_eq!(format!("{}", ManeStatus::None), "");
        assert_eq!(format!("{}", ManeStatus::Select), "MANE Select");
        assert_eq!(
            format!("{}", ManeStatus::PlusClinical),
            "MANE Plus Clinical"
        );
    }

    #[test]
    fn test_transcript_mane_methods() {
        let tx = make_test_transcript();
        assert!(!tx.is_mane());
        assert!(!tx.is_mane_select());
        assert!(!tx.is_mane_plus_clinical());

        let tx_mane = make_test_transcript_with_genomic();
        assert!(tx_mane.is_mane());
        assert!(tx_mane.is_mane_select());
        assert!(!tx_mane.is_mane_plus_clinical());
    }

    #[test]
    fn test_transcript_matched_accessions() {
        let tx = make_test_transcript_with_genomic();
        assert_eq!(tx.refseq_match, None);
        assert_eq!(tx.ensembl_match, Some("ENST00000123456.5".to_string()));
    }

    #[test]
    fn test_calculate_introns() {
        let tx = make_test_transcript_with_genomic();
        let introns = tx.calculate_introns();

        // Should have 2 introns for 3 exons
        assert_eq!(introns.len(), 2);

        // Intron 1 is between exon 1 and exon 2
        let intron1 = &introns[0];
        assert_eq!(intron1.number, 1);
        assert_eq!(intron1.upstream_exon, 1);
        assert_eq!(intron1.downstream_exon, 2);
        assert_eq!(intron1.tx_5prime_boundary, 7); // end of exon 1
        assert_eq!(intron1.tx_3prime_boundary, 8); // start of exon 2

        // Intron 2 is between exon 2 and exon 3
        let intron2 = &introns[1];
        assert_eq!(intron2.number, 2);
        assert_eq!(intron2.upstream_exon, 2);
        assert_eq!(intron2.downstream_exon, 3);
    }

    #[test]
    fn test_intron_genomic_coords() {
        let tx = make_test_transcript_with_genomic();
        let introns = tx.calculate_introns();

        // Intron 1 genomic: 50189549 to 50190099 (between exon 1 end 50189548 and exon 2 start 50190100)
        let intron1 = &introns[0];
        assert_eq!(intron1.genomic_start, Some(50189549));
        assert_eq!(intron1.genomic_end, Some(50190099));
        assert!(intron1.genomic_length().is_some());
        assert_eq!(intron1.genomic_length().unwrap(), 551);
    }

    #[test]
    fn test_intron_contains_genomic() {
        let tx = make_test_transcript_with_genomic();
        let introns = tx.calculate_introns();
        let intron1 = &introns[0];

        // Position inside intron 1
        assert!(intron1.contains_genomic(50189600));
        assert!(intron1.contains_genomic(50190000));

        // Position outside intron 1
        assert!(!intron1.contains_genomic(50189548)); // in exon 1
        assert!(!intron1.contains_genomic(50190100)); // in exon 2
    }

    #[test]
    fn test_find_intron_at_genomic() {
        let tx = make_test_transcript_with_genomic();

        // Position in intron 1 (close to 5' end)
        let result = tx.find_intron_at_genomic(50189550);
        assert!(result.is_some());
        let (intron, pos) = result.unwrap();
        assert_eq!(intron.number, 1);
        assert_eq!(pos.intron_number, 1);
        assert_eq!(pos.boundary, IntronBoundary::FivePrime);
        assert_eq!(pos.offset, 2); // 2 bases into intron

        // Position in intron 1 (close to 3' end)
        let result = tx.find_intron_at_genomic(50190098);
        assert!(result.is_some());
        let (_, pos) = result.unwrap();
        assert_eq!(pos.boundary, IntronBoundary::ThreePrime);
        assert!(pos.offset < 0);
    }

    #[test]
    fn test_intron_position_splice_site_type() {
        // Test canonical donor (+1, +2)
        let pos = IntronPosition {
            intron_number: 1,
            boundary: IntronBoundary::FivePrime,
            offset: 1,
            tx_boundary_pos: 100,
            intron_length: 500,
        };
        assert_eq!(pos.splice_site_type(), SpliceSiteType::DonorCanonical);
        assert!(pos.is_canonical_splice_site());
        assert!(!pos.is_deep_intronic());

        // Test canonical acceptor (-1, -2)
        let pos = IntronPosition {
            intron_number: 1,
            boundary: IntronBoundary::ThreePrime,
            offset: -2,
            tx_boundary_pos: 200,
            intron_length: 500,
        };
        assert_eq!(pos.splice_site_type(), SpliceSiteType::AcceptorCanonical);

        // Test deep intronic (>50bp)
        let pos = IntronPosition {
            intron_number: 1,
            boundary: IntronBoundary::FivePrime,
            offset: 100,
            tx_boundary_pos: 100,
            intron_length: 500,
        };
        assert_eq!(pos.splice_site_type(), SpliceSiteType::DeepIntronic);
        assert!(pos.is_deep_intronic());
    }

    #[test]
    fn test_intron_position_distances() {
        let pos = IntronPosition {
            intron_number: 1,
            boundary: IntronBoundary::FivePrime,
            offset: 10,
            tx_boundary_pos: 100,
            intron_length: 500,
        };

        // Distance from donor should be the offset
        assert_eq!(pos.distance_from_donor(), Some(10));
        // Distance from acceptor should be intron_length - offset
        assert_eq!(pos.distance_from_acceptor(), Some(490));
    }

    #[test]
    fn test_intron_count() {
        let tx = make_test_transcript_with_genomic();
        assert_eq!(tx.intron_count(), 2);

        // Single exon transcript should have 0 introns
        let single_exon = Transcript {
            cds_start_incomplete: false,
            id: "NR_TEST.1".to_string(),
            gene_symbol: None,
            strand: Strand::Plus,
            sequence: Some("A".repeat(100)),
            cds_start: None,
            cds_end: None,
            exons: vec![Exon::new(1, 1, 100)],
            chromosome: None,
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: std::sync::OnceLock::new(),
        };
        assert_eq!(single_exon.intron_count(), 0);
    }

    #[test]
    fn test_find_intron_boundary_at_exon_start() {
        // When CDS-to-tx maps a position to the first base of the downstream exon,
        // a positive offset should still find the intron just before that exon.
        let tx = make_test_transcript_with_genomic();
        let introns = tx.introns();

        // Intron 1: tx_5prime_boundary=7, tx_3prime_boundary=8
        // If we query with tx_boundary=8 (start of exon 2) and offset=+4,
        // we should still find intron 1 via the fallback
        let result = tx.find_intron_at_tx_boundary(8, 4);
        assert!(
            result.is_some(),
            "Should find intron when position is at downstream exon start with positive offset"
        );
        assert_eq!(result.unwrap().number, introns[0].number);

        // Standard case: tx_boundary=7 (end of exon 1) with offset=+4
        let result = tx.find_intron_at_tx_boundary(7, 4);
        assert!(result.is_some());
        assert_eq!(result.unwrap().number, introns[0].number);

        // Negative offset fallback: tx_boundary=7 (end of exon 1) with offset=-4
        // should find intron 1 via the fallback
        let result = tx.find_intron_at_tx_boundary(7, -4);
        assert!(
            result.is_some(),
            "Should find intron when position is at upstream exon end with negative offset"
        );
        assert_eq!(result.unwrap().number, introns[0].number);
    }

    #[test]
    fn exact_intron_boundary_wins_at_a_one_base_exon() {
        for strand in [Strand::Plus, Strand::Minus] {
            let exons = match strand {
                Strand::Plus => vec![
                    Exon::with_genomic(1, 1, 100, 1000, 1099),
                    Exon::with_genomic(2, 101, 101, 2000, 2000),
                    Exon::with_genomic(3, 102, 201, 3000, 3099),
                ],
                Strand::Minus => vec![
                    Exon::with_genomic(1, 1, 100, 3000, 3099),
                    Exon::with_genomic(2, 101, 101, 2000, 2000),
                    Exon::with_genomic(3, 102, 201, 1000, 1099),
                ],
                _ => unreachable!(),
            };
            let tx = Transcript {
                strand,
                exons,
                ..Default::default()
            };
            assert_eq!(tx.find_intron_at_tx_boundary(101, 1).unwrap().number, 2);
            assert_eq!(tx.find_intron_at_tx_boundary(101, -1).unwrap().number, 1);
            let (after, before) = if strand == Strand::Plus {
                (2001, 1999)
            } else {
                (1999, 2001)
            };
            assert_eq!(tx.intronic_to_genomic(101, 1), Some(after));
            assert_eq!(tx.intronic_to_genomic(101, -1), Some(before));
        }
    }

    #[test]
    fn intronic_projection_tracks_edits_to_cached_geometry() {
        let mut tx = Transcript {
            cds_start: Some(1),
            cds_end: Some(5),
            exons: vec![
                Exon::with_genomic(1, 1, 100, 1000, 1099),
                Exon::with_genomic(2, 101, 200, 2000, 2099),
            ],
            ..Default::default()
        };
        assert_eq!(tx.intronic_to_genomic(100, 1), Some(1100));
        tx.exons[0] = Exon::with_genomic(1, 1, 102, 1000, 1101);
        tx.exons[1] = Exon::with_genomic(2, 103, 202, 2000, 2099);
        assert_eq!(tx.intronic_to_genomic(102, 1), Some(1102));
        let (_, position) = tx.find_intron_at_genomic(1102).unwrap();
        assert_eq!(position.tx_boundary_pos, 102);
        assert_eq!(position.offset, 1);
        let mut utr_position = crate::hgvs::location::CdsPos::utr3(97);
        utr_position.offset = Some(1);
        assert_eq!(
            crate::convert::mapper::CoordinateMapper::new(&tx)
                .fold_non_intronic_utr_offset(&utr_position),
            None
        );

        tx.exons.reverse();
        assert_eq!(tx.intronic_to_genomic(102, 1), Some(1102));
        tx.strand = Strand::Minus;
        tx.exons = vec![
            Exon::with_genomic(1, 1, 102, 2000, 2101),
            Exon::with_genomic(2, 103, 202, 1000, 1099),
        ];
        assert_eq!(tx.intronic_to_genomic(102, 1), Some(1999));
        assert_eq!(tx.intronic_to_genomic(103, -1), Some(1100));
        tx.exons.push(Exon::with_genomic(3, 203, 302, 300, 399));
        assert_eq!(tx.intronic_to_genomic(202, 1), Some(999));
    }

    /// A minus-strand transcript whose terminal-exon boundaries we can extend
    /// past for the beyond-terminus tests below.
    ///
    /// exon 1 (tx 1..5) sits at the higher genomic locus (the 5' end on the
    /// minus strand); exon 2 (tx 6..10) sits at the lower genomic locus (the 3'
    /// end). So tx 1 maps to g 204 and tx 10 maps to g 100.
    fn make_minus_test_transcript() -> Transcript {
        Transcript {
            id: "NM_MINUS.1".to_string(),
            strand: Strand::Minus,
            cds_start: Some(2),
            cds_end: Some(9),
            exons: vec![
                Exon::with_genomic(1, 1, 5, 200, 204),
                Exon::with_genomic(2, 6, 10, 100, 104),
            ],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(100),
            genomic_end: Some(204),
            ..Default::default()
        }
    }

    /// A positive offset anchored at the last transcript base (3' terminal exon
    /// end) has no downstream intron — it extends linearly past the transcript
    /// 3' terminus into the contiguous genome. On the plus strand the genomic
    /// coordinate increases. Regression for #760 (`c.*N+offset` past the 3' end).
    #[test]
    fn intronic_to_genomic_extends_past_three_prime_terminus_plus_strand() {
        let tx = make_test_transcript_with_genomic();
        // exon 3 (the 3' terminal exon) ends at tx 20 / g 50190505.
        // tx 20 + 3 bases downstream = g 50190505 + 3.
        assert_eq!(tx.intronic_to_genomic(20, 3), Some(50190508));
    }

    /// A negative offset anchored at the first transcript base (5' terminal exon
    /// start) extends linearly past the transcript 5' terminus. On the plus
    /// strand the genomic coordinate decreases.
    #[test]
    fn intronic_to_genomic_extends_before_five_prime_terminus_plus_strand() {
        let tx = make_test_transcript_with_genomic();
        // exon 1 (the 5' terminal exon) starts at tx 1 / g 50189542.
        // tx 1 - 3 bases upstream = g 50189542 - 3.
        assert_eq!(tx.intronic_to_genomic(1, -3), Some(50189539));
    }

    /// Beyond-terminus extension on the minus strand: 3' downstream of the last
    /// transcript base walks to *lower* genomic coordinates; 5' upstream of the
    /// first base walks to *higher* ones.
    #[test]
    fn intronic_to_genomic_extends_past_termini_minus_strand() {
        let tx = make_minus_test_transcript();
        // 3' terminus: tx 10 maps to g 100 (exon 2 genomic_start); +3 downstream
        // on the minus strand decreases the genomic coordinate.
        assert_eq!(tx.intronic_to_genomic(10, 3), Some(97));
        // 5' terminus: tx 1 maps to g 204 (exon 1 genomic_end); -3 upstream on
        // the minus strand increases the genomic coordinate.
        assert_eq!(tx.intronic_to_genomic(1, -3), Some(207));
    }

    /// A boundary that is neither an intron edge nor a transcript terminus must
    /// still decline — the beyond-terminus fallback must not paper over a
    /// genuinely unmappable interior offset.
    #[test]
    fn intronic_to_genomic_declines_unanchored_interior_offset() {
        let tx = make_test_transcript_with_genomic();
        // tx 12 is interior to exon 2 (tx 8..14), not an exon boundary.
        assert_eq!(tx.intronic_to_genomic(12, 3), None);
    }

    /// A two-exon plus-strand transcript with a genuine *interior* intron, so
    /// the intron arms of [`Transcript::intronic_to_genomic`] are exercised
    /// rather than the beyond-terminus fallback. The geometry matches the
    /// fixture in `tests/python/test_numeric_entry_point_validation.py`, so the
    /// numbers here and the ones measured across FFI are the same numbers:
    ///
    /// ```text
    ///   exon 1: tx   1..100, genomic 1001..1100
    ///   intron:               genomic 1101..2000   (900 bases)
    ///   exon 2: tx 101..200, genomic 2001..2100
    /// ```
    fn make_interior_intron_transcript() -> Transcript {
        Transcript {
            id: "NM_TEST.1".to_string(),
            strand: Strand::Plus,
            cds_start: Some(11),
            cds_end: Some(190),
            exons: vec![
                Exon::with_genomic(1, 1, 100, 1001, 1100),
                Exon::with_genomic(2, 101, 200, 2001, 2100),
            ],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1001),
            genomic_end: Some(2100),
            ..Default::default()
        }
    }

    /// #1765: the hazard is the offset's **magnitude**, not whether it happens
    /// to equal an unknown-offset sentinel.
    ///
    /// The arms used to be unchecked mixed-width arithmetic, so `i64::MIN + 1`
    /// — one step away from the sentinel a boundary guard refuses by identity —
    /// still reached `g_end - (-offset) as u64 + 1` and aborted with "attempt
    /// to subtract with overflow" under `debug_assertions`, wrapping silently
    /// in a `--release` wheel. Measured across FFI in #1765 as
    /// `pyo3_runtime.PanicException`.
    #[test]
    fn intronic_to_genomic_declines_an_offset_whose_arithmetic_would_overflow() {
        let tx = make_interior_intron_transcript();

        // Controls: an ordinary measured distance still resolves, from either
        // side of the intron.
        assert_eq!(tx.intronic_to_genomic(100, 5), Some(1105));
        assert_eq!(tx.intronic_to_genomic(101, -5), Some(1996));

        // `i64::MIN` has no positive twin, so negating it overflows before the
        // cast; `i64::MIN + 1` negates fine and then underflows the subtract.
        assert_eq!(tx.intronic_to_genomic(100, i64::MIN), None);
        assert_eq!(tx.intronic_to_genomic(100, i64::MIN + 1), None);
        assert_eq!(tx.intronic_to_genomic(101, i64::MIN + 1), None);
    }

    /// The other half of #1765, and the half that never panicked: an offset
    /// larger than the intron it is measured into names no intronic base, so it
    /// must name no genomic coordinate either.
    ///
    /// `i64::MAX - 1` needed no overflow to do damage — `u64` has room for it,
    /// so the old code returned `9223372036854776906`, a coordinate-shaped
    /// number ~9.2e18 bases outside a 900-base intron. In a `--release` wheel
    /// that is what the caller gets, with no error and no marker.
    #[test]
    fn intronic_to_genomic_declines_an_offset_that_leaves_its_own_intron() {
        let tx = make_interior_intron_transcript();

        // The intron spans g 1101..2000, so 900 is the largest offset either
        // arm can honour and 901 is one past it.
        assert_eq!(tx.intronic_to_genomic(100, 900), Some(2000));
        assert_eq!(tx.intronic_to_genomic(100, 901), None);
        assert_eq!(tx.intronic_to_genomic(101, -900), Some(1101));
        assert_eq!(tx.intronic_to_genomic(101, -901), None);

        assert_eq!(tx.intronic_to_genomic(100, i64::MAX - 1), None);
        assert_eq!(tx.intronic_to_genomic(100, i64::MAX), None);
    }

    /// The same two properties on the minus strand, where the arms walk the
    /// other way: `intronic_to_genomic(5, +n)` counts *down* from the intron's
    /// high edge and `(6, -n)` counts *up* from its low edge.
    #[test]
    fn intronic_to_genomic_bounds_the_offset_on_the_minus_strand_too() {
        let tx = make_minus_test_transcript();

        // exon 1 is g 200..204 and exon 2 is g 100..104, so the intron spans
        // g 105..199 — 95 bases.
        assert_eq!(tx.intronic_to_genomic(5, 1), Some(199));
        assert_eq!(tx.intronic_to_genomic(5, 95), Some(105));
        assert_eq!(tx.intronic_to_genomic(5, 96), None);
        assert_eq!(tx.intronic_to_genomic(6, -1), Some(105));
        assert_eq!(tx.intronic_to_genomic(6, -95), Some(199));
        assert_eq!(tx.intronic_to_genomic(6, -96), None);

        assert_eq!(tx.intronic_to_genomic(5, i64::MAX), None);
        assert_eq!(tx.intronic_to_genomic(5, i64::MAX - 1), None);
        assert_eq!(tx.intronic_to_genomic(6, i64::MIN), None);
        assert_eq!(tx.intronic_to_genomic(6, i64::MIN + 1), None);
    }
}
