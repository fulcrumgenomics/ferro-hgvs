//! Coordinate mapping between c. and g. coordinates.
//!
//! This module provides functions to convert between CDS (c.) and genomic (g.)
//! coordinates using cdot transcript alignments.

use crate::data::cdot::{CdotMapper, CdotTranscript, CdsPosition};
use crate::error::FerroError;
use crate::hgvs::interval::{CdsInterval, GenomeInterval};
use crate::hgvs::location::{CdsPos, GenomePos};
use crate::reference::Strand;

/// Result of a coordinate mapping operation.
#[derive(Debug, Clone)]
pub struct MappingResult<T> {
    /// The mapped variant.
    pub variant: T,
    /// Information about the mapping.
    pub info: MappingInfo,
}

/// Information about a mapping operation.
#[derive(Debug, Clone, Default)]
pub struct MappingInfo {
    /// The transcript used for mapping.
    ///
    /// Every [`CoordinateMapper`] method that returns a [`MappingResult`]
    /// populates this on success, in both directions, with the accession the
    /// caller asked the mapping to be performed against. (`new`, `cdot` and
    /// `find_overlapping_transcripts` return no `MappingInfo` at all.)
    ///
    /// It stays `Option` for backwards compatibility of a `pub` field, not
    /// because of the [`Default`] derive above — `String` implements
    /// [`Default`], so the derive would be satisfied either way. A `None`
    /// therefore means the value was default-constructed rather than produced
    /// by a successful mapping (#1895).
    pub transcript_id: Option<String>,
    /// Exon number(s) involved.
    pub exon_numbers: Vec<u32>,
    /// Whether the variant is in an exonic CDS base. `false` for an intronic
    /// position, even one whose flanking exons are coding; read
    /// [`Self::is_intronic`] for that.
    pub in_cds: bool,
    /// Whether the variant is in the 5' UTR. From
    /// [`CoordinateMapper::genome_to_cds`] this includes an intron whose
    /// anchoring exon base is in the 5' UTR;
    /// [`CoordinateMapper::cds_to_genome`] does not set it for intronic
    /// positions.
    pub in_5utr: bool,
    /// Whether the variant is in the 3' UTR. From
    /// [`CoordinateMapper::genome_to_cds`] this includes an intron whose
    /// anchoring exon base is in the 3' UTR;
    /// [`CoordinateMapper::cds_to_genome`] does not set it for intronic
    /// positions.
    pub in_3utr: bool,
    /// Whether the variant is intronic.
    pub is_intronic: bool,
    /// Distance to nearest splice site (if intronic).
    pub splice_distance: Option<i64>,
}

/// Coordinate mapper for c. ↔ g. conversions.
#[derive(Debug, Clone)]
pub struct CoordinateMapper {
    cdot: std::sync::Arc<CdotMapper>,
}

impl CoordinateMapper {
    /// Create a new coordinate mapper from a cdot mapper.
    pub fn new(cdot: CdotMapper) -> Self {
        Self::from_shared(std::sync::Arc::new(cdot))
    }

    /// Create a coordinate mapper sharing the full immutable cdot corpus and policies.
    pub(crate) fn from_shared(cdot: std::sync::Arc<CdotMapper>) -> Self {
        Self { cdot }
    }

    /// Get the underlying cdot mapper.
    pub fn cdot(&self) -> &CdotMapper {
        &self.cdot
    }

    /// Convert a CDS position to a genomic position using the cdot mapper's
    /// primary build.
    ///
    /// # Arguments
    ///
    /// * `transcript_id` - The transcript accession (e.g., "NM_000088.3")
    /// * `cds_pos` - The CDS position to convert
    ///
    /// # Returns
    ///
    /// The genomic position and mapping information.
    pub fn cds_to_genome(
        &self,
        transcript_id: &str,
        cds_pos: &CdsPos,
    ) -> Result<MappingResult<GenomePos>, FerroError> {
        self.cds_to_genome_on_build(transcript_id, cds_pos, None)
    }

    /// Build-aware [`cds_to_genome`](Self::cds_to_genome): when `build` is
    /// `Some`, the transcript is resolved via
    /// [`CdotMapper::get_transcript_on_build`] so a multi-build cdot load
    /// returns the alignment for the requested build (rather than silently
    /// using the primary build's view). Used by the projector to honor an
    /// input variant's NG/NC parent (issue #389).
    ///
    /// When `build` is `None`, this is equivalent to
    /// [`cds_to_genome`](Self::cds_to_genome) — exposed so call sites that
    /// computed an `Option<&str>` build hint once can pass it through
    /// without branching on `None`.
    pub fn cds_to_genome_on_build(
        &self,
        transcript_id: &str,
        cds_pos: &CdsPos,
        build: Option<&str>,
    ) -> Result<MappingResult<GenomePos>, FerroError> {
        let tx = match build {
            Some(b) => self.cdot.get_transcript_on_build(transcript_id, b),
            None => self.cdot.get_transcript(transcript_id),
        }
        .ok_or_else(|| FerroError::ReferenceNotFound {
            id: transcript_id.to_string(),
        })?;

        let (genome_pos, info) = self.cds_pos_to_genome_pos(tx, cds_pos, transcript_id)?;

        Ok(MappingResult {
            variant: genome_pos,
            info,
        })
    }

    /// Convert a CDS interval to a genomic interval.
    pub fn cds_interval_to_genome(
        &self,
        transcript_id: &str,
        interval: &CdsInterval,
    ) -> Result<MappingResult<GenomeInterval>, FerroError> {
        let tx = self.cdot.get_transcript(transcript_id).ok_or_else(|| {
            FerroError::ReferenceNotFound {
                id: transcript_id.to_string(),
            }
        })?;

        // Extract positions from UncertainBoundary
        let start_cds = interval
            .start
            .inner()
            .ok_or_else(|| FerroError::InvalidCoordinates {
                msg: "CDS interval start position is unknown or a range boundary".to_string(),
            })?;
        let end_cds = interval
            .end
            .inner()
            .ok_or_else(|| FerroError::InvalidCoordinates {
                msg: "CDS interval end position is unknown or a range boundary".to_string(),
            })?;

        let (start_genome, start_info) =
            self.cds_pos_to_genome_pos(tx, start_cds, transcript_id)?;
        let (end_genome, end_info) = self.cds_pos_to_genome_pos(tx, end_cds, transcript_id)?;

        // On minus strand, start and end are swapped
        let (start, end) = match tx.strand {
            Strand::Plus => (start_genome, end_genome),
            Strand::Minus => (end_genome, start_genome),
            Strand::Unknown => {
                return Err(FerroError::ConversionError {
                    msg: "strand unknown for transcript".into(),
                })
            }
        };

        let mut info = start_info;
        info.exon_numbers.extend(end_info.exon_numbers);
        info.exon_numbers.sort();
        info.exon_numbers.dedup();

        Ok(MappingResult {
            variant: GenomeInterval::new(start, end),
            info,
        })
    }

    /// Convert a genomic position to a CDS position using the cdot mapper's
    /// primary build.
    ///
    /// # Arguments
    ///
    /// * `transcript_id` - The transcript accession (e.g., "NM_000088.3")
    /// * `genome_pos` - The genomic position to convert
    ///
    /// # Returns
    ///
    /// The CDS position and mapping information.
    ///
    /// # Errors
    ///
    /// [`FerroError::InvalidCoordinates`] when `genome_pos` lies before the
    /// transcript's first exon or after its last: that is flanking sequence,
    /// which a transcript cannot describe (#2332). A position between two exons
    /// is intronic and maps to an offset position.
    pub fn genome_to_cds(
        &self,
        transcript_id: &str,
        genome_pos: &GenomePos,
    ) -> Result<MappingResult<CdsPos>, FerroError> {
        self.genome_to_cds_on_build(transcript_id, genome_pos, None)
    }

    /// Build-aware [`genome_to_cds`](Self::genome_to_cds): when `build` is
    /// `Some`, the transcript is resolved via
    /// [`CdotMapper::get_transcript_on_build`] so a multi-build cdot load
    /// returns the alignment for the requested build. Used by the
    /// projector to honor a g. input's chromosome version (issue #389).
    ///
    /// When `build` is `None`, this is equivalent to
    /// [`genome_to_cds`](Self::genome_to_cds) — exposed so call sites that
    /// computed an `Option<&str>` build hint once can pass it through
    /// without branching on `None`.
    ///
    /// # Errors
    ///
    /// As [`genome_to_cds`](Self::genome_to_cds), against the span of the
    /// requested build's alignment.
    pub fn genome_to_cds_on_build(
        &self,
        transcript_id: &str,
        genome_pos: &GenomePos,
        build: Option<&str>,
    ) -> Result<MappingResult<CdsPos>, FerroError> {
        let tx = match build {
            Some(b) => self.cdot.get_transcript_on_build(transcript_id, b),
            None => self.cdot.get_transcript(transcript_id),
        }
        .ok_or_else(|| FerroError::ReferenceNotFound {
            id: transcript_id.to_string(),
        })?;

        self.genome_to_cds_for_transcript(transcript_id, tx, genome_pos)
    }

    /// [`genome_to_cds`](Self::genome_to_cds) against a transcript record the
    /// caller already holds, rather than one looked up by accession.
    ///
    /// [`CdotMapper::transcripts_at_position`] answers a secondary-build contig
    /// with that build's record, which `get_transcript` (primary build only)
    /// would not return. Mapping such a hit by accession numbers the position
    /// against the wrong build's exons, so a caller holding the record passes
    /// it here instead.
    pub(crate) fn genome_to_cds_for_transcript(
        &self,
        transcript_id: &str,
        tx: &CdotTranscript,
        genome_pos: &GenomePos,
    ) -> Result<MappingResult<CdsPos>, FerroError> {
        let (cds_pos, info) = self.genome_pos_to_cds_pos(tx, genome_pos, transcript_id)?;

        Ok(MappingResult {
            variant: cds_pos,
            info,
        })
    }

    /// Convert a genomic interval to a CDS interval.
    ///
    /// # Errors
    ///
    /// As [`genome_to_cds`](Self::genome_to_cds), for either end: an interval
    /// with an end outside the transcript's span is refused with
    /// [`FerroError::InvalidCoordinates`].
    pub fn genome_interval_to_cds(
        &self,
        transcript_id: &str,
        interval: &GenomeInterval,
    ) -> Result<MappingResult<CdsInterval>, FerroError> {
        let tx = self.cdot.get_transcript(transcript_id).ok_or_else(|| {
            FerroError::ReferenceNotFound {
                id: transcript_id.to_string(),
            }
        })?;

        // Extract positions from UncertainBoundary
        let interval_start =
            interval
                .start
                .inner()
                .ok_or_else(|| FerroError::InvalidCoordinates {
                    msg: "Genomic interval start position is unknown or a range boundary"
                        .to_string(),
                })?;
        let interval_end = interval
            .end
            .inner()
            .ok_or_else(|| FerroError::InvalidCoordinates {
                msg: "Genomic interval end position is unknown or a range boundary".to_string(),
            })?;

        // On minus strand, start and end are swapped relative to transcript
        let (start, end) = match tx.strand {
            Strand::Plus => (interval_start, interval_end),
            Strand::Minus => (interval_end, interval_start),
            Strand::Unknown => {
                return Err(FerroError::ConversionError {
                    msg: "strand unknown for transcript".into(),
                })
            }
        };

        let (start_cds, start_info) = self.genome_pos_to_cds_pos(tx, start, transcript_id)?;
        let (end_cds, end_info) = self.genome_pos_to_cds_pos(tx, end, transcript_id)?;

        let mut info = start_info;
        info.exon_numbers.extend(end_info.exon_numbers);
        info.exon_numbers.sort();
        info.exon_numbers.dedup();

        Ok(MappingResult {
            variant: CdsInterval::new(start_cds, end_cds),
            info,
        })
    }

    /// Find all transcripts overlapping a genomic position.
    pub fn find_overlapping_transcripts(
        &self,
        contig: &str,
        pos: u64,
    ) -> Vec<(&str, &CdotTranscript)> {
        self.cdot.transcripts_at_position(contig, pos)
    }

    /// Internal: Convert CDS position to genome position.
    fn cds_pos_to_genome_pos(
        &self,
        tx: &CdotTranscript,
        cds_pos: &CdsPos,
        transcript_id: &str,
    ) -> Result<(GenomePos, MappingInfo), FerroError> {
        Self::reject_inverted_cds(tx, transcript_id)?;

        let mut info = MappingInfo {
            transcript_id: Some(transcript_id.to_string()),
            ..Default::default()
        };

        // Resolve the transcript-coordinate base position, honoring the `utr3`
        // flag on the input. cdot's `cds_to_tx` only accepts an integer and
        // treats every `cds_pos > 0` as a CDS-interior position, which silently
        // maps `c.*N` to `c.N`. For 3'UTR positions we instead compute the tx
        // coord directly from cds_end (cdot's cds_end is 0-based exclusive, so
        // `c.*1` lives at `cds_end`).
        let cds_to_tx_aware = |base: i64| -> Result<u64, FerroError> {
            if cds_pos.utr3 {
                let cds_end = tx.cds_end.ok_or_else(|| FerroError::InvalidCoordinates {
                    msg: format!(
                        "transcript {transcript_id} has no cds_end; cannot resolve c.*{base}"
                    ),
                })?;
                if base < 1 {
                    return Err(FerroError::InvalidCoordinates {
                        msg: format!("Invalid 3' UTR position c.*{base}: must be >= 1"),
                    });
                }
                Ok(cds_end + (base as u64) - 1)
            } else {
                tx.cds_to_tx(base)
                    .ok_or_else(|| FerroError::InvalidCoordinates {
                        msg: format!("Invalid CDS position: {base}"),
                    })
            }
        };

        // Handle intronic positions
        if let Some(offset) = cds_pos.offset {
            // #1087: `c.N-?` / `c.N+?` are parsed as sentinel offsets
            // (`i64::MIN` / `i64::MAX`), not measured distances — the spec
            // reads them as an unknown position 5'/3' of `c.N`, unbounded in
            // that direction (recommendations/DNA/deletion.md), so there is no
            // genomic coordinate to compute. Decline before any arithmetic:
            // even a representable sum would mistake an unknown distance for a
            // measured one. This is the chokepoint all three projector entry
            // points funnel through. `UnsupportedProjection`
            // is deliberate — `cli::project::engine_error_is_unavailable`
            // renders only that set as a clean `unavailable` decline at exit 0.
            if cds_pos.has_unknown_offset() {
                let sign = if offset == crate::hgvs::parser::position::OFFSET_UNKNOWN_NEGATIVE {
                    '-'
                } else {
                    '+'
                };
                // 3'UTR bases render as `*N` in c. coordinates; keep the marker so
                // the diagnostic names the actual position (`c.*100-?`, not `c.100-?`).
                let star = if cds_pos.utr3 { "*" } else { "" };
                return Err(FerroError::UnsupportedProjection {
                    reason: format!(
                        "cannot resolve unknown intronic offset (`{sign}?`) at c.{star}{}",
                        cds_pos.base
                    ),
                });
            }

            // First convert the base position to genomic
            let tx_pos = cds_to_tx_aware(cds_pos.base)?;

            // Find the exon containing this position
            let exon = tx.exon_for_tx_pos(tx_pos);
            let base_genome =
                tx.tx_to_genome(tx_pos)
                    .ok_or_else(|| FerroError::InvalidCoordinates {
                        msg: format!("Cannot map tx position {} to genome", tx_pos),
                    })?;

            // Offsets are signed distances but genomic positions are unsigned.
            // Keep the magnitude unsigned so even anchors above i64::MAX remain valid.
            let distance = offset.unsigned_abs();
            let genome_pos = match (tx.strand, offset >= 0) {
                (Strand::Plus, true) | (Strand::Minus, false) => base_genome.checked_add(distance),
                (Strand::Plus, false) | (Strand::Minus, true) => base_genome.checked_sub(distance),
                (Strand::Unknown, _) => {
                    return Err(FerroError::ConversionError {
                        msg: "strand unknown for transcript".into(),
                    })
                }
            }
            .filter(|&position| position > 0)
            .ok_or_else(|| FerroError::InvalidCoordinates {
                msg: format!(
                    "intronic offset {offset} at genomic anchor {base_genome} is out of range for {transcript_id}"
                ),
            })?;

            info.is_intronic = true;
            info.splice_distance = Some(offset);
            if let Some(e) = exon {
                info.exon_numbers.push(e.number);
            }

            return Ok((GenomePos::new(genome_pos), info));
        }

        // #851: a 5'UTR position upstream of the modeled transcript start —
        // `cds_to_tx` underflows (offset > cds_start). The NG_/LRG_ parent
        // supplies the contiguous 5' flank (refseq.md:46), so extend linearly
        // from transcript base 0 into the flank in the transcript's NC_ frame;
        // the projector's affine step re-anchors into the parent. Non-intronic
        // 5'UTR only (offset is already None here; the intronic block returned
        // above). The extended NC_ coordinate is treated exactly as cds_to_tx +
        // tx_to_genome would treat an in-range 5'UTR base, so the re-anchor is
        // direction-agnostic.
        if !cds_pos.utr3 && cds_pos.base < 0 {
            if let Some(cds_start) = tx.cds_start {
                // `cds_pos.base < 0` here, so the negation is positive — except
                // for `i64::MIN`, where it overflows. Guard with checked_neg.
                let offset =
                    cds_pos
                        .base
                        .checked_neg()
                        .ok_or_else(|| FerroError::InvalidCoordinates {
                            msg: format!("5' UTR position c.{} is out of range", cds_pos.base),
                        })? as u64;
                if offset > cds_start {
                    let under = offset - cds_start;
                    // Anchor the flank at transcript base 0. Guard the anchor
                    // against a transcript-only CIGAR insertion (mirrors the
                    // non-intronic gap guard below): `tx_to_genome` derives the
                    // genome coordinate via plain offset arithmetic that ignores
                    // the CIGAR, so an anchor inside such a gap would fabricate a
                    // wrong flank coordinate.
                    let anchor_tx_pos: u64 = 0;
                    if let Some(exon) = tx.exon_for_tx_pos(anchor_tx_pos) {
                        let exon_idx = (exon.number as usize).saturating_sub(1);
                        if let Some(gap) = tx.cigar_insertion_gap_at_tx_pos(exon_idx, anchor_tx_pos)
                        {
                            return Err(FerroError::AlignmentGap {
                                msg: format!(
                                    "transcript position {} falls in a transcript-genome alignment gap \
                                     (CIGAR insertion of {} bp) in exon {}",
                                    anchor_tx_pos, gap.length, exon.number
                                ),
                            });
                        }
                    }
                    let g0 = tx.tx_to_genome(anchor_tx_pos).ok_or_else(|| {
                        FerroError::InvalidCoordinates {
                            msg: format!(
                                "cannot anchor 5' flank for {transcript_id} at transcript base 0"
                            ),
                        }
                    })?;
                    let genome_pos =
                        match tx.strand {
                            Strand::Minus => g0.checked_add(under).ok_or_else(|| {
                                FerroError::InvalidCoordinates {
                                    msg: format!(
                                        "5' flank extension overflows genome for c.{}",
                                        cds_pos.base
                                    ),
                                }
                            })?,
                            Strand::Plus => g0.checked_sub(under).ok_or_else(|| {
                                FerroError::InvalidCoordinates {
                                    msg: format!(
                                        "5' flank extension underflows genome for c.{}",
                                        cds_pos.base
                                    ),
                                }
                            })?,
                            Strand::Unknown => {
                                return Err(FerroError::ConversionError {
                                    msg: "strand unknown for transcript".into(),
                                })
                            }
                        };
                    // Flank base is upstream of transcript base 0, so it has no
                    // real exon; leave `info.exon_numbers` empty (no projection
                    // output for these rows depends on it).
                    info.in_5utr = true;
                    return Ok((GenomePos::new(genome_pos), info));
                }
            }
        }

        // Non-intronic position
        let tx_pos = cds_to_tx_aware(cds_pos.base)?;

        // Refuse transcript positions that fall strictly inside a
        // transcript-genome CIGAR insertion gap (a transcript base with no
        // genome counterpart). `tx_to_genome` derives the genome coordinate via
        // plain offset arithmetic that ignores the CIGAR, so without this check
        // such a position would map silently to a wrong genome coordinate.
        if let Some(exon) = tx.exon_for_tx_pos(tx_pos) {
            let exon_idx = (exon.number as usize).saturating_sub(1);
            if let Some(gap) = tx.cigar_insertion_gap_at_tx_pos(exon_idx, tx_pos) {
                return Err(FerroError::AlignmentGap {
                    msg: format!(
                        "transcript position {} falls in a transcript-genome alignment gap \
                         (CIGAR insertion of {} bp) in exon {}",
                        tx_pos, gap.length, exon.number
                    ),
                });
            }
        }

        let genome_pos = tx
            .tx_to_genome(tx_pos)
            .ok_or_else(|| FerroError::InvalidCoordinates {
                msg: format!("Cannot map tx position {} to genome", tx_pos),
            })?;

        // Determine region
        if let Some(cds_region) = tx.tx_to_cds(tx_pos) {
            match cds_region {
                CdsPosition::FivePrimeUtr(_) => info.in_5utr = true,
                CdsPosition::Cds(_) => info.in_cds = true,
                CdsPosition::ThreePrimeUtr(_) => info.in_3utr = true,
            }
        }

        if let Some(exon) = tx.exon_for_tx_pos(tx_pos) {
            info.exon_numbers.push(exon.number);
        }

        Ok((GenomePos::new(genome_pos), info))
    }

    /// Refuse a transcript whose CDS bounds are inverted (`cds_end < cds_start`)
    /// before any coordinate arithmetic runs, so **both** conversion directions
    /// — and every region arm within them — decline such a record rather than
    /// some declining and others computing a fabricated coordinate (#1894).
    ///
    /// On an inverted record the 5'UTR and 3'UTR halves overlap, so one
    /// transcript position carries two names and any answer picks one of them
    /// arbitrarily. `tx_to_cds` states no ordering precondition, so on such a
    /// record every arm is reachable — the intronic 3'UTR arm, which then
    /// computed a bare `cds_end - cds_start`, merely happened to underflow first
    /// (#1877), while the exonic arm returned a confidently-wrong `c.*N`. `merge.rs`'s `ordered_cds_bounds` refuses the same condition on
    /// the same ground; validating once here keeps this conversion from being
    /// one more place that resolves the ambiguity per-arm.
    ///
    /// Nothing on the load path rejects one — `RawCdotTranscript::from_genome_build`
    /// adopts `start_codon` / `stop_codon` verbatim — so this is the mapper's own
    /// gate. A record missing either bound is not inverted; it is left to the
    /// region logic, which already handles a `None` CDS.
    fn reject_inverted_cds(tx: &CdotTranscript, transcript_id: &str) -> Result<(), FerroError> {
        if let (Some(cds_start), Some(cds_end)) = (tx.cds_start, tx.cds_end) {
            if cds_end < cds_start {
                return Err(FerroError::InvalidCoordinates {
                    msg: format!(
                        "transcript {transcript_id} has inverted CDS bounds \
                         (cds_start {cds_start} > cds_end {cds_end}); its c. axis is \
                         incoherent, so no CDS-relative position can be resolved"
                    ),
                });
            }
        }
        Ok(())
    }

    /// Internal: Convert genome position to CDS position.
    fn genome_pos_to_cds_pos(
        &self,
        tx: &CdotTranscript,
        genome_pos: &GenomePos,
        transcript_id: &str,
    ) -> Result<(CdsPos, MappingInfo), FerroError> {
        Self::reject_inverted_cds(tx, transcript_id)?;

        // Populated on every success, matching `cds_pos_to_genome_pos` and the
        // field's own documentation (#1895).
        //
        // This used to be left `None` to avoid a `String::from` per call (~400
        // calls per SNP `project_all` on a chr17 fan-out), on the ground that no
        // in-tree consumer reads it. Two things retire that reasoning:
        //
        // - `MappingInfo` is `pub` and re-exported from `crate::data`, so "no
        //   in-tree consumer" is not the bar. An external consumer reading a
        //   documented `Option<String>` could not tell "this path does not
        //   populate it" from "no transcript could be determined" — and the
        //   sibling direction, `cds_pos_to_genome_pos`, allocates the same
        //   string unconditionally, so the contract was direction-dependent and
        //   said so nowhere.
        // - The saving is ~0.3% of the work it sits inside. Measured in a
        //   release build, interleaved A/B over a 400-transcript fan-out
        //   repeated 500 times: 36.5 ns/call without, 51.9 ns/call with
        //   (min-of-10) — so this line costs +15.4 ns. But the unit a fan-out
        //   actually repeats is a whole per-transcript projection, and
        //   `VariantProjector::project` costs 4,596 ns (min-of-5, spread 1.4%)
        //   on a 9-base mock transcript — a floor for a real one. +15.4 ns
        //   against >=4,596 ns is +0.33% of a fan-out, or better.
        let mut info = MappingInfo {
            transcript_id: Some(transcript_id.to_string()),
            ..Default::default()
        };

        // Check if position is in an exon. `locate_genome_pos` returns both
        // the exon and the converted tx position in a single scan; before
        // c12 we called `genome_to_tx` (one scan) and `exon_for_genome_pos`
        // (a second scan) separately.
        if let Some((tx_pos, exon)) = tx.locate_genome_pos(genome_pos.base) {
            info.exon_numbers.push(exon.number);

            // Refuse positions that fall strictly inside a transcript-genome
            // CIGAR deletion gap (a genome base with no transcript
            // counterpart). `locate_genome_pos` derives `tx_pos` via plain
            // offset arithmetic that ignores the CIGAR, so without this check
            // such a position would map silently to a wrong coordinate. The
            // exon number is 1-based, so the parallel `exons`/`exon_cigars`
            // index is `number - 1`.
            let exon_idx = (exon.number as usize).saturating_sub(1);
            if let Some(gap) = tx.cigar_deletion_gap_at_genome_pos(exon_idx, genome_pos.base) {
                return Err(FerroError::AlignmentGap {
                    msg: format!(
                        "genomic position {} falls in a transcript-genome alignment gap \
                         (CIGAR deletion of {} bp) in exon {}",
                        genome_pos.base, gap.length, exon.number
                    ),
                });
            }

            // Convert to CDS position. The region flags on `info` are derived
            // from the same `CdsPosition` that is translated into the returned
            // `CdsPos`, so they stay consistent.
            //
            // Translate the region directly rather than via the bounds-guarded
            // `cds_pos_from_tx_pos`: `locate_genome_pos` derives `tx_pos` from
            // CIGAR-unaware offset arithmetic, so a matched base after a CIGAR
            // deletion gets a `tx_pos` past the exon's transcript span. That is
            // not a real "off transcript" position (it is within the exon's
            // genome span and was gap-rejected above), and this low-level path
            // has always mapped it — the guard belongs to the projector, which
            // feeds the helper a CIGAR-corrected `tx_pos`.
            let cds_region =
                tx.tx_to_cds(tx_pos)
                    .ok_or_else(|| FerroError::InvalidCoordinates {
                        msg: format!("Cannot convert tx position {} to CDS", tx_pos),
                    })?;
            match cds_region {
                CdsPosition::FivePrimeUtr(_) => info.in_5utr = true,
                CdsPosition::Cds(_) => info.in_cds = true,
                CdsPosition::ThreePrimeUtr(_) => info.in_3utr = true,
            }
            let cds_pos = CdotTranscript::cds_pos_from_region(cds_region);
            Ok((cds_pos, info))
        } else {
            // Not exonic. Only a position *between* two exons is intronic. One
            // before the first exon or after the last is transcript flank, and
            // the nearest-exon search below would still number it as an intron
            // off the terminal exon and flag it `is_intronic` (#2332): NM_TEST.1
            // g.900 came back as `c.-50-100`, NM_MINUS.1 g.3200 as `c.-50-51`.
            // The spec does not allow describing such a position against the
            // transcript (background/numbering.md:43-44; refseq.md:46 puts the
            // 5' and 3' flanks outside it), and names this very shape as wrong:
            // "and not ... `LRG_199t1:c.-244-147T>C`" (consultation/
            // open-issues.md:249-251). So decline. The `convert` mapper's
            // `genomic_to_cds_intronic` declines the same input (as a
            // `ConversionError`; this function's out-of-range refusals are
            // `InvalidCoordinates`).
            //
            // This is the g. -> c. direction only. `cds_pos_to_genome_pos` still
            // extends a 5'UTR `c.` input past the modeled transcript start into
            // the flank (#851): that reads a `c.` someone wrote against an
            // NG_/LRG_ parent, which may number linearly into the flank
            // (open-issues.md:251 accepts `LRG_199t1:c.-391T>C`). Here ferro
            // would be the one writing the `c.`, against a bare transcript
            // model, so it does not invent a flank position.
            let exons = tx.get_exons();
            if let Some((span_start, span_end)) = tx.genome_span() {
                if genome_pos.base < span_start || genome_pos.base >= span_end {
                    return Err(FerroError::InvalidCoordinates {
                        msg: format!(
                            "genomic position {} is outside the span of {transcript_id} \
                             [{span_start}, {span_end}); a transcript cannot describe its \
                             flanking sequence",
                            genome_pos.base
                        ),
                    });
                }
            }

            // Position is intronic - find the nearest exon boundary
            let mut best_distance: Option<i64> = None;
            let mut best_exon: Option<usize> = None;
            let mut is_after_exon = false;

            for (i, exon) in exons.iter().enumerate() {
                // Distance to exon end (for positions after exon)
                if genome_pos.base >= exon.genome_end {
                    let dist = (genome_pos.base - exon.genome_end + 1) as i64;
                    if best_distance.is_none() || dist < best_distance.unwrap() {
                        best_distance = Some(dist);
                        best_exon = Some(i);
                        is_after_exon = true;
                    }
                }
                // Distance to exon start (for positions before exon)
                if genome_pos.base < exon.genome_start {
                    let dist = (exon.genome_start - genome_pos.base) as i64;
                    if best_distance.is_none() || dist < best_distance.unwrap() {
                        best_distance = Some(dist);
                        best_exon = Some(i);
                        is_after_exon = false;
                    }
                }
            }

            if let (Some(dist), Some(exon_idx)) = (best_distance, best_exon) {
                let exon = &exons[exon_idx];
                info.is_intronic = true;
                info.exon_numbers.push(exon.number);
                info.splice_distance = Some(dist);

                // Get the CDS position at the exon boundary. `is_after_exon` is
                // a *genomic* concept (true = the intronic position is on the
                // high-coordinate side of the exon). The transcript-nearest
                // exon base depends on strand: on the minus strand the
                // transcript runs opposite to the genome, so the
                // genomically-after side is the transcript-5' side (anchor
                // `tx_start`) and the genomically-before side is transcript-3'
                // (anchor `tx_end - 1`) — the reverse of the plus-strand
                // mapping. Without this, a minus-strand intron-flanked deletion
                // attaches each offset to the wrong CDS base, producing a
                // crossed/descending c. interval (#762). The offset sign below
                // is already strand-aware; this makes the base selection so too.
                let boundary_tx_pos = match tx.strand {
                    Strand::Minus => {
                        if is_after_exon {
                            exon.tx_start // genomically-after = transcript 5' side
                        } else {
                            exon.tx_end - 1 // genomically-before = transcript 3' side
                        }
                    }
                    // Plus (and Unknown, which errors at the offset match below).
                    _ => {
                        if is_after_exon {
                            exon.tx_end - 1 // Last position of exon
                        } else {
                            exon.tx_start // First position of exon
                        }
                    }
                };

                let cds_region = tx.tx_to_cds(boundary_tx_pos);

                // Calculate intronic offset based on strand
                let offset = match tx.strand {
                    Strand::Plus => {
                        if is_after_exon {
                            dist
                        } else {
                            -dist
                        }
                    }
                    Strand::Minus => {
                        if is_after_exon {
                            -dist
                        } else {
                            dist
                        }
                    }
                    Strand::Unknown => {
                        return Err(FerroError::ConversionError {
                            msg: "strand unknown for transcript".into(),
                        })
                    }
                };

                // Convert boundary position to CDS. The anchor is the exon base
                // at the boundary, so its CDS name is exactly what the exonic
                // path gives that base (`c.N`, `c.-N` or `c.*N`) with the signed
                // intron distance as the offset. Reusing the exonic translation
                // keeps the three regions from drifting apart: the 3'UTR arm used
                // to be hand-built separately and anchored on the last CDS base
                // instead of the exon edge (#2325).
                if let Some(cds_region) = cds_region {
                    match cds_region {
                        CdsPosition::FivePrimeUtr(_) => info.in_5utr = true,
                        CdsPosition::Cds(_) => info.in_cds = false, // In intron, not CDS
                        CdsPosition::ThreePrimeUtr(_) => info.in_3utr = true,
                    }
                    let mut cds_pos = CdotTranscript::cds_pos_from_region(cds_region);
                    cds_pos.offset = Some(offset);
                    Ok((cds_pos, info))
                } else {
                    Err(FerroError::InvalidCoordinates {
                        msg: format!(
                            "Cannot determine CDS position for intronic position {}",
                            genome_pos.base
                        ),
                    })
                }
            } else {
                Err(FerroError::InvalidCoordinates {
                    msg: format!(
                        "Genomic position {} is outside transcript range",
                        genome_pos.base
                    ),
                })
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::cdot::{CdotTranscript, CigarOp};

    fn create_test_mapper() -> CoordinateMapper {
        let mut cdot = CdotMapper::new();

        // Simple transcript with 3 exons
        let tx = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("TEST".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Plus,
            exons: vec![
                [1000, 1100, 0, 100],   // Exon 1: 100bp
                [2000, 2200, 100, 300], // Exon 2: 200bp
                [3000, 3150, 300, 450], // Exon 3: 150bp
            ],
            cds_start: Some(50), // CDS starts at tx pos 50
            cds_end: Some(400),  // CDS ends at tx pos 400
            gene_id: None,
            protein: None,
            exon_cigars: Vec::new(),
        };
        cdot.add_transcript("NM_TEST.1".to_string(), tx);

        // Minus strand transcript
        let tx_minus = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("MINUS".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Minus,
            exons: vec![
                [3000, 3150, 0, 150],   // Exon 1 (3' on genome)
                [2000, 2200, 150, 350], // Exon 2
                [1000, 1100, 350, 450], // Exon 3 (5' on genome)
            ],
            cds_start: Some(50),
            cds_end: Some(400),
            gene_id: None,
            protein: None,
            exon_cigars: Vec::new(),
        };
        cdot.add_transcript("NM_MINUS.1".to_string(), tx_minus);

        CoordinateMapper::new(cdot)
    }

    #[test]
    fn test_cds_to_genome_plus_strand() {
        let mapper = create_test_mapper();

        // c.1 (first CDS position) -> genome
        let result = mapper
            .cds_to_genome(
                "NM_TEST.1",
                &CdsPos {
                    base: 1,
                    offset: None,
                    utr3: false,
                    special: None,
                },
            )
            .unwrap();

        // c.1 is at tx pos 50, which is at genome pos 1050
        assert_eq!(result.variant.base, 1050);
        assert!(result.info.in_cds);
        assert!(!result.info.is_intronic);
    }

    #[test]
    fn test_cds_to_genome_second_exon() {
        let mapper = create_test_mapper();

        // c.51 (51bp into CDS, which is at tx pos 100, start of exon 2)
        let result = mapper
            .cds_to_genome(
                "NM_TEST.1",
                &CdsPos {
                    base: 51,
                    offset: None,
                    utr3: false,
                    special: None,
                },
            )
            .unwrap();

        // c.51 is at tx pos 100, which is at genome pos 2000
        assert_eq!(result.variant.base, 2000);
        assert!(result.info.in_cds);
    }

    #[test]
    fn test_cds_to_genome_5utr() {
        let mapper = create_test_mapper();

        // c.-10 (10bp into 5' UTR)
        let result = mapper
            .cds_to_genome(
                "NM_TEST.1",
                &CdsPos {
                    base: -10,
                    offset: None,
                    utr3: false,
                    special: None,
                },
            )
            .unwrap();

        // c.-10 is at tx pos 40, which is at genome pos 1040
        assert_eq!(result.variant.base, 1040);
        assert!(result.info.in_5utr);
    }

    #[test]
    fn test_genome_to_cds_exonic() {
        let mapper = create_test_mapper();

        // Genome pos 1050 -> c.1
        let result = mapper
            .genome_to_cds("NM_TEST.1", &GenomePos::new(1050))
            .unwrap();

        assert_eq!(result.variant.base, 1);
        assert!(result.variant.offset.is_none());
        assert!(result.info.in_cds);
    }

    /// `create_test_mapper` with `cds_end` moved into an earlier exon on the
    /// given transcript, so an intron lies inside the 3'UTR.
    fn utr3_intron_mapper(id: &str, cds_end: u64) -> CoordinateMapper {
        let mut mapper = create_test_mapper();
        let mut tx = mapper.cdot.get_transcript(id).unwrap().clone();
        tx.cds_end = Some(cds_end);
        std::sync::Arc::make_mut(&mut mapper.cdot).add_transcript(id.to_string(), tx);
        mapper
    }

    /// #2325: a 3'UTR intronic position is numbered from the flanking exon
    /// edge, `c.*N+M` after the upstream exon and `c.*N-M` before the
    /// downstream one, and maps back to the same genome position.
    #[test]
    fn test_genome_to_cds_intronic_3utr_round_trip() {
        for (id, cds_end, genome, base, offset) in [
            // Plus: exon 1 is tx [0, 100), exon 2 tx [100, 300) at genome 2000.
            ("NM_TEST.1", 80, 1100, 20, 1),
            ("NM_TEST.1", 80, 1999, 21, -1),
            // CDS ends exactly at the exon 1 edge: the downstream anchor is c.*1.
            ("NM_TEST.1", 100, 1999, 1, -1),
            // Minus: exon 1 is tx [0, 150) at genome 3000, exon 2 tx [150, 350)
            // at genome 2000.
            ("NM_MINUS.1", 140, 2999, 10, 1),
            ("NM_MINUS.1", 140, 2200, 11, -1),
            ("NM_MINUS.1", 150, 2200, 1, -1),
        ] {
            let row = format!("{id} cds_end {cds_end} genome {genome}");
            let mapper = utr3_intron_mapper(id, cds_end);
            let genome_pos = GenomePos::new(genome);
            let mapped = mapper
                .genome_to_cds(id, &genome_pos)
                .unwrap_or_else(|e| panic!("{row}: {e}"));
            let mut expected = CdsPos::utr3(base);
            expected.offset = Some(offset);
            assert_eq!(mapped.variant, expected, "{row}");
            assert!(mapped.info.is_intronic, "{row}: is_intronic");
            assert!(mapped.info.in_3utr, "{row}: in_3utr");
            assert!(
                !mapped.info.in_cds && !mapped.info.in_5utr,
                "{row}: only in_3utr"
            );
            assert_eq!(
                mapped.info.splice_distance,
                Some(offset.abs()),
                "{row}: splice_distance"
            );
            assert_eq!(
                mapper
                    .cds_to_genome(id, &mapped.variant)
                    .unwrap_or_else(|e| panic!("{row}: back to genome: {e}"))
                    .variant,
                genome_pos,
                "{row}: round trip"
            );
        }
    }

    /// #2325, interval entry point on the minus strand: both endpoints of an
    /// interval spanning a 3'UTR exon are anchored on their own exon edge and
    /// come out in transcript order.
    #[test]
    fn test_genome_interval_to_cds_intronic_3utr_minus() {
        // cds_end 140: exon 2 (genome [2000, 2200), tx [150, 350)) is all 3'UTR,
        // c.*11 at genome 2199 and c.*210 at genome 2000.
        let mapper = utr3_intron_mapper("NM_MINUS.1", 140);
        let interval = GenomeInterval::new(GenomePos::new(1995), GenomePos::new(2205));
        let mapped = mapper
            .genome_interval_to_cds("NM_MINUS.1", &interval)
            .unwrap();
        let mut start = CdsPos::utr3(11);
        start.offset = Some(-6);
        let mut end = CdsPos::utr3(210);
        end.offset = Some(5);
        assert_eq!(mapped.variant.start.inner(), Some(&start));
        assert_eq!(mapped.variant.end.inner(), Some(&end));
    }

    #[test]
    fn test_genome_to_cds_intronic() {
        let mapper = create_test_mapper();

        // Genome pos 1500 -> intronic (between exon 1 and 2)
        let result = mapper
            .genome_to_cds("NM_TEST.1", &GenomePos::new(1500))
            .unwrap();

        // Should be intronic
        assert!(result.info.is_intronic);
        assert!(result.variant.offset.is_some());
    }

    #[test]
    fn test_genome_to_cds_5utr() {
        let mapper = create_test_mapper();

        // Genome pos 1020 -> 5' UTR (tx pos 20, which is c.-30)
        let result = mapper
            .genome_to_cds("NM_TEST.1", &GenomePos::new(1020))
            .unwrap();

        assert!(result.info.in_5utr);
        assert!(result.variant.base < 0);
    }

    // Issue #762: on the minus strand the genomically-after side of an exon is
    // the transcript-5' side, so the intronic offset must anchor to `tx_start`
    // (not `tx_end`). NM_MINUS.1 exon 2 is genome [2000, 2200] = tx [150, 350]
    // (CDS c.101_300, since cds_start = tx 50). The bug anchored to the wrong
    // exon end, attaching the offset to the opposite CDS base.

    #[test]
    fn test_genome_to_cds_intronic_minus_after_exon_anchors_5prime() {
        let mapper = create_test_mapper();
        // Genome 2205: 6 bp above exon 2's genome-end (2200) = the transcript-5'
        // intron of exon 2. Nearest exonic base is tx 150 = c.101, so c.101-6.
        // The pre-#762 bug anchored to tx 349 (c.300) → c.300-6.
        let result = mapper
            .genome_to_cds("NM_MINUS.1", &GenomePos::new(2205))
            .unwrap();
        assert!(result.info.is_intronic);
        assert_eq!(
            result.variant.base, 101,
            "must anchor to exon 2's 5' CDS base"
        );
        assert_eq!(result.variant.offset, Some(-6));
    }

    #[test]
    fn test_genome_to_cds_intronic_minus_before_exon_anchors_3prime() {
        let mapper = create_test_mapper();
        // Genome 1995: 5 bp below exon 2's genome-start (2000) = the
        // transcript-3' intron of exon 2. Nearest exonic base is tx 349 = c.300,
        // so c.300+5. The pre-#762 bug anchored to tx 150 (c.101) → c.101+5.
        let result = mapper
            .genome_to_cds("NM_MINUS.1", &GenomePos::new(1995))
            .unwrap();
        assert!(result.info.is_intronic);
        assert_eq!(
            result.variant.base, 300,
            "must anchor to exon 2's 3' CDS base"
        );
        assert_eq!(result.variant.offset, Some(5));
    }

    // Issue #762 (user-visible symptom): a minus-strand deletion whose genomic
    // interval flanks exon 2 on both intronic sides must yield a non-descending
    // c. interval. Genome [1995, 2205] spans exon 2's transcript-3' intron
    // (1995 = c.300+5) and transcript-5' intron (2205 = c.101-6). On the minus
    // strand the genomic start/end swap, so the resulting CdsInterval is
    // start = c.101-6 .. end = c.300+5 — ascending (101 <= 300). The pre-#762
    // bug anchored each offset to the opposite CDS base, returning a
    // crossed/descending interval.
    #[test]
    fn test_genome_interval_to_cds_minus_intron_flanked_not_descending() {
        let mapper = create_test_mapper();
        let result = mapper
            .genome_interval_to_cds(
                "NM_MINUS.1",
                &GenomeInterval::new(GenomePos::new(1995), GenomePos::new(2205)),
            )
            .unwrap();

        let start = result
            .variant
            .start
            .inner()
            .expect("c. interval start must be a concrete position");
        let end = result
            .variant
            .end
            .inner()
            .expect("c. interval end must be a concrete position");

        assert_eq!(
            start.base, 101,
            "interval start anchors exon 2's 5' CDS base"
        );
        assert_eq!(start.offset, Some(-6));
        assert_eq!(end.base, 300, "interval end anchors exon 2's 3' CDS base");
        assert_eq!(end.offset, Some(5));
        assert!(
            start.base <= end.base,
            "c. interval must not be descending: start c.{}{:+} > end c.{}{:+}",
            start.base,
            start.offset.unwrap_or(0),
            end.base,
            end.offset.unwrap_or(0),
        );
    }

    /// Assert `result` is the out-of-span refusal from `genome_pos_to_cds_pos`
    /// against the half-open genomic `span` (as the message renders it),
    /// matched on the message so another `InvalidCoordinates` site cannot
    /// satisfy it and a wrongly computed span cannot either.
    fn assert_out_of_span<T: std::fmt::Debug>(
        result: Result<T, FerroError>,
        span: &str,
        row: &str,
    ) {
        match result {
            Err(FerroError::InvalidCoordinates { msg }) => {
                assert!(
                    msg.contains("outside the span of"),
                    "{row}: refused, but not by the out-of-span guard: {msg}"
                );
                assert!(msg.contains(span), "{row}: expected span {span} in: {msg}");
            }
            other => panic!("{row}: a flanking position must be refused, got {other:?}"),
        }
    }

    /// #2332: a genomic position before the first exon or after the last is
    /// transcript flank, not intron, and a transcript cannot describe it
    /// (background/numbering.md:44, refseq.md:46). Before the fix every row
    /// here came back as an intron offset off the terminal exon with
    /// `is_intronic = true`, e.g. NM_TEST.1 g.900 -> `c.-50-100` and
    /// NM_MINUS.1 g.3200 -> `c.-50-51`. Both strands, both ends, and the first
    /// base past each terminal edge (g.999 and g.3150), which pins the guard's
    /// outer boundary against an off-by-one.
    #[test]
    fn genome_to_cds_declines_positions_outside_the_transcript_span() {
        let mapper = create_test_mapper();
        // Both transcripts span genome [1000, 3150): g.1000 through g.3149.
        for tx in ["NM_TEST.1", "NM_MINUS.1"] {
            for g in [1, 900, 999, 3150, 3200, 1_000_000] {
                assert_out_of_span(
                    mapper.genome_to_cds(tx, &GenomePos::new(g)),
                    "[1000, 3150)",
                    &format!("{tx} g.{g}"),
                );
            }
        }
    }

    /// #2332 on a multi-build record: the span is the requested build's
    /// alignment, not the primary build's. The record loads at genome
    /// [10001, 10011) on GRCh37 and [20001, 20011) on GRCh38 (primary), so each
    /// build maps its own exon and refuses the other build's.
    #[test]
    fn genome_to_cds_on_build_checks_the_span_of_the_requested_build() {
        let json = r#"
        {
            "transcripts": {
                "NM_MB.1": {
                    "gene_name": "MB",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000001.10",
                            "strand": "+",
                            "exons": [[10000, 10010, 1, 0, 10, "M10"]]
                        },
                        "GRCh38": {
                            "contig": "NC_000001.11",
                            "strand": "+",
                            "exons": [[20000, 20010, 1, 0, 10, "M10"]]
                        }
                    },
                    "start_codon": 0,
                    "stop_codon": 10
                }
            }
        }
        "#;
        let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
        let mapper = CoordinateMapper::new(cdot);
        for (build, inside, outside, span) in [
            ("GRCh37", 10005, 20005, "[10001, 10011)"),
            ("GRCh38", 20005, 10005, "[20001, 20011)"),
        ] {
            let mapped = mapper
                .genome_to_cds_on_build("NM_MB.1", &GenomePos::new(inside), Some(build))
                .unwrap_or_else(|e| panic!("{build} g.{inside}: {e:?}"));
            assert_eq!(mapped.variant.to_string(), "5", "{build} g.{inside}");
            assert_out_of_span(
                mapper.genome_to_cds_on_build("NM_MB.1", &GenomePos::new(outside), Some(build)),
                span,
                &format!("{build} g.{outside}"),
            );
        }
    }

    /// #2332: an interval with either end in the flank is refused, on both
    /// strands, including one that covers the whole transcript.
    #[test]
    fn genome_interval_to_cds_declines_an_end_outside_the_transcript_span() {
        let mapper = create_test_mapper();
        for tx in ["NM_TEST.1", "NM_MINUS.1"] {
            for (start, end) in [(900, 1050), (3100, 3200), (900, 3200)] {
                let interval = GenomeInterval::new(GenomePos::new(start), GenomePos::new(end));
                assert_out_of_span(
                    mapper.genome_interval_to_cds(tx, &interval),
                    "[1000, 3150)",
                    &format!("{tx} g.{start}_{end}"),
                );
            }
        }
    }

    /// #2332 boundary: the outermost base of each terminal exon is inside the
    /// transcript and still maps, as an exonic UTR position, on both strands.
    /// The guard runs only on the non-exonic branch, so this catches a guard
    /// moved ahead of the exonic lookup; the g.999 / g.3150 rows above catch an
    /// off-by-one at the outer edge.
    #[test]
    fn genome_to_cds_maps_the_outermost_base_of_each_terminal_exon() {
        let mapper = create_test_mapper();
        for (tx, g, expected) in [
            ("NM_TEST.1", 1000, "-50"),
            ("NM_TEST.1", 3149, "*50"),
            ("NM_MINUS.1", 3149, "-50"),
            ("NM_MINUS.1", 1000, "*50"),
        ] {
            let row = format!("{tx} g.{g}");
            let result = mapper
                .genome_to_cds(tx, &GenomePos::new(g))
                .unwrap_or_else(|e| panic!("{row}: {e:?}"));
            assert_eq!(result.variant.to_string(), expected, "{row}");
            assert!(!result.info.is_intronic, "{row}: exonic, not intronic");
        }
    }

    /// #2332 discriminator: the out-of-span guard must not touch real introns.
    /// Each intron's first and last base on both strands keeps its intron-style
    /// position (values measured before the fix, unchanged by it). A wider fix
    /// that declined every non-exonic position fails here.
    #[test]
    fn genome_to_cds_still_numbers_positions_between_exons_as_intronic() {
        let mapper = create_test_mapper();
        for (tx, g, expected) in [
            ("NM_TEST.1", 1100, "50+1"),
            ("NM_TEST.1", 1999, "51-1"),
            ("NM_TEST.1", 2200, "250+1"),
            ("NM_TEST.1", 2999, "251-1"),
            ("NM_MINUS.1", 2999, "100+1"),
            ("NM_MINUS.1", 2200, "101-1"),
            ("NM_MINUS.1", 1999, "300+1"),
            ("NM_MINUS.1", 1100, "301-1"),
        ] {
            let row = format!("{tx} g.{g}");
            let result = mapper
                .genome_to_cds(tx, &GenomePos::new(g))
                .unwrap_or_else(|e| panic!("{row}: {e:?}"));
            assert_eq!(result.variant.to_string(), expected, "{row}");
            assert!(result.info.is_intronic, "{row}: is_intronic");
        }
    }

    fn cds(base: i64) -> CdsPos {
        CdsPos {
            base,
            offset: None,
            utr3: false,
            special: None,
        }
    }

    /// #1895: `MappingInfo::transcript_id` is `pub` on a re-exported struct and
    /// its doc comment promises the transcript the mapping used, so every
    /// [`CoordinateMapper`] success path must actually carry it.
    ///
    /// Before #1895 the g. -> c. direction (`genome_pos_to_cds_pos`) left it
    /// `None` while the c. -> g. direction populated it, so the contract was
    /// direction-dependent and undocumented — an external consumer could not
    /// tell "this path does not populate it" from "no transcript could be
    /// determined". Every row below whose method reaches `genome_pos_to_cds_pos`
    /// fails without that fix.
    ///
    /// Deliberately covers both directions, both strands, both the single-
    /// position and the interval entry points, and every exonic region kind
    /// (`CdsPosition::{Cds, FivePrimeUtr, ThreePrimeUtr}`) plus the intronic
    /// arm, because the field is set in one place per direction and a future
    /// refactor that splits either one would otherwise be free to drop it on a
    /// single arm.
    ///
    /// `create_test_mapper`'s transcripts put `cds_end` inside their last exon,
    /// so the intronic-3'UTR rows use a copy whose `cds_end` is moved into an
    /// earlier exon (`utr3_intron_mapper`), which puts an intron in the 3'UTR.
    #[test]
    fn every_mapping_success_reports_the_transcript_it_used() {
        let mapper = create_test_mapper();

        // (label, accession, the resulting MappingInfo)
        let observed: Vec<(&str, &str, MappingInfo)> = vec![
            (
                "cds_to_genome (CDS, plus)",
                "NM_TEST.1",
                mapper.cds_to_genome("NM_TEST.1", &cds(1)).unwrap().info,
            ),
            (
                "cds_to_genome_on_build (CDS, plus)",
                "NM_TEST.1",
                mapper
                    .cds_to_genome_on_build("NM_TEST.1", &cds(1), None)
                    .unwrap()
                    .info,
            ),
            (
                "cds_interval_to_genome (plus)",
                "NM_TEST.1",
                mapper
                    .cds_interval_to_genome("NM_TEST.1", &CdsInterval::new(cds(1), cds(51)))
                    .unwrap()
                    .info,
            ),
            (
                "genome_to_cds (exonic CDS, plus)",
                "NM_TEST.1",
                mapper
                    .genome_to_cds("NM_TEST.1", &GenomePos::new(1050))
                    .unwrap()
                    .info,
            ),
            (
                "genome_to_cds_on_build (exonic CDS, plus)",
                "NM_TEST.1",
                mapper
                    .genome_to_cds_on_build("NM_TEST.1", &GenomePos::new(1050), None)
                    .unwrap()
                    .info,
            ),
            (
                "genome_to_cds (5'UTR, plus)",
                "NM_TEST.1",
                mapper
                    .genome_to_cds("NM_TEST.1", &GenomePos::new(1020))
                    .unwrap()
                    .info,
            ),
            (
                // Exon 3 is genome [3000, 3150] = tx [300, 450] and `cds_end`
                // is tx 400, so genome 3105 is tx 405 — six bases into the
                // 3'UTR (`c.*6`).
                "genome_to_cds (exonic 3'UTR, plus)",
                "NM_TEST.1",
                mapper
                    .genome_to_cds("NM_TEST.1", &GenomePos::new(3105))
                    .unwrap()
                    .info,
            ),
            (
                "genome_to_cds (intronic, plus)",
                "NM_TEST.1",
                mapper
                    .genome_to_cds("NM_TEST.1", &GenomePos::new(1500))
                    .unwrap()
                    .info,
            ),
            (
                "genome_to_cds (intronic, minus)",
                "NM_MINUS.1",
                mapper
                    .genome_to_cds("NM_MINUS.1", &GenomePos::new(2205))
                    .unwrap()
                    .info,
            ),
            (
                "genome_interval_to_cds (intron-flanked, minus)",
                "NM_MINUS.1",
                mapper
                    .genome_interval_to_cds(
                        "NM_MINUS.1",
                        &GenomeInterval::new(GenomePos::new(1995), GenomePos::new(2205)),
                    )
                    .unwrap()
                    .info,
            ),
            (
                "genome_to_cds (intronic 3'UTR, plus)",
                "NM_TEST.1",
                utr3_intron_mapper("NM_TEST.1", 80)
                    .genome_to_cds("NM_TEST.1", &GenomePos::new(1100))
                    .unwrap()
                    .info,
            ),
            (
                "genome_to_cds (intronic 3'UTR, minus)",
                "NM_MINUS.1",
                utr3_intron_mapper("NM_MINUS.1", 140)
                    .genome_to_cds("NM_MINUS.1", &GenomePos::new(2200))
                    .unwrap()
                    .info,
            ),
        ];

        for (label, accession, info) in &observed {
            assert_eq!(
                info.transcript_id.as_deref(),
                Some(*accession),
                "{label}: MappingInfo::transcript_id must name the transcript the mapping used",
            );
        }
    }

    /// Build a mapper with a single-exon transcript carrying a CIGAR
    /// `Deletion` (genome bases with no transcript counterpart). The exon
    /// spans genome `[1000, 1010)` (10 genome bases) and tx `[0, 6)` via
    /// `M3 D4 M3`: genome offsets 0..=2 and 7..=9 are matched, genome offsets
    /// 3..=6 (genome positions 1003..=1006) fall in the deletion gap.
    fn create_cigar_deletion_mapper(strand: Strand) -> CoordinateMapper {
        let mut cdot = CdotMapper::new();
        let tx = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("GAP".to_string()),
            contig: "NC_000001.11".to_string(),
            strand,
            exons: vec![[1000, 1010, 0, 6]],
            cds_start: Some(0),
            cds_end: Some(6),
            gene_id: None,
            protein: None,
            exon_cigars: vec![Some(vec![
                CigarOp::Match(3),
                CigarOp::Deletion(4),
                CigarOp::Match(3),
            ])],
        };
        cdot.add_transcript("NM_GAP.1".to_string(), tx);
        CoordinateMapper::new(cdot)
    }

    #[test]
    fn genome_to_cds_inside_cigar_deletion_errors_alignment_gap_plus() {
        let mapper = create_cigar_deletion_mapper(Strand::Plus);
        // Genome positions 1003..=1006 fall strictly inside the deletion gap.
        for g in 1003..=1006 {
            let err = mapper
                .genome_to_cds("NM_GAP.1", &GenomePos::new(g))
                .expect_err("expected AlignmentGap for position inside the CIGAR deletion");
            assert!(
                matches!(err, FerroError::AlignmentGap { .. }),
                "genome pos {g}: expected AlignmentGap, got {err:?}"
            );
        }
    }

    #[test]
    fn genome_to_cds_adjacent_to_cigar_deletion_maps_ok_plus() {
        let mapper = create_cigar_deletion_mapper(Strand::Plus);
        // Matched genome offsets: 0..=2 (1000..=1002) and 7..=9 (1007..=1009).
        // These are adjacent to / outside the gap and must map cleanly.
        for g in [1000, 1001, 1002, 1007, 1008, 1009] {
            mapper
                .genome_to_cds("NM_GAP.1", &GenomePos::new(g))
                .unwrap_or_else(|e| panic!("genome pos {g} should map cleanly, got {e:?}"));
        }
    }

    #[test]
    fn genome_to_cds_inside_cigar_deletion_errors_alignment_gap_minus() {
        let mapper = create_cigar_deletion_mapper(Strand::Minus);
        // On minus strand the CIGAR (sorted by tx 5'→3') walks the genome axis
        // from `genome_end - 1` downwards: genome offset = genome_end - 1 - pos.
        // The deletion covers genome offsets 3..=6, i.e. genome_end-1-off =
        // 1009-3=1006 down to 1009-6=1003 → genome positions 1003..=1006.
        for g in 1003..=1006 {
            let err = mapper
                .genome_to_cds("NM_GAP.1", &GenomePos::new(g))
                .expect_err("expected AlignmentGap for position inside the CIGAR deletion");
            assert!(
                matches!(err, FerroError::AlignmentGap { .. }),
                "minus-strand genome pos {g}: expected AlignmentGap, got {err:?}"
            );
        }
    }

    #[test]
    fn genome_to_cds_adjacent_to_cigar_deletion_maps_ok_minus() {
        let mapper = create_cigar_deletion_mapper(Strand::Minus);
        for g in [1000, 1001, 1002, 1007, 1008, 1009] {
            mapper
                .genome_to_cds("NM_GAP.1", &GenomePos::new(g))
                .unwrap_or_else(|e| panic!("minus-strand genome pos {g} should map, got {e:?}"));
        }
    }

    /// Build a mapper with a single-exon transcript carrying a CIGAR
    /// `Insertion` (transcript bases with no genome counterpart). The exon
    /// spans genome `[1000, 1018)` (18 genome bases) and tx `[0, 20)` via
    /// `M3 I2 M15`: tx offsets 3..=4 fall in the insertion gap, the rest map.
    /// `cds_start = 0` so `c.N` maps to tx position `N - 1`.
    fn create_cigar_insertion_mapper() -> CoordinateMapper {
        let mut cdot = CdotMapper::new();
        let tx = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("INS".to_string()),
            contig: "NC_000001.11".to_string(),
            strand: Strand::Plus,
            exons: vec![[1000, 1018, 0, 20]],
            cds_start: Some(0),
            cds_end: Some(20),
            gene_id: None,
            protein: None,
            exon_cigars: vec![Some(vec![
                CigarOp::Match(3),
                CigarOp::Insertion(2),
                CigarOp::Match(15),
            ])],
        };
        cdot.add_transcript("NM_INS.1".to_string(), tx);
        CoordinateMapper::new(cdot)
    }

    /// `c.N-?` / `c.N+?` carry the parser's unknown-offset sentinels
    /// (`i64::MIN` / `i64::MAX`), which are not real intronic offsets: the
    /// spec defines them as an unknown position 5'/3' of `c.N`, unbounded in
    /// that direction, so no genomic coordinate exists. Feeding them to the
    /// coordinate arithmetic panicked in debug and silently wrapped to a
    /// garbage coordinate in release (issue #1087). Decline instead — and
    /// specifically with `UnsupportedProjection`, the only variant the CLI
    /// renders as `unavailable` at exit 0 (`cli::project::engine_error_is_unavailable`).
    #[test]
    fn cds_to_genome_declines_unknown_offset_sentinels() {
        use crate::hgvs::parser::position::{OFFSET_UNKNOWN_NEGATIVE, OFFSET_UNKNOWN_POSITIVE};
        let mapper = create_test_mapper();

        // Both strands: the minus-strand arms panicked in debug, while the
        // plus-strand arms wrapped silently in *both* profiles.
        for transcript_id in ["NM_TEST.1", "NM_MINUS.1"] {
            for offset in [OFFSET_UNKNOWN_POSITIVE, OFFSET_UNKNOWN_NEGATIVE] {
                let err = mapper
                    .cds_to_genome(
                        transcript_id,
                        &CdsPos {
                            base: 51,
                            offset: Some(offset),
                            utr3: false,
                            special: None,
                        },
                    )
                    .expect_err("unknown intronic offset has no genomic coordinate");
                assert!(
                    matches!(err, FerroError::UnsupportedProjection { .. }),
                    "{transcript_id} offset {offset}: expected UnsupportedProjection, got {err:?}"
                );
            }
        }
    }

    #[test]
    fn cds_to_genome_checks_real_intronic_offset_arithmetic() {
        for strand in [Strand::Plus, Strand::Minus] {
            for (anchor, offset, expected) in [
                (1000, 6, Some(1006)),
                (1000, -6, Some(994)),
                (1000, 2000, Some(3000)),
                (1000, -2000, None),
                (1000, -1000, None),
                (u64::MAX - 3, 6, None),
                (u64::MAX - 3, -6, Some(u64::MAX - 9)),
            ] {
                let mut tx = create_test_mapper()
                    .cdot()
                    .get_transcript("NM_TEST.1")
                    .unwrap()
                    .clone();
                tx.strand = strand;
                tx.cds_start = Some(0);
                tx.cds_end = Some(1);
                tx.exons = vec![[anchor, anchor + 1, 0, 1]];
                let mut cdot = CdotMapper::new();
                cdot.add_transcript("NM_OFFSET.1".to_string(), tx);
                let mapper = CoordinateMapper::new(cdot);
                let strand_offset = if strand == Strand::Minus {
                    -offset
                } else {
                    offset
                };
                let result = mapper.cds_to_genome(
                    "NM_OFFSET.1",
                    &CdsPos {
                        base: 1,
                        offset: Some(strand_offset),
                        utr3: false,
                        special: None,
                    },
                );
                match expected {
                    Some(want) => assert_eq!(
                        result.unwrap().variant.base,
                        want,
                        "{strand:?} {strand_offset}"
                    ),
                    None => assert!(
                        matches!(result, Err(FerroError::InvalidCoordinates { .. })),
                        "{strand:?} {strand_offset}: {result:?}"
                    ),
                }
            }
        }
    }

    /// The sentinel guard must key off the sentinel constants themselves, not
    /// off "the offset looks large" — a real intronic offset still resolves.
    #[test]
    fn cds_to_genome_resolves_real_intronic_offset() {
        let mapper = create_test_mapper();
        for transcript_id in ["NM_TEST.1", "NM_MINUS.1"] {
            for offset in [-6, 6] {
                mapper
                    .cds_to_genome(
                        transcript_id,
                        &CdsPos {
                            base: 51,
                            offset: Some(offset),
                            utr3: false,
                            special: None,
                        },
                    )
                    .unwrap_or_else(|e| {
                        panic!("{transcript_id} offset {offset}: expected a mapping, got {e:?}")
                    });
            }
        }
    }

    #[test]
    fn cds_to_genome_inside_cigar_insertion_errors_alignment_gap() {
        let mapper = create_cigar_insertion_mapper();
        // tx offsets 3,4 ↔ c.4, c.5 (cds_start=0 → tx = base - 1).
        for base in [4, 5] {
            let err = mapper
                .cds_to_genome(
                    "NM_INS.1",
                    &CdsPos {
                        base,
                        offset: None,
                        utr3: false,
                        special: None,
                    },
                )
                .expect_err("expected AlignmentGap for c. position inside the CIGAR insertion");
            assert!(
                matches!(err, FerroError::AlignmentGap { .. }),
                "c.{base}: expected AlignmentGap, got {err:?}"
            );
        }
    }

    #[test]
    fn cds_to_genome_adjacent_to_cigar_insertion_maps_ok() {
        let mapper = create_cigar_insertion_mapper();
        // c.1..c.3 (tx 0..2, matched) and c.6.. (tx 5.., matched) map cleanly.
        for base in [1, 2, 3, 6, 7, 20] {
            mapper
                .cds_to_genome(
                    "NM_INS.1",
                    &CdsPos {
                        base,
                        offset: None,
                        utr3: false,
                        special: None,
                    },
                )
                .unwrap_or_else(|e| panic!("c.{base} should map cleanly, got {e:?}"));
        }
    }

    /// A transcript with no CIGAR data (the common case) must never fire
    /// AlignmentGap — every exonic position maps through as before.
    #[test]
    fn genome_to_cds_without_cigar_never_fires_alignment_gap() {
        let mapper = create_test_mapper();
        for g in [1000, 1050, 1099, 2000, 2199, 3000, 3149] {
            let res = mapper.genome_to_cds("NM_TEST.1", &GenomePos::new(g));
            assert!(
                !matches!(res, Err(FerroError::AlignmentGap { .. })),
                "genome pos {g} with no CIGAR must not fire AlignmentGap"
            );
        }
    }

    #[test]
    fn test_transcript_not_found() {
        let mapper = create_test_mapper();

        let result = mapper.cds_to_genome(
            "NM_NONEXISTENT.1",
            &CdsPos {
                base: 1,
                offset: None,
                utr3: false,
                special: None,
            },
        );

        assert!(result.is_err());
    }

    #[test]
    fn test_find_overlapping_transcripts() {
        let mapper = create_test_mapper();

        // Position within both transcripts
        let results = mapper.find_overlapping_transcripts("NC_000001.11", 2100);
        assert_eq!(results.len(), 2);

        // Position outside all transcripts
        let results = mapper.find_overlapping_transcripts("NC_000001.11", 5000);
        assert!(results.is_empty());
    }

    /// Boundary semantics of the SuperIntervals index must match the previous
    /// linear-scan implementation: `pos >= min && pos < max` (half-open). Both
    /// fixtures span [1000, 3150) on chr1, so:
    ///   pos = 1000  → in (inclusive lower bound)
    ///   pos = 3149  → in (last position covered by 3150 exclusive)
    ///   pos = 3150  → out (exclusive upper bound)
    ///   pos = 999   → out
    #[test]
    fn test_find_overlapping_transcripts_boundary_semantics() {
        let mapper = create_test_mapper();
        assert_eq!(
            mapper
                .find_overlapping_transcripts("NC_000001.11", 1000)
                .len(),
            2,
            "inclusive lower bound"
        );
        assert_eq!(
            mapper
                .find_overlapping_transcripts("NC_000001.11", 3149)
                .len(),
            2,
            "inclusive upper bound (3150 - 1)"
        );
        assert!(
            mapper
                .find_overlapping_transcripts("NC_000001.11", 3150)
                .is_empty(),
            "exclusive upper bound"
        );
        assert!(
            mapper
                .find_overlapping_transcripts("NC_000001.11", 999)
                .is_empty(),
            "below lower bound"
        );
    }

    /// The query uses each transcript's `[min_exon_start, max_exon_end)` span,
    /// so intronic positions inside that span (between two exons of the same
    /// transcript) still return the transcript. The downstream
    /// `genome_to_cds` is what tells the caller it landed in an intron.
    #[test]
    fn test_find_overlapping_transcripts_returns_intronic_spans() {
        let mapper = create_test_mapper();
        // Position 1500 is in the intron between exon 1 [1000,1100) and exon 2
        // [2000,2200). It's inside the transcript span [1000, 3150).
        let results = mapper.find_overlapping_transcripts("NC_000001.11", 1500);
        assert_eq!(results.len(), 2, "intronic position must return both txs");
    }

    /// After `add_transcript` is called following a prior query, the new
    /// transcript must show up in subsequent queries — i.e. the OnceCell
    /// invalidation works.
    #[test]
    fn test_find_overlapping_transcripts_invalidates_after_add() {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_FIRST.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: None,
                contig: "NC_000001.11".to_string(),
                strand: Strand::Plus,
                exons: vec![[1000, 1100, 0, 100]],
                cds_start: Some(0),
                cds_end: Some(100),
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        let mapper = CoordinateMapper::new(cdot);
        assert_eq!(
            mapper
                .find_overlapping_transcripts("NC_000001.11", 1050)
                .len(),
            1,
        );

        // Add a second transcript via a fresh mapper (mimicking the typical
        // build-once flow but exercising the invalidation explicitly).
        let mut cdot2 = mapper.cdot().clone();
        cdot2.add_transcript(
            "NM_SECOND.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: None,
                contig: "NC_000001.11".to_string(),
                strand: Strand::Plus,
                exons: vec![[1000, 1100, 0, 100]],
                cds_start: Some(0),
                cds_end: Some(100),
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        let mapper2 = CoordinateMapper::new(cdot2);
        assert_eq!(
            mapper2
                .find_overlapping_transcripts("NC_000001.11", 1050)
                .len(),
            2,
            "second transcript must be visible after add",
        );
    }

    /// A record whose CDS bounds are inverted (`cds_end < cds_start`). Nothing
    /// on the load path rejects one: `RawCdotTranscript::from_genome_build`
    /// takes `cds_start` / `cds_end` straight from the record's own
    /// `start_codon` / `stop_codon` whenever either is present, with no ordering
    /// check, and `reference/validate.rs`'s `cds_end < cds_start` test is a
    /// report-only pass that gates nothing.
    fn create_inverted_cds_mapper() -> CoordinateMapper {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_INVERTED.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("INVERTED".to_string()),
                contig: "NC_000001.11".to_string(),
                strand: Strand::Plus,
                exons: vec![[1000, 1100, 0, 100], [2000, 2200, 100, 300]],
                // The CDS "ends" 40 bases before it starts.
                cds_start: Some(50),
                cds_end: Some(10),
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        CoordinateMapper::new(cdot)
    }

    /// The same refusal, reached from a cdot JSON document rather than from a
    /// directly constructed [`CdotTranscript`] — so the guard is pinned on the
    /// path real input takes.
    ///
    /// `from_genome_build` adopts `start_codon` / `stop_codon` verbatim whenever
    /// either is present, so a record spelling them out of order loads inverted.
    /// The sibling genomic-CDS fallback orders its endpoints and cannot.
    #[test]
    fn an_inverted_cds_record_loaded_from_json_is_refused() {
        let json = r#"
        {
            "transcripts": {
                "NM_INVJSON.1": {
                    "gene_name": "INVJSON",
                    "genome_builds": {
                        "GRCh38": {
                            "contig": "NC_000001.11",
                            "strand": "+",
                            "exons": [[1000, 1100, 1, 0, 100, "M100"],
                                      [2000, 2200, 2, 100, 300, "M200"]]
                        }
                    },
                    "start_codon": 50,
                    "stop_codon": 10
                }
            }
        }
        "#;
        let cdot = CdotMapper::from_reader(json.as_bytes()).unwrap();
        let tx = cdot
            .get_transcript("NM_INVJSON.1")
            .expect("the record must load; nothing on the load path rejects it");
        assert_eq!(
            (tx.cds_start, tx.cds_end),
            (Some(50), Some(10)),
            "the codon fields must load verbatim, inverted — if this changes, the \
             load path gained a guard and this test is no longer reaching the one \
             under test",
        );

        let mapper = CoordinateMapper::new(cdot);
        let result = mapper.genome_to_cds("NM_INVJSON.1", &GenomePos::new(1500));
        // Match on the message, not only on the variant: `InvalidCoordinates` is
        // this path's catch-all (`Cannot determine CDS position for intronic
        // position`, `Genomic position … is outside transcript range`), so a
        // variant-only assertion would still pass if the fixture drifted and the
        // guard under test were never reached.
        let msg = match &result {
            Err(FerroError::InvalidCoordinates { msg }) => msg.as_str(),
            _ => panic!(
                "an inverted CDS record loaded from JSON must be refused; got {:?}",
                result.as_ref().map(|r| &r.variant)
            ),
        };
        assert!(
            msg.contains("inverted CDS bounds"),
            "the refusal must come from the inverted-bounds guard, not from another \
             `InvalidCoordinates` site this call can reach; got: {msg}",
        );
    }

    /// An inverted-CDS record must be refused, not answered.
    ///
    /// `tx_to_cds` has no ordering precondition: it tests `tx_pos < cds_start`
    /// then `tx_pos < cds_end`, so on an inverted record *every* position at or
    /// past `cds_start` falls through to the 3'UTR arm, which would answer with
    /// a `c.*N` on an axis whose 3'UTR is not coherent.
    ///
    /// Historically (#1877) that arm computed the last CDS position as a bare
    /// `cds_end - cds_start` on two `u64`s, which underflowed: a panic under
    /// `debug-assertions`, and in release `Ok(CdsPos { base: -40, utr3: true,
    /// .. })`. The arm now anchors on the exon edge (#2325) and does no such
    /// subtraction, so the guard, not arithmetic, is what this test pins.
    ///
    /// `merge.rs`'s `ordered_cds_bounds` refuses this exact condition, on the
    /// ground that an inverted record's 5'UTR and 3'UTR halves overlap so one
    /// transcript position has two names; this applies that precedent here.
    #[test]
    fn intronic_three_prime_utr_on_an_inverted_cds_record_is_refused() {
        let mapper = create_inverted_cds_mapper();
        // Genome 1500 is intronic between the two exons. The nearest boundary
        // anchor is tx 99, which `tx_to_cds` files as 3'UTR because 99 is not
        // below `cds_end` (10) — so without the guard the 3'UTR arm would run
        // with cds_end < cds_start.
        let result = mapper.genome_to_cds("NM_INVERTED.1", &GenomePos::new(1500));
        // As above: assert the message, so this pins the inverted-bounds guard
        // rather than any `InvalidCoordinates` this call happens to produce.
        let msg = match &result {
            Err(FerroError::InvalidCoordinates { msg }) => msg.as_str(),
            _ => panic!(
                "an inverted CDS record must be refused, not answered with a \
                 fabricated base; got {:?}",
                result.as_ref().map(|r| &r.variant)
            ),
        };
        assert!(
            msg.contains("inverted CDS bounds"),
            "the refusal must come from the inverted-bounds guard, not from another \
             `InvalidCoordinates` site this call can reach; got: {msg}",
        );
    }

    /// The exonic arm of `genome_pos_to_cds_pos` must refuse an inverted record
    /// too — not only the intronic 3'UTR arm (#1894).
    ///
    /// The refusal in #1877 landed in the intronic 3'UTR arm alone, because that
    /// was the only arm that then underflowed. But an inverted record is
    /// incoherent on *every* arm: its 5'UTR and 3'UTR halves overlap, so one
    /// transcript position carries two names and any answer picks one
    /// arbitrarily. The exonic path is worse than the underflow was — it
    /// returns a confidently-wrong coordinate rather than a detectably-wrong
    /// one.
    ///
    /// On `NM_INVERTED.1` (cds_start 50, cds_end 10, exon 1 genome 1000–1100 ↔
    /// tx 0–100) genome 1050 is exonic → tx 50. `tx_to_cds(50)` files it
    /// `ThreePrimeUtr(41)` (50 is not below cds_end 10), and before the guard
    /// `cds_pos_from_region` returned `Ok(c.*41)` — a fabricated 3'UTR
    /// coordinate on a record that has no coherent 3'UTR.
    #[test]
    fn exonic_arm_on_an_inverted_cds_record_is_refused() {
        let mapper = create_inverted_cds_mapper();
        let result = mapper.genome_to_cds("NM_INVERTED.1", &GenomePos::new(1050));
        let msg = match &result {
            Err(FerroError::InvalidCoordinates { msg }) => msg.as_str(),
            _ => panic!(
                "an inverted CDS record must be refused on the exonic arm, not \
                 answered with a fabricated `c.*` coordinate; got {:?}",
                result.as_ref().map(|r| &r.variant)
            ),
        };
        assert!(
            msg.contains("inverted CDS bounds"),
            "the refusal must come from the inverted-bounds guard; got: {msg}",
        );
    }

    /// The exonic 5'UTR arm on an inverted record must be refused as well.
    ///
    /// Genome 1020 is exonic → tx 20, and `tx_to_cds(20)` files it
    /// `FivePrimeUtr(30)` (20 < cds_start 50), which before the guard returned
    /// `Ok(c.-30)` — the 5'UTR half of the same overlapping, incoherent axis.
    #[test]
    fn exonic_five_prime_utr_arm_on_an_inverted_cds_record_is_refused() {
        let mapper = create_inverted_cds_mapper();
        let result = mapper.genome_to_cds("NM_INVERTED.1", &GenomePos::new(1020));
        let msg = match &result {
            Err(FerroError::InvalidCoordinates { msg }) => msg.as_str(),
            _ => panic!(
                "an inverted CDS record must be refused on the exonic 5'UTR arm; \
                 got {:?}",
                result.as_ref().map(|r| &r.variant)
            ),
        };
        assert!(
            msg.contains("inverted CDS bounds"),
            "the refusal must come from the inverted-bounds guard; got: {msg}",
        );
    }

    /// The reverse direction must refuse an inverted record too, so the guard is
    /// ahead of *both* `genome_to_cds` and `cds_to_genome` (#1894). Without a
    /// guard at the top of `cds_pos_to_genome_pos`, a `c.` position on an
    /// inverted record is mapped to a genomic coordinate through the same
    /// two-named, overlapping axis.
    #[test]
    fn cds_to_genome_on_an_inverted_cds_record_is_refused() {
        let mapper = create_inverted_cds_mapper();
        let result = mapper.cds_to_genome("NM_INVERTED.1", &cds(1));
        let msg = match &result {
            Err(FerroError::InvalidCoordinates { msg }) => msg.as_str(),
            _ => panic!(
                "an inverted CDS record must be refused in the c. -> g. \
                 direction; got {:?}",
                result.as_ref().map(|r| &r.variant)
            ),
        };
        assert!(
            msg.contains("inverted CDS bounds"),
            "the refusal must come from the inverted-bounds guard; got: {msg}",
        );
    }
}
