//! VCF to HGVS conversion
//!
//! This module provides functionality to convert VCF records to HGVS notation.

use std::borrow::Cow;
use std::str::FromStr;
use std::sync::OnceLock;

use crate::convert::mapper::CoordinateMapper;
use crate::convert::noncoding::IntronicConsequence;
use crate::error::FerroError;
use crate::hgvs::bare_transcript_introns::names_intronic_position;
use crate::hgvs::edit::{Base, InsertedSequence, NaEdit, Sequence};
use crate::hgvs::interval::{CdsInterval, GenomeInterval, TxInterval};
use crate::hgvs::location::{CdsPos, GenomePos, TxPos};
use crate::hgvs::parser::accession::parse_accession as parse_hgvs_accession;
use crate::hgvs::variant::{Accession, CdsVariant, GenomeVariant, HgvsVariant, LocEdit, TxVariant};
use crate::liftover::aliases::default_human_aliases;
use crate::project::accession::parse_accession;
use crate::project::edit::transform_edit_for_strand;
use crate::reference::transcript::{
    GenomeBuild, Intron, IntronPosition, ManeStatus, Strand, Transcript,
    CANONICAL_SPLICE_SITE_WIDTH,
};

use super::record::VcfRecord;

/// Result of converting a VCF record to HGVS
#[derive(Debug, Clone)]
pub struct HgvsAnnotation {
    /// The HGVS variant representation
    pub variant: HgvsVariant,
    /// Gene symbol if known
    pub gene_symbol: Option<String>,
    /// Transcript accession
    pub transcript_accession: Option<String>,
    /// Whether this is from a coding transcript
    pub is_coding: bool,
    /// Whether this variant is intronic: true when an end of its interval is
    /// intronic. A range deleting a whole intron between two exonic ends
    /// (`c.51_52del`) reports false; see `intronic_consequence`.
    pub is_intronic: bool,
    /// MANE (Matched Annotation from NCBI and EBI) status
    pub mane_status: ManeStatus,
    /// Intron number if the variant is intronic (1-based)
    pub intron_number: Option<u32>,
    /// Intronic position details if applicable: the first intronic end of
    /// the interval in genomic order, or, for a range covering a canonical
    /// splice site, its covered base nearest the exon (`c.51_52-400del`
    /// reports `+1`, the donor base it deletes, not `-400`). For another
    /// range or an insertion this need not be the end `intronic_consequence`
    /// is taken from, so for a range it, `distance_from_exon` and
    /// `is_deep_intronic` can differ between a plus- and a minus-strand
    /// transcript.
    pub intron_position: Option<IntronPosition>,
    /// Predicted intronic consequence if applicable.
    ///
    /// A range covering a canonical splice-site base is a canonical
    /// splice-site variant even when both its ends are exonic (a deletion of a
    /// whole intron with its flanking bases, `c.51_52del`), so this can be set
    /// while `is_intronic` is false and `intron_position` is `None`.
    ///
    /// A range covering no canonical base takes the consequence of its
    /// intronic end nearest the exon, so a `c.` range gets the same call on
    /// both strands.
    pub intronic_consequence: Option<IntronicConsequence>,
}

impl HgvsAnnotation {
    /// Get the HGVS string representation
    pub fn hgvs_string(&self) -> String {
        self.variant.to_string()
    }

    /// Check if this annotation is from a MANE Select transcript
    pub fn is_mane_select(&self) -> bool {
        self.mane_status.is_select()
    }

    /// Check if this annotation is from a MANE Plus Clinical transcript
    pub fn is_mane_plus_clinical(&self) -> bool {
        self.mane_status.is_plus_clinical()
    }

    /// Check if this annotation is from any MANE transcript
    pub fn is_mane(&self) -> bool {
        self.mane_status.is_mane()
    }

    /// Check if this is a deep intronic variant (>50bp from exon)
    pub fn is_deep_intronic(&self) -> bool {
        self.intron_position
            .as_ref()
            .map(|p| p.is_deep_intronic())
            .unwrap_or(false)
    }

    /// Check if this variant affects a canonical splice site
    pub fn affects_splice_site(&self) -> bool {
        self.intronic_consequence
            .as_ref()
            .map(|c| c.affects_canonical_splice_site())
            .unwrap_or(false)
    }

    /// Get the impact level of the intronic consequence
    pub fn intronic_impact(&self) -> Option<&'static str> {
        self.intronic_consequence.as_ref().map(|c| c.impact())
    }

    /// Get the SO term for the intronic consequence
    pub fn intronic_so_term(&self) -> Option<&'static str> {
        self.intronic_consequence.as_ref().map(|c| c.so_term())
    }

    /// Get distance from nearest exon if intronic
    pub fn distance_from_exon(&self) -> Option<u64> {
        self.intron_position
            .as_ref()
            .map(|p| p.offset.unsigned_abs())
    }
}

/// Converter for VCF records to HGVS notation
pub struct VcfToHgvsConverter<'a> {
    transcript: &'a Transcript,
    mapper: CoordinateMapper<'a>,
    /// Current intron geometry, validated once for this immutable borrow.
    /// Unchanged transcripts borrow their warm cache across records; an exon
    /// edit instead gives this converter its own freshly derived introns.
    introns: OnceLock<Cow<'a, [Intron]>>,
}

impl<'a> VcfToHgvsConverter<'a> {
    /// Create a new converter for a specific transcript
    pub fn new(transcript: &'a Transcript) -> Self {
        let mapper = CoordinateMapper::new(transcript);
        Self {
            transcript,
            mapper,
            introns: OnceLock::new(),
        }
    }

    /// The transcript's introns, from its current exons.
    fn introns(&self) -> &[Intron] {
        self.introns
            .get_or_init(|| self.transcript.current_introns())
    }

    /// The intron position of `pos`, from the current exons; see
    /// [`Self::introns`].
    fn intron_position(&self, pos: u64) -> Option<IntronPosition> {
        self.transcript
            .find_intron_at_genomic_in(self.introns(), pos)
            .map(|(_, position)| position)
    }

    /// Convert a VCF record to HGVS notation
    ///
    /// Returns an annotation for each alternate allele in the VCF record, or the
    /// first allele's error if **any** alternate allele cannot be converted. A
    /// caller that must not lose the convertible alleles of a multi-allelic
    /// record to one unconvertible one (a spanning-deletion `*`, `<NON_REF>`, a
    /// symbolic `<DEL>`) should use [`convert_each`](Self::convert_each).
    ///
    /// The edit and its genomic interval come from the same builder as
    /// [`vcf_to_genomic_hgvs`], so REF/ALT are compared case-insensitively,
    /// `REF == ALT` is an identity (`c.2A=`), and an insertion names its two
    /// flanking positions (`c.2_3insTG`).
    ///
    /// An allele fails with `ConversionError` when it cannot be described: an
    /// empty REF, POS 0, a position that would overflow, an insertion before
    /// the first base of the contig, non-ASCII bases or a base other than `A`,
    /// `C`, `G`, `T` or `N` (any case) anywhere in REF or ALT, a position
    /// outside the transcript, or a range whose interval maps onto the
    /// transcript at one end only (a deletion running past the transcript's
    /// 3' end is refused, not collapsed onto its one mapped end, #2291).
    /// A c./n. description also fails when the loaded transcript ID cannot be
    /// written as a reference without renaming it, or its displayed gene
    /// selector would read as a different reference or gene.
    ///
    /// A c./n. annotation is in the transcript's orientation: on a minus-strand
    /// transcript the bases are reverse-complemented and a two-position
    /// interval runs 5' to 3' along the transcript (`c.-1_1insCA` for
    /// `chr1:3050 A>ATG` when c.1 is at g.3050), as #2290 requires. Both ends
    /// of a range are mapped, so a deletion or delins running from an exon
    /// into an intron names its exonic and its intronic end on either strand
    /// (`c.50_51+2del`, #2291). A g. fallback (no genomic coordinates)
    /// stays on the genomic plus strand.
    ///
    /// A c./n. description with an intronic position is written on the
    /// genomic sequence the transcript is placed on
    /// (`NC_000017.11(NM_000088.3):c.51+1A>G`), since a transcript reference
    /// has no introns (#2302). That sequence is the RefSeq accession of the
    /// transcript's chromosome on the transcript's genome build, or the
    /// contig itself when it is already a versioned `NC_`/`NT_`/`NW_`
    /// accession. The record's contig is only compared with it, and
    /// suppresses the wrapper when it does not resolve to the same accession.
    /// This applies to every transcript namespace (RefSeq on `c.` or `n.`,
    /// Ensembl, custom IDs) whose wrapped form reads back with the transcript
    /// as the reference (including unversioned Ensembl IDs), except LRG, whose
    /// transcripts are annotated on their own LRG genomic sequence
    /// (`LRG_199t1:c.357+1G>A`). A description with no intronic position
    /// keeps the bare transcript reference, and so does an intronic one when
    /// no genomic accession is known, when the record is not shown to be on
    /// the transcript's sequence, or when the wrapped form would not read
    /// back with the transcript as the reference (an unversioned custom ID).
    pub fn convert(&self, vcf: &VcfRecord) -> Result<Vec<HgvsAnnotation>, FerroError> {
        let mut annotations = Vec::new();

        for alt in &vcf.alternate {
            let annotation = self.convert_allele(vcf, alt)?;
            annotations.push(annotation);
        }

        Ok(annotations)
    }

    /// Convert each alternate allele of a VCF record independently.
    ///
    /// The returned vector is index-aligned with `vcf.alternate`: entry `i` is
    /// the annotation for ALT `i`, or the reason that allele could not be
    /// converted. One unconvertible allele never suppresses the others (#2292).
    /// A reserved ALT value (`*`, `<NON_REF>`, a breakend, …) is not a sequence
    /// and comes back as an error here; a caller that wants to skip those
    /// rather than treat them as failures can test
    /// [`is_reserved_allele`](super::is_reserved_allele) first.
    /// A c./n. description also returns `ConversionError` when the loaded
    /// transcript ID cannot be written without renaming it, or its displayed
    /// gene selector would read as a different reference or gene.
    pub fn convert_each(&self, vcf: &VcfRecord) -> Vec<Result<HgvsAnnotation, FerroError>> {
        vcf.alternate
            .iter()
            .map(|alt| self.convert_allele(vcf, alt))
            .collect()
    }

    /// Convert one alternate allele of `vcf` to HGVS.
    ///
    /// A non-ASCII REF or ALT is declined with a
    /// [`FerroError::ConversionError`] by the shared edit builder, which
    /// slices REF/ALT by byte. Now that a failed ALT no longer stops its
    /// siblings from being converted (#2292), such an allele fails on its own
    /// rather than aborting the run.
    pub(crate) fn convert_allele(
        &self,
        vcf: &VcfRecord,
        alt: &str,
    ) -> Result<HgvsAnnotation, FerroError> {
        // The same edit/interval builder as `vcf_to_genomic_hgvs`, so the c./n.
        // and g. descriptions of one record cannot disagree (#2289, #2295). It
        // works in genomic orientation; mapping onto the transcript, and
        // re-orienting onto a minus-strand transcript (#2290), is below.
        let GenomicEdit {
            edit,
            start: genomic_start,
            end: genomic_end,
        } = genomic_edit_from_alleles(&vcf.chrom, vcf.pos, &vcf.reference, alt)?;

        // Try to map to transcript coordinates
        if self.transcript.has_genomic_coords() {
            let edit = self.drop_stated_bases_over_an_intron(edit, genomic_start, genomic_end);
            let mut annotation = self.convert_with_transcript(genomic_start, genomic_end, edit)?;
            annotation.variant = self.on_genomic_reference_if_intronic(annotation.variant, vcf);
            Ok(annotation)
        } else {
            // Fall back to genomic-only representation
            self.convert_genomic_only(vcf, genomic_start, genomic_end, edit)
        }
    }

    /// `edit` without its stated bases if it is an identity or a deletion
    /// whose genomic interval `start..=end` contains a whole intron, and `edit`
    /// unchanged otherwise.
    ///
    /// Such an edit maps to a transcript interval with both ends outside that
    /// intron (`c.51_52` for g.1099-1104 when the intron is g.1100-1103), which
    /// does not contain the intronic bases. Stating the genomic REF
    /// (`c.51_52AGTAGC=`, `c.51_52delAAAA`) would name more bases than the
    /// interval holds, so the bases are dropped (`c.51_52=`, `c.51_52del`). An
    /// edit that ends inside an intron names that end with an offset, and its
    /// bases match its interval. An identity's genomic description keeps them.
    ///
    /// `genomic_edit_from_alleles` builds every deletion without its bases
    /// (#2293), on g. as on c./n., so only an identity is changed here today;
    /// the deletion arm keeps the rule whole for a deletion that does state its
    /// bases.
    fn drop_stated_bases_over_an_intron(&self, edit: NaEdit, start: u64, end: u64) -> NaEdit {
        if !matches!(
            edit,
            NaEdit::Identity {
                sequence: Some(_),
                ..
            } | NaEdit::Deletion {
                sequence: Some(_),
                ..
            }
        ) {
            return edit;
        }
        if self.within_one_exon(start, end) {
            return edit;
        }
        let contains_an_intron = self.introns().iter().any(|intron| {
            matches!(
                (intron.genomic_start, intron.genomic_end),
                (Some(g_start), Some(g_end)) if start < g_start && g_end < end
            )
        });
        if !contains_an_intron {
            return edit;
        }
        match edit {
            NaEdit::Identity { whole_entity, .. } => NaEdit::Identity {
                sequence: None,
                whole_entity,
            },
            NaEdit::Deletion { length, .. } => NaEdit::Deletion {
                sequence: None,
                length,
            },
            other => other,
        }
    }

    /// Convert using transcript coordinates (c. or n.)
    fn convert_with_transcript(
        &self,
        genomic_start: u64,
        genomic_end: u64,
        edit: NaEdit,
    ) -> Result<HgvsAnnotation, FerroError> {
        // c./n. describe the edit on the transcript's own strand
        // (`background/refseq.md`), so on a minus-strand transcript every base
        // the edit carries is reverse-complemented here (#2290). The interval
        // endpoints are put in 5'->3' transcript order after mapping, in
        // `transcript_order`. Positions and intronic offsets need nothing: the
        // mapper already returns them in transcript orientation.
        let edit = orient_edit_to_transcript(edit, self.transcript.strand);
        let placement = self.place(genomic_start, genomic_end, &edit);

        // If we have a coding transcript, use CDS coordinates — UNLESS its CDS
        // start is incomplete (`cds_start_NF`). Coding `c.` numbering is
        // CDS-relative and ill-defined without a confirmed start codon, so ferro
        // declines it (see `ferro project` / `ferro normalize`, #972). Here on
        // the annotation surface — which has no error-mode plumbing — declining
        // means falling back to the transcript-native `n.` annotation, which is
        // always well-defined, rather than emitting a c./p. under a
        // non-recommended reference (background/refseq.md §RefSeq).
        if self.transcript.is_coding() && !self.transcript.cds_start_incomplete {
            self.create_cds_annotation(placement, edit)
        } else {
            self.create_tx_annotation_with_intron(placement, edit)
        }
    }

    /// Work out where the genomic interval `start..=end` of `edit` sits on the
    /// transcript: the intron position of each end, the canonical splice-site
    /// call, and the intron position to report.
    fn place(&self, start: u64, end: u64, edit: &NaEdit) -> Placement {
        // Each end of the interval is looked up on its own, so a range crossing
        // an exon/intron edge in either direction gets an intronic position from
        // whichever end is intronic (#2291). Before #2291 only the genomic start
        // was looked up for most edits, so a deletion from an exon into the
        // intron mapped its intronic end with the exon-only mapper, lost it, and
        // collapsed onto the exonic one (`c.50delAAAA` for `c.50_51+2del`).
        // An exonic end has no intron position. It is tested against the exon
        // table first, as `map_end_to_tx` maps it, and an intronic end's offset
        // comes from introns derived from the same exons (`Self::introns`), so
        // an end's intron fields always agree with the position it is given,
        // even if the transcript's own intron cache predates an edit to its
        // exons.
        let intron_of = |pos: u64| {
            if self.within_one_exon(pos, pos) {
                None
            } else {
                self.intron_position(pos)
            }
        };
        let intron_start = intron_of(start);
        let intron_end = if start == end {
            intron_start
        } else {
            intron_of(end)
        };
        let has_intronic_end = intron_start.is_some() || intron_end.is_some();

        // The canonical tier (`edit_intronic_consequence`) is consulted only for
        // a multi-base edit that changes bases: a single base keeps the
        // per-position ladder, and an insertion or identity covers no base it
        // changes. A range with both ends in one exon cannot reach an intron,
        // so the scan is skipped for it.
        let canonical = if start == end
            || matches!(edit, NaEdit::Insertion { .. } | NaEdit::Identity { .. })
            || (!has_intronic_end && self.within_one_exon(start, end))
        {
            None
        } else {
            self.canonical_splice_site_covered(start, end)
        };

        // When the canonical tier fires, the intron fields describe the site it
        // matched, so `intron_number` and `intronic_consequence` name the same
        // intron, and `distance_from_exon` / `is_deep_intronic` describe the
        // deleted bases nearest that site rather than a far end
        // (`c.51_52-400del` deletes +1, not just -400). A range whose ends are
        // both exonic (a whole intron with its flanking bases) keeps no intron
        // position: no end of it is intronic.
        let intron_position = match &canonical {
            Some(site) if has_intronic_end => Some(site.position),
            _ => intron_start.or(intron_end),
        };

        Placement {
            genomic_start: start,
            genomic_end: end,
            intron_start,
            intron_end,
            canonical: canonical.map(|site| site.consequence),
            intron_position,
        }
    }

    /// Create a CDS annotation (c. notation)
    fn create_cds_annotation(
        &self,
        placement: Placement,
        edit: NaEdit,
    ) -> Result<HgvsAnnotation, FerroError> {
        let Placement {
            genomic_start,
            genomic_end,
            intron_start,
            intron_end,
            canonical,
            intron_position,
        } = placement;
        // Each end is mapped on its own with the intron-aware mapper, so an
        // exonic and an intronic end are both kept (#2291). An end outside the
        // transcript maps to `None`.
        let cds_start = self.map_end_to_cds(genomic_start, intron_start)?;
        let cds_end = if genomic_start == genomic_end {
            cds_start
        } else {
            self.map_end_to_cds(genomic_end, intron_end)?
        };

        // A range covering a canonical splice-site base is called canonical
        // from its genomic interval (#2291); otherwise the call does not
        // depend on the order of the two ends.
        let intronic_consequence =
            edit_intronic_consequence(&edit, cds_start.as_ref(), cds_end.as_ref(), canonical);
        let (cds_start, cds_end) = transcript_order(self.transcript.strand, cds_start, cds_end);

        // Create interval based on whether positions are available
        let interval = match (&cds_start, &cds_end) {
            (Some(start), Some(end)) => {
                if start == end {
                    CdsInterval::point(*start)
                } else {
                    CdsInterval::new(*start, *end)
                }
            }
            // One end lies outside the transcript. A transcript reference
            // cannot describe bases beyond its boundaries
            // (`background/numbering.md:44`), and collapsing the range onto its
            // mapped end would name a shorter, different variant (#2291).
            (Some(_), None) | (None, Some(_)) => {
                return Err(unmapped_end(
                    &edit,
                    &self.transcript.id,
                    genomic_start,
                    genomic_end,
                ));
            }
            // Neither end lies on the transcript: a position outside it, or a
            // range spanning the whole transcript.
            (None, None) => {
                return Err(self.unmapped_interval("CDS", genomic_start, genomic_end));
            }
        };

        let accession = self.build_accession()?;
        let variant = HgvsVariant::Cds(CdsVariant {
            accession,
            gene_symbol: self.transcript.gene_symbol.clone(),
            loc_edit: LocEdit::new(interval, edit),
        });

        Ok(HgvsAnnotation {
            variant,
            gene_symbol: self.transcript.gene_symbol.clone(),
            transcript_accession: Some(self.transcript.id.clone()),
            is_coding: true,
            is_intronic: intron_position.is_some(),
            mane_status: self.transcript.mane_status,
            intron_number: intron_position.as_ref().map(|p| p.intron_number),
            intron_position,
            intronic_consequence,
        })
    }

    /// Create a non-coding transcript annotation with intronic support (n. notation)
    fn create_tx_annotation_with_intron(
        &self,
        placement: Placement,
        edit: NaEdit,
    ) -> Result<HgvsAnnotation, FerroError> {
        let Placement {
            genomic_start,
            genomic_end,
            intron_start,
            intron_end,
            canonical,
            intron_position,
        } = placement;
        // Each end mapped on its own; see `create_cds_annotation`.
        let tx_start = self.map_end_to_tx(genomic_start, intron_start)?;
        let tx_end = if genomic_start == genomic_end {
            tx_start
        } else {
            self.map_end_to_tx(genomic_end, intron_end)?
        };

        // Consequence, then orient, as in `create_cds_annotation`.
        let intronic_consequence =
            edit_intronic_consequence(&edit, tx_start.as_ref(), tx_end.as_ref(), canonical);
        let (tx_start, tx_end) = transcript_order(self.transcript.strand, tx_start, tx_end);

        let interval = match (&tx_start, &tx_end) {
            (Some(start), Some(end)) => {
                if start == end {
                    TxInterval::point(*start)
                } else {
                    TxInterval::new(*start, *end)
                }
            }
            // One end outside the transcript; see `create_cds_annotation`.
            (Some(_), None) | (None, Some(_)) => {
                return Err(unmapped_end(
                    &edit,
                    &self.transcript.id,
                    genomic_start,
                    genomic_end,
                ));
            }
            // Neither end lies on the transcript; see `create_cds_annotation`.
            (None, None) => {
                return Err(self.unmapped_interval("transcript", genomic_start, genomic_end));
            }
        };

        let accession = self.build_accession()?;
        let variant = HgvsVariant::Tx(TxVariant {
            accession,
            gene_symbol: self.transcript.gene_symbol.clone(),
            loc_edit: LocEdit::new(interval, edit),
        });

        Ok(HgvsAnnotation {
            variant,
            gene_symbol: self.transcript.gene_symbol.clone(),
            transcript_accession: Some(self.transcript.id.clone()),
            is_coding: false,
            is_intronic: intron_position.is_some(),
            mane_status: self.transcript.mane_status,
            intron_number: intron_position.as_ref().map(|p| p.intron_number),
            intron_position,
            intronic_consequence,
        })
    }

    /// Convert to genomic-only representation (g. notation)
    fn convert_genomic_only(
        &self,
        vcf: &VcfRecord,
        genomic_start: u64,
        genomic_end: u64,
        edit: NaEdit,
    ) -> Result<HgvsAnnotation, FerroError> {
        let interval = genome_interval(genomic_start, genomic_end);

        // Build the genomic accession from the chromosome name and the record's
        // genome build, e.g. chr1 + GRCh38 → NC_000001.11 (#804).
        let accession = genomic_accession_for(&vcf.chrom, vcf.genome_build)?;

        let variant = HgvsVariant::Genome(GenomeVariant {
            accession,
            gene_symbol: self.transcript.gene_symbol.clone(),
            loc_edit: LocEdit::new(interval, edit),
        });

        Ok(HgvsAnnotation {
            variant,
            gene_symbol: self.transcript.gene_symbol.clone(),
            transcript_accession: Some(self.transcript.id.clone()),
            is_coding: false,
            is_intronic: false,
            mane_status: self.transcript.mane_status,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        })
    }

    /// Map one end of a genomic interval to an `n.` position: exonic, or
    /// intronic with an offset taken from `intron`, the end's intron position
    /// already looked up by [`Self::place`]. `None` when it lies outside the
    /// transcript.
    fn map_end_to_tx(
        &self,
        genomic_pos: u64,
        intron: Option<IntronPosition>,
    ) -> Result<Option<TxPos>, FerroError> {
        // Exonic first, as `CoordinateMapper::genomic_to_tx_with_intron` does.
        Ok(self
            .mapper
            .genomic_to_tx(genomic_pos)?
            .or_else(|| intron.map(|p| TxPos::with_offset(p.tx_boundary_pos as i64, p.offset))))
    }

    /// Map one end of a genomic interval to a `c.` position; see
    /// [`Self::map_end_to_tx`].
    fn map_end_to_cds(
        &self,
        genomic_pos: u64,
        intron: Option<IntronPosition>,
    ) -> Result<Option<CdsPos>, FerroError> {
        self.map_end_to_tx(genomic_pos, intron)?
            .map(|pos| self.mapper.tx_to_cds(&pos))
            .transpose()
    }

    /// Whether the genomic interval `start..=end` lies inside one exon, so it
    /// cannot cover an intronic base.
    fn within_one_exon(&self, start: u64, end: u64) -> bool {
        self.transcript.exons.iter().any(|exon| {
            matches!(
                (exon.genomic_start, exon.genomic_end),
                (Some(s), Some(e)) if s <= start && end <= e
            )
        })
    }

    /// The refusal for a genomic interval `start..=end` neither end of which
    /// maps onto the transcript: a position outside it, or a range spanning
    /// the whole transcript. `coordinates` names the axis (`CDS`,
    /// `transcript`).
    fn unmapped_interval(&self, coordinates: &str, start: u64, end: u64) -> FerroError {
        let id = &self.transcript.id;
        let msg = if start == end {
            format!(
                "Cannot map position g.{start} to {coordinates} coordinates of transcript {id}: \
                 it lies outside the transcript"
            )
        } else {
            let spans = matches!(
                (self.transcript.genomic_start, self.transcript.genomic_end),
                (Some(tx_start), Some(tx_end)) if start < tx_start && end > tx_end
            );
            let why = if spans {
                "the range spans the whole transcript"
            } else {
                "neither end maps onto it"
            };
            format!(
                "Cannot map position g.{start}_{end} to {coordinates} coordinates of transcript \
                 {id}: {why}"
            )
        };
        FerroError::ConversionError { msg }
    }

    /// The canonical splice site covered by the genomic interval `start..=end`
    /// (the first [`CANONICAL_SPLICE_SITE_WIDTH`] or last bases of an intron),
    /// or `None`.
    ///
    /// The introns are walked 5' to 3' along the transcript and the donor site
    /// is tested before the acceptor, so an interval covering several sites
    /// takes the 5'-most one on either strand. Working on the genome rather
    /// than on the two mapped endpoints is what lets a range whose ends are
    /// both exonic (a deletion of a whole intron with its flanking bases) or on
    /// either side of a dinucleotide be seen covering it.
    ///
    /// Each intronic base belongs to the site of its nearer boundary, ties
    /// going to the donor, as in [`Transcript::find_intron_at_genomic`], so in
    /// an intron of three bases or fewer the two sites never share a base: in
    /// a 2-bp intron the 3' base is `-1`, an acceptor base, and a 1-bp intron
    /// has only a donor base.
    fn canonical_splice_site_covered(&self, start: u64, end: u64) -> Option<CanonicalSite> {
        let strand = self.transcript.strand;
        if strand == Strand::Unknown {
            return None;
        }
        for intron in self.introns() {
            let (Some(g_start), Some(g_end)) = (intron.genomic_start, intron.genomic_end) else {
                continue;
            };
            if end < g_start || start > g_end {
                continue;
            }
            let length = (g_end - g_start).saturating_add(1);
            let donor_width = CANONICAL_SPLICE_SITE_WIDTH.min(length.div_ceil(2));
            let acceptor_width = CANONICAL_SPLICE_SITE_WIDTH.min(length / 2);
            // A site of `width` bases at the genomic-low or genomic-high end of
            // the intron, as `(first, last, at_low_end)`.
            let low = |width: u64| (width > 0).then(|| (g_start, g_start + (width - 1), true));
            let high = |width: u64| (width > 0).then(|| (g_end - (width - 1), g_end, false));
            let (donor, acceptor) = if strand == Strand::Plus {
                (low(donor_width), high(acceptor_width))
            } else {
                (high(donor_width), low(acceptor_width))
            };
            for (site, consequence) in [
                (donor, IntronicConsequence::SpliceDonorVariant),
                (acceptor, IntronicConsequence::SpliceAcceptorVariant),
            ] {
                let Some((first, last, at_low_end)) = site else {
                    continue;
                };
                if start <= last && end >= first {
                    // The covered base of the site nearest the exon it borders.
                    let nearest = if at_low_end {
                        start.max(first)
                    } else {
                        end.min(last)
                    };
                    let Some(position) = self.intron_position(nearest) else {
                        continue;
                    };
                    return Some(CanonicalSite {
                        consequence,
                        position,
                    });
                }
            }
        }
        None
    }

    /// `variant` re-expressed on the genomic sequence the transcript is placed
    /// on when it names an intronic position, and `variant` unchanged
    /// otherwise (#2302).
    ///
    /// A transcript reference contains no introns, so the spec gives an
    /// intronic `c.`/`n.` position on a genomic reference: "intronic sequences
    /// ... may only be used to describe a variant when a genomic reference
    /// sequence identifier is provided, e.g., `NC_000023.11(NM_004006.2):c.93+1G>T`"
    /// (`background/refseq.md:47`; for `n.`, `consultation/SVD-WG002.md:23`).
    /// The decided `bare-transcript-intronic-position` ruling keeps the bare
    /// form a *user* wrote (strict refuses it as W4007, lenient accepts it),
    /// but ferro's own output must not manufacture one; the normalizer
    /// re-parents an intronic offset it creates for the same reason (#1704).
    ///
    /// The rule is wider than W4007's: any transcript namespace is wrapped,
    /// including Ensembl and an `NM_` described on `n.`, because none of them
    /// contains introns. LRG is the exception: an `LRG_…t…` transcript is
    /// annotated on its own LRG genomic sequence, and the spec lists
    /// `LRG_199t1:c.357+1G>A` as correct (`background/refseq.md:49`). W4007
    /// still refuses that bare LRG form under strict parsing; #2340 tracks
    /// exempting it.
    ///
    /// The genomic reference is the transcript's placement, the sequence the
    /// offsets were computed on (see [`Self::genomic_reference`]). The bare
    /// form is kept rather than the annotation dropped (that is the pre-#2302
    /// string, which lenient parsing accepts) when there is no such reference,
    /// or when the wrapped reference would not read back with the transcript
    /// as its reference accession (see [`reads_back_as_compound`]).
    fn on_genomic_reference_if_intronic(
        &self,
        variant: HgvsVariant,
        vcf: &VcfRecord,
    ) -> HgvsVariant {
        if !names_intronic_position(&variant) {
            return variant;
        }
        let wrap = |accession: &Accession| -> Option<Accession> {
            if accession.is_lrg() {
                return None;
            }
            let wrapped = accession
                .clone()
                .with_genomic_context(self.genomic_reference(vcf)?);
            reads_back_as_compound(&wrapped).then_some(wrapped)
        };
        match variant {
            HgvsVariant::Cds(mut v) => {
                if let Some(wrapped) = wrap(&v.accession) {
                    v.accession = wrapped;
                }
                HgvsVariant::Cds(v)
            }
            HgvsVariant::Tx(mut v) => {
                if let Some(wrapped) = wrap(&v.accession) {
                    v.accession = wrapped;
                }
                HgvsVariant::Tx(v)
            }
            other => other,
        }
    }

    /// The genomic accession of the sequence the transcript is placed on, or
    /// `None` when there is none to name.
    ///
    /// It is the transcript's chromosome resolved on the **transcript's**
    /// genome build: the intronic offsets were computed from the transcript's
    /// exon coordinates, so a record whose build label differs does not move
    /// them onto another assembly. `None` when that contig has no genomic
    /// accession (see [`genomic_accession_for`]), or when the record's contig
    /// does not resolve to the same accession on that build: another
    /// chromosome, the other build's `NC_` version, or a contig with no
    /// accession of its own (an alt or unplaced scaffold name). The record is
    /// then not shown to be on the sequence the offsets describe, and naming a
    /// genomic reference would assert a placement the conversion did not use.
    fn genomic_reference(&self, vcf: &VcfRecord) -> Option<Accession> {
        let build = self.transcript.genome_build;
        // Always set here: only a transcript with genomic coordinates
        // (`has_genomic_coords`, which requires a chromosome) is mapped.
        let placed = self.transcript.chromosome.as_deref()?;
        let genomic = genomic_accession_for(placed, build).ok()?;
        let record = genomic_accession_for(&vcf.chrom, build).ok()?;
        (record == genomic).then_some(genomic)
    }

    /// The accession a `c.`/`n.` description of this transcript is written
    /// on: the transcript ID as loaded, or an error when it cannot be written
    /// without naming a different accession (#2341).
    ///
    /// The ID is read with ferro's own accession parser, so the written
    /// reference is the one the parser reads back. This replaced a hand split
    /// on `.` and `_` that renamed every ID not shaped `PREFIX_NNN.V`: `tx1`
    /// became `tx1_`, `U43746.1` became `U43746_.1`, and
    /// `ENST00000000001.1_PAR_Y` became `ENST00000000001`, an unversioned ID
    /// no transcript was loaded under that also stands for its chrX twin.
    ///
    /// Three outcomes, by how the parser reads `<id>:c.`:
    ///
    /// - It reads the whole ID as an accession that renders back as the ID:
    ///   that accession, so RefSeq, Ensembl of any species, LRG and custom
    ///   IDs keep the structure the parser gives them (and with it the gene
    ///   selector policy of [`Accession::admits_gene_selector`]).
    /// - It reads the whole ID as a *different* accession (`NM_000088.03` as
    ///   `NM_000088.3`, `LRG_199t1.1` as `LRG_199t1`), or as a compound
    ///   `genomic(transcript)` reference: an error. Writing it would silently
    ///   name another sequence.
    /// - It stops inside the ID or reads nothing (`ENST00000000001.1_PAR_X`
    ///   stops after `.1`): the ID verbatim, as an opaque accession, when it
    ///   is printable ASCII with no `:`, `(` or `)`. The description then
    ///   fails to parse at the first character the parser did not take,
    ///   rather than reading as a prefix of the ID; `:`, `(` and `)` are what
    ///   would let the rest of it read as a separator, a gene selector or a
    ///   compound reference, so an ID containing one is an error instead.
    ///
    /// The actual reference emitted by Display, including any gene selector,
    /// is also checked with a complete description. If it parses as another
    /// reference or gene, conversion fails rather than omitting the selector.
    /// Recognized `_PAR_Y` Ensembl IDs retain their typed transcript identity;
    /// opaque IDs such as the unsupported `_PAR_X` spelling remain verbatim
    /// and may not parse.
    ///
    /// "Reads back" is the default parser's reading. Lenient parsing may
    /// still correct an ID (a lowercase `nm_` prefix, say), with a warning.
    fn build_accession(&self) -> Result<Accession, FerroError> {
        const ACCESSION_PROBE_SUFFIX: &str = ":c.";
        let id = self.transcript.id.as_str();
        // The parser needs the `:<type>.` separator to end a custom
        // accession; the coordinate type does not change how it reads the
        // reference.
        let probe = format!("{id}{ACCESSION_PROBE_SUFFIX}");
        let refuse = |why: String| {
            FerroError::ConversionError {
            msg: format!(
                "transcript ID '{id}' cannot be written as an HGVS reference sequence: {why}; check the transcript ID and gene symbol in the annotation source"
            ),
        }
        };
        let check_selector = |accession: Accession| {
            // Use Display itself so the probe includes exactly the selector
            // emitted on c./n. output, without duplicating its visibility rule.
            let written = CdsVariant {
                accession: accession.clone(),
                gene_symbol: self.transcript.gene_symbol.clone(),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(1)),
                    NaEdit::position_identity(),
                ),
            }
            .to_string();
            if let Ok(parsed) = crate::parse_hgvs(&written) {
                let expected_gene = if accession.admits_gene_selector() {
                    self.transcript.gene_symbol.as_deref()
                } else {
                    None
                };
                if parsed.accession() != Some(&accession) || parsed.gene_symbol() != expected_gene {
                    return Err(refuse(format!(
                        "with its gene selector it reads back as '{parsed}'"
                    )));
                }
            }
            // Unsupported IDs such as _PAR_X deliberately remain verbatim even
            // when the default parser cannot read the resulting description.
            Ok(accession)
        };
        if let Ok((rest, accession)) = parse_hgvs_accession(&probe) {
            if rest == ACCESSION_PROBE_SUFFIX {
                if let Some(outer) = &accession.genomic_context {
                    return Err(refuse(format!(
                        "it reads back as a compound reference to '{}' on '{outer}'",
                        accession.transcript_accession()
                    )));
                }
                if accession.full() != id {
                    return Err(refuse(format!("it reads back as '{accession}'")));
                }
                return check_selector(accession);
            }
        }
        if id.is_empty() {
            return Err(refuse("it is empty".to_string()));
        }
        match id
            .chars()
            .find(|&c| !c.is_ascii_graphic() || matches!(c, ':' | '(' | ')'))
        {
            None => check_selector(Accession::with_style(id, "", None, true)),
            Some(c) => Err(refuse(format!(
                "it contains {c:?}, which would end or qualify the reference"
            ))),
        }
    }
}

/// Whether every character of `allele` is a VCF base. VCF 4.3 (section
/// 1.6.1) allows only `A`, `C`, `G`, `T` and `N` in REF and in a base-string
/// ALT, case-insensitively. `Base::from_char` is wider (it also takes `U` and
/// the IUPAC ambiguity codes), so it is not used here: a `U` in a deleted
/// REF would otherwise vanish into a bare `del`.
fn all_vcf_bases(allele: &str) -> bool {
    allele
        .bytes()
        .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
}

/// Where an edit's genomic interval sits on a transcript, worked out once by
/// `VcfToHgvsConverter::place` and shared by the `c.` and `n.` builders.
struct Placement {
    /// 1-based first genomic position of the interval.
    genomic_start: u64,
    /// 1-based last genomic position of the interval (inclusive).
    genomic_end: u64,
    /// The intron position of `genomic_start`; `None` for an exonic end or
    /// one outside the transcript.
    intron_start: Option<IntronPosition>,
    /// The intron position of `genomic_end`, likewise.
    intron_end: Option<IntronPosition>,
    /// The canonical splice-site consequence of the interval, when the
    /// canonical tier is consulted and fires.
    canonical: Option<IntronicConsequence>,
    /// The `HgvsAnnotation::intron_position` to report.
    intron_position: Option<IntronPosition>,
}

/// A canonical splice site covered by an edit's genomic interval.
struct CanonicalSite {
    /// `SpliceDonorVariant` or `SpliceAcceptorVariant`.
    consequence: IntronicConsequence,
    /// The intron position of the covered base of the site nearest the exon
    /// it borders.
    position: IntronPosition,
}

/// Re-express `edit`, built on the genomic plus strand by
/// [`genomic_edit_from_alleles`], on a transcript of the given `strand` (#2290).
///
/// c./n. describe a variant on the transcript's own strand
/// (`background/refseq.md`), so on a minus-strand transcript every base the
/// edit carries is reverse-complemented: the substitution's REF and ALT, the
/// deleted bases, the inserted bases, the `delins` bases and an identity's REF
/// bases. On the plus strand (and on an unknown strand, which the loaders drop)
/// the edit is returned unchanged.
///
/// The bases go through [`transform_edit_for_strand`], the projector's
/// strand transform, so `annotate-vcf` and `ferro project` complement the
/// same way.
fn orient_edit_to_transcript(edit: NaEdit, strand: Strand) -> NaEdit {
    if strand == Strand::Minus {
        transform_edit_for_strand(&edit, strand)
    } else {
        edit
    }
}

/// Put an interval's two mapped endpoints, given in genomic order, in 5'->3'
/// transcript order: swapped on a minus-strand transcript, where the genomic
/// first position is the transcript's 3' end (#2290). HGVS lists a range 5'
/// to 3' (`recommendations/DNA/deletion.md`).
fn transcript_order<P>(strand: Strand, start: P, end: P) -> (P, P) {
    if strand == Strand::Minus {
        (end, start)
    } else {
        (start, end)
    }
}

/// The refusal for an edit whose genomic interval `start..=end` maps onto
/// `transcript_id` at one end only: the other end lies outside the transcript.
///
/// Every edit is refused rather than collapsed onto its mapped end (#2291). A
/// transcript reference cannot describe bases beyond its boundaries
/// (`background/numbering.md:44`), as an SNV there is already refused; an
/// insertion there has no second flank, and a single-position `ins` is not
/// HGVS; and a deletion, `delins` or identity collapsed onto one position would
/// name a shorter variant than the record's (`c.*47delAAAAAAAAA` for a deletion
/// running past the transcript's 3' end).
fn unmapped_end(edit: &NaEdit, transcript_id: &str, start: u64, end: u64) -> FerroError {
    let what = match edit {
        NaEdit::Insertion { .. } => "both flanking positions of the insertion".to_string(),
        other => format!("both ends of the {}", edit_kind(other)),
    };
    FerroError::ConversionError {
        msg: format!(
            "Cannot map {what} at g.{start}_{end} onto transcript {transcript_id}: \
             one end lies outside it"
        ),
    }
}

/// A short name for the kind of `edit`, for error messages: the HGVS edit
/// name for the kinds the converter builds, otherwise the variant's name.
fn edit_kind(edit: &NaEdit) -> String {
    match edit {
        NaEdit::Identity { .. } => "identity".to_string(),
        NaEdit::Deletion { .. } => "deletion".to_string(),
        NaEdit::Delins { .. } => "delins".to_string(),
        NaEdit::Substitution { .. } => "substitution".to_string(),
        NaEdit::Insertion { .. } => "insertion".to_string(),
        other => {
            let debug = format!("{other:?}");
            debug
                .split(|c: char| !c.is_alphanumeric())
                .next()
                .unwrap_or("edit")
                .to_string()
        }
    }
}

/// A transcript position (`c.` or `n.`) that may carry an intronic offset.
trait IntronicFlank {
    /// The intronic offset, or `None` for an exonic position.
    fn intronic_offset(&self) -> Option<i64>;

    /// The intronic offset if it states a distance: `None` for an exonic
    /// position and for an unknown offset (`+?` / `-?`), which states none
    /// (#1767).
    fn known_offset(&self) -> Option<i64> {
        self.intronic_offset()
            .filter(|&o| !crate::hgvs::parser::position::is_unknown_offset(o))
    }
}

impl IntronicFlank for CdsPos {
    fn intronic_offset(&self) -> Option<i64> {
        self.offset.filter(|_| self.is_intronic())
    }
}

impl IntronicFlank for TxPos {
    fn intronic_offset(&self) -> Option<i64> {
        self.offset.filter(|_| self.is_intronic())
    }
}

/// The intronic base that stands for an edit when it is placed on a
/// splice-distance ladder. See [`edit_splice_anchor`] for how it is chosen.
/// Every caller consults the canonical splice-site call first: a range that
/// covers a canonical base is canonical from its genomic interval, whatever
/// its anchor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SpliceAnchor {
    /// The edit is classified as a change at this signed intronic offset
    /// (positive on the donor side, negative on the acceptor side). It is
    /// never an unknown-offset sentinel.
    Offset(i64),
    /// An insertion between an exon's terminal base and the intronic base
    /// next to it (`c.51_51+1insT`): the canonical dinucleotide is intact and
    /// the insertion is in the splice region, so it has no offset of its own.
    ExonEdgeInsertion,
}

impl SpliceAnchor {
    /// This anchor on ferro's fine-grained splice-distance ladder.
    fn intronic_consequence(self) -> IntronicConsequence {
        match self {
            Self::Offset(offset) => IntronicConsequence::from_splice_site_type(
                crate::reference::transcript::SpliceSiteType::from_signed_offset(offset),
            ),
            Self::ExonEdgeInsertion => IntronicConsequence::SpliceRegionVariant,
        }
    }
}

/// The [`SpliceAnchor`] of `edit`, whose interval maps to `start` and `end` on
/// the transcript, or `None` when no intronic base stands for it. The ends may
/// come in either order: the rules below do not depend on it, so a `c.` or
/// `n.` edit gets the same anchor on a plus- and a minus-strand transcript.
///
/// - An identity changes nothing, so it has none.
/// - An insertion adds bases *between* its two flanks, so it disrupts a site
///   only if the insertion point lies inside it, i.e. only if both flanks do.
///   With both flanks on the same side of the intron's midpoint, it is
///   anchored at the flank farther from the exon: between +1 and +2 (or -2
///   and -1) that is a canonical base, between +2 and +3 (or -3 and -2) it is
///   not. With the flanks on opposite sides of the midpoint, the insertion is
///   in neither site, so it is anchored one base past its nearer flank instead
///   (the donor side on a tie). Between an exon's last base and +1 (or -1 and
///   the exon's first base) it is [`SpliceAnchor::ExonEdgeInsertion`]. This is
///   VEP's insertion convention: its splice-site test is an overlap of the
///   inserted interval with the two intronic bases, which a boundary insertion
///   does not overlap. An unknown offset on the chosen flank declines.
/// - Any other edit is anchored at its intronic end nearest the exon, the
///   donor side on a tie; an end with an unknown offset is skipped. For a
///   range inside one intron this is the end that reaches the most severe
///   band, since every ladder is graded by distance from the exon. A range
///   that covers a canonical base is not classified from its ends at all: see
///   [`edit_intronic_consequence`].
fn edit_splice_anchor<P: IntronicFlank>(
    edit: &NaEdit,
    start: Option<&P>,
    end: Option<&P>,
) -> Option<SpliceAnchor> {
    match edit {
        NaEdit::Identity { .. } => None,
        NaEdit::Insertion { .. } => {
            let (start, end) = (start?, end?);
            match (start.intronic_offset(), end.intronic_offset()) {
                // Flanks on opposite sides of the intron's midpoint (+2 and -2
                // in a four-base intron): the insertion point lies between the
                // donor-side and acceptor-side bases, so inside neither
                // dinucleotide. Anchor it just past the nearer flank on that
                // flank's side, the donor side on a tie. An unknown offset
                // declines, as it does for one flank.
                (Some(s), Some(e)) if (s > 0) != (e > 0) => {
                    start.known_offset()?;
                    end.known_offset()?;
                    let (donor, acceptor) = if s > 0 { (s, e) } else { (e, s) };
                    let nearer = if donor.unsigned_abs() <= acceptor.unsigned_abs() {
                        donor
                    } else {
                        acceptor
                    };
                    Some(SpliceAnchor::Offset(nearer.saturating_add(nearer.signum())))
                }
                (Some(s), Some(e)) => {
                    let farther = if s.unsigned_abs() >= e.unsigned_abs() {
                        start
                    } else {
                        end
                    };
                    farther.known_offset().map(SpliceAnchor::Offset)
                }
                (Some(_), None) | (None, Some(_)) => Some(SpliceAnchor::ExonEdgeInsertion),
                (None, None) => None,
            }
        }
        _ => [start, end]
            .into_iter()
            .flatten()
            .filter_map(IntronicFlank::known_offset)
            .min_by_key(|&o| (o.unsigned_abs(), o < 0))
            .map(SpliceAnchor::Offset),
    }
}

/// The [`SpliceAnchor`] of a `c.` or `n.` variant, read from its typed
/// interval and edit, or `None` for any other variant. `annotate-vcf` places
/// the anchor on VEP's splice-region ladder; the converter places the same
/// anchor on ferro's fine-grained one ([`edit_intronic_consequence`]).
pub(crate) fn variant_splice_anchor(variant: &HgvsVariant) -> Option<SpliceAnchor> {
    match variant {
        HgvsVariant::Cds(v) => edit_splice_anchor(
            v.loc_edit.edit.inner()?,
            v.loc_edit.location.start.inner(),
            v.loc_edit.location.end.inner(),
        ),
        HgvsVariant::Tx(v) => edit_splice_anchor(
            v.loc_edit.edit.inner()?,
            v.loc_edit.location.start.inner(),
            v.loc_edit.location.end.inner(),
        ),
        _ => None,
    }
}

/// The intronic splice consequence of `edit`, whose interval maps to `start`
/// and `end` on the transcript. `canonical` is the canonical splice-site
/// consequence of the edit's genomic interval, if it covers a canonical base
/// (`VcfToHgvsConverter::canonical_splice_site_covered`). `place` computes it
/// only for a multi-base edit that is neither an identity nor an insertion,
/// so a single base keeps the per-position ladder.
///
/// - An identity has no consequence, and an insertion takes the consequence
///   of its [`edit_splice_anchor`]. `canonical` is not consulted for an
///   insertion: its interval names its flanks, which are not the bases it
///   changes.
/// - Any other multi-base edit that covers a canonical splice-site base is a
///   canonical splice-site variant (`canonical`), whichever of its bases that
///   is (#2291). That includes a range running from an exon into the intron
///   (`c.50_51+2del`), one whose two ends sit either side of a dinucleotide
///   (`c.52-3_52-2del` covers -2), and one whose ends are both exonic but which
///   deletes a whole intron (`c.51_52del`).
/// - Otherwise an edit takes the consequence of its [`edit_splice_anchor`],
///   its intronic end nearest the exon (#2304), and one with no intronic end
///   has none.
///
/// When the canonical tier fires on an edit with an intronic end,
/// `HgvsAnnotation::intron_position` is the covered base of the matched site
/// nearest its exon, so it names the same intron as the consequence. Otherwise
/// it describes the first intronic end in genomic order, which can differ from
/// the end or flank the consequence is taken from. On a minus-strand
/// transcript, `c.51+6_51+8del` has offset 8 while its consequence comes from
/// +6, and `c.52-2_52-1insA` has offset -1, the nearer flank, although its
/// `SpliceAcceptorVariant` comes from -2.
fn edit_intronic_consequence<P: IntronicFlank>(
    edit: &NaEdit,
    start: Option<&P>,
    end: Option<&P>,
    canonical: Option<IntronicConsequence>,
) -> Option<IntronicConsequence> {
    let anchored = || edit_splice_anchor(edit, start, end).map(SpliceAnchor::intronic_consequence);
    match edit {
        NaEdit::Identity { .. } | NaEdit::Insertion { .. } => anchored(),
        _ => canonical.or_else(anchored),
    }
}

/// Trim common prefix and suffix from REF and ALT
///
/// Returns (trimmed_ref, trimmed_alt, prefix_len, suffix_len)
fn trim_common_bases<'a>(reference: &'a str, alt: &'a str) -> (&'a str, &'a str, usize, usize) {
    let ref_bytes = reference.as_bytes();
    let alt_bytes = alt.as_bytes();

    // Find common prefix
    let mut prefix_len = 0;
    while prefix_len < ref_bytes.len()
        && prefix_len < alt_bytes.len()
        && ref_bytes[prefix_len] == alt_bytes[prefix_len]
    {
        prefix_len += 1;
    }

    // Find common suffix (but leave at least one base if needed)
    let ref_remaining = &ref_bytes[prefix_len..];
    let alt_remaining = &alt_bytes[prefix_len..];

    let mut suffix_len = 0;
    while suffix_len < ref_remaining.len()
        && suffix_len < alt_remaining.len()
        && ref_remaining[ref_remaining.len() - 1 - suffix_len]
            == alt_remaining[alt_remaining.len() - 1 - suffix_len]
    {
        suffix_len += 1;
    }

    let ref_trimmed = &reference[prefix_len..reference.len() - suffix_len];
    let alt_trimmed = &alt[prefix_len..alt.len() - suffix_len];

    (ref_trimmed, alt_trimmed, prefix_len, suffix_len)
}

/// Resolve a VCF chromosome name plus genome build to its RefSeq genomic
/// accession (e.g. `chr1` + GRCh38 → `NC_000001.11`, `chr1` + GRCh37 →
/// `NC_000001.10`).
///
/// Routes through the bundled, build-aware `ContigAliases::default_human`
/// table (the same source of truth as build inference) rather than a bespoke
/// chromosome→accession table. `resolve_to_refseq` accepts UCSC (`chr1`),
/// Ensembl (`1`), and RefSeq (`NC_000001.11`) spellings, so the raw VCF
/// chromosome name can be passed through unchanged. `chrM`/`MT` resolve to the
/// rCRS accession `NC_012920.1` (shared across builds); the resulting variant
/// is emitted on the `g.` axis here — coercion to the `m.` coordinate system is
/// a normalization concern handled by `normalize()`, consistent with how the
/// rest of the crate treats mitochondrial genomic variants.
///
/// A contig the table does not list is used as-is when its name is already a
/// versioned RefSeq chromosome or scaffold accession (`NC_`, `NT_`, `NW_`,
/// e.g. a non-human `NC_007112.7`, the other build's `NC_000001.10`, or
/// `NW_025791756.1`). Any other contig (UCSC alt or unplaced names, an
/// unversioned accession, unknown names) declines (`Err`) rather than
/// emitting a malformed `NC_<name>` accession.
fn genomic_accession_for(chrom: &str, build: GenomeBuild) -> Result<Accession, FerroError> {
    if let Some(refseq) = default_human_aliases().resolve_to_refseq(chrom, build) {
        return Ok(parse_accession(refseq));
    }
    if is_versioned_refseq_genomic(chrom) {
        return Ok(parse_accession(chrom));
    }
    Err(FerroError::ConversionError {
        msg: format!("no RefSeq genomic accession for contig '{chrom}' on {build}"),
    })
}

/// Whether `name` is a versioned RefSeq chromosome or scaffold accession
/// (`NC_`, `NT_` or `NW_`, digits, `.`, a version) that ferro's own parser
/// reads back verbatim. A version that does not fit `u32` or is zero-padded
/// is refused, since the parser would rename it (`NC_000001.011` as
/// `NC_000001.11`) or not read it as a version at all.
///
/// `NG_` (RefSeqGene) is left out on purpose: its coordinates are a gene
/// region's, not a chromosome's, so a contig named for one is not the
/// chromosome-level placement this resolver names (the `g.` path uses it
/// too).
fn is_versioned_refseq_genomic(name: &str) -> bool {
    // Parsed with a `:g.` suffix, as `parse_accession` expects an accession
    // to be followed by its separator.
    let probe = format!("{name}:g.");
    let Ok((":g.", accession)) = crate::hgvs::parser::accession::parse_accession(&probe) else {
        return false;
    };
    matches!(&*accession.prefix, "NC" | "NT" | "NW")
        && accession.genomic_context.is_none()
        && accession.version.is_some()
        && !accession.number.is_empty()
        && accession.number.bytes().all(|b| b.is_ascii_digit())
        && accession.full() == name
}

/// Whether the compound reference `wrapped` (`NC_…(transcript)`) reads back
/// through ferro's own parser as itself: the transcript as the reference
/// accession and the outer one as its genomic context.
///
/// An unversioned custom ID inside parentheses (`NC_000001.11(CUSTOM_TX)`)
/// is read as a gene selector on the chromosome instead, so the transcript
/// would be lost as the reference; such an ID keeps the bare form. Recognized
/// unversioned Ensembl transcript IDs read back as the reference and can wrap.
fn reads_back_as_compound(wrapped: &Accession) -> bool {
    let rendered = wrapped.full();
    let probe = format!("{rendered}:c.");
    match crate::hgvs::parser::accession::parse_accession(&probe) {
        Ok((":c.", parsed)) => parsed.genomic_context.is_some() && parsed.full() == rendered,
        _ => false,
    }
}

/// One VCF allele described as an HGVS edit on the genomic plus strand.
///
/// This is the edit/interval builder behind [`genomic_loc_edit`], which wraps
/// it in a `g.` interval for [`vcf_to_genomic_hgvs`] and the web service's
/// `vcf-to-hgvs` endpoint, and behind [`VcfToHgvsConverter`], which maps
/// `start` and `end` onto a transcript. Sharing one builder is what stops
/// those paths from disagreeing about the same record (#2289, #2295).
///
/// Everything here is in genomic orientation: the edit's bases are the
/// plus-strand REF/ALT bases, and `start <= end`. [`VcfToHgvsConverter`]
/// re-expresses it on a minus-strand transcript after mapping, by
/// reverse-complementing the bases and reordering the endpoints (#2290).
#[derive(Debug)]
struct GenomicEdit {
    /// The edit, with upper-case plus-strand bases.
    edit: NaEdit,
    /// 1-based first position of the interval. For an insertion, the base
    /// immediately before the insertion point.
    start: u64,
    /// 1-based last position of the interval (inclusive). For an insertion,
    /// the base immediately after the insertion point, so `end == start + 1`:
    /// HGVS names an insertion by its two flanking positions
    /// (`recommendations/DNA/insertion.md`), never by one.
    end: u64,
}

/// Build the plus-strand edit and its genomic interval from a VCF allele.
///
/// `chrom` is used only in error messages. REF and ALT are compared
/// case-insensitively (VCF permits lower-case bases, e.g. from a soft-masked
/// reference) and the edit carries upper-case bases. Bases shared by REF and
/// ALT are trimmed from both ends; nothing is 3'-shifted, and no reference is
/// consulted.
///
/// The edit kinds, after trimming:
///
/// - nothing left on either side: `NaEdit::Identity` over the whole REF
///   (`g.12345A=`), rather than an empty `delins`;
/// - one base each: a substitution;
/// - REF only: a deletion over the trimmed REF, without the deleted bases
///   (`g.101_103del`, never `g.101_103delCGT`; #2293);
/// - ALT only: an insertion between the two flanking positions;
/// - otherwise a `delins`.
///
/// Returns `ConversionError` for an empty REF, POS 0 (checked before trimming,
/// so a shared prefix cannot lift it onto position 1), a position that would
/// overflow `u64`, an insertion before the first base of the contig,
/// non-ASCII bases, or a base other than `A`, `C`, `G`, `T` or `N` (any case;
/// VCF 4.3 section 1.6.1) anywhere in REF or ALT, including the shared bases
/// that trimming removes.
///
/// The result is in genomic orientation only; see [`GenomicEdit`] for where
/// it is re-oriented onto a minus-strand transcript (#2290).
fn genomic_edit_from_alleles(
    chrom: &str,
    pos: u64,
    reference: &str,
    alt: &str,
) -> Result<GenomicEdit, FerroError> {
    // VCF requires REF to name at least one base, so an empty REF is a
    // malformed record rather than an insertion with no anchor.
    if reference.is_empty() {
        return Err(FerroError::ConversionError {
            msg: format!("Empty REF at {chrom}:{pos}; VCF requires at least one reference base"),
        });
    }

    // HGVS genomic positions are 1-based; position 0 does not exist. Check the
    // record's own POS before any trim offset is applied, so a shared prefix
    // cannot shift a POS-0 record onto position 1 (`0 AC -> AG`).
    if pos == 0 {
        return Err(FerroError::ConversionError {
            msg: format!("Position 0 at {chrom}:{pos} is not a valid 1-based genomic position"),
        });
    }

    // Nucleotide bases are ASCII. Refuse anything else up front: the trim
    // below slices by byte index and would split a multi-byte character.
    for (field, allele) in [("reference", reference), ("alternate", alt)] {
        if !allele.is_ascii() {
            return Err(FerroError::ConversionError {
                msg: format!("Non-ASCII {field} allele: {allele}"),
            });
        }
    }

    // VCF bases are case-insensitive. Fold once so the trim and the identity
    // check agree (`trim_common_bases` compares bytes exactly).
    let reference = reference.to_ascii_uppercase();
    let alt = alt.to_ascii_uppercase();

    let (ref_trimmed, alt_trimmed, prefix_len, _suffix_len) = trim_common_bases(&reference, &alt);

    let ref_len = ref_trimmed.len();
    let alt_len = alt_trimmed.len();
    let is_identity = ref_len == 0 && alt_len == 0;

    // Every base of the full REF and ALT must be a nucleotide, including the
    // anchor bases trimmed above, a delins REF and the deleted bases, which
    // no edit below carries. The message names the trimmed allele when the
    // bad base is in it, as the edit arms below always did, and the whole
    // allele otherwise.
    let is_substitution = ref_len == 1 && alt_len == 1;
    for (full, trimmed, base_kind) in [
        (&reference, ref_trimmed, "reference"),
        (&alt, alt_trimmed, "alternate"),
    ] {
        if all_vcf_bases(full) {
            continue;
        }
        let msg = if !all_vcf_bases(trimmed) {
            if is_substitution {
                format!("Invalid {base_kind} base: {trimmed}")
            } else {
                format!("Invalid sequence: {trimmed}")
            }
        } else {
            format!("Invalid sequence: {full}")
        };
        return Err(FerroError::ConversionError { msg });
    }

    let position_overflow = || FerroError::ConversionError {
        msg: format!(
            "Position overflow at {chrom}:{pos} with REF length {}",
            reference.len()
        ),
    };

    // The whole REF names positions POS..=POS+len-1, even when trimming
    // leaves an edit on its first base only (`u64::MAX AC>GC`), so that span
    // must exist. REF is non-empty here, so `len - 1` cannot underflow.
    let ref_end = pos
        .checked_add(reference.len() as u64 - 1)
        .ok_or_else(position_overflow)?;

    let edit = if is_identity {
        let seq = Sequence::from_str(&reference).map_err(|_| FerroError::ConversionError {
            msg: format!("Invalid sequence: {reference}"),
        })?;
        NaEdit::Identity {
            sequence: Some(seq),
            whole_entity: false,
        }
    } else if ref_len == 1 && alt_len == 1 {
        let ref_base = Base::from_char(ref_trimmed.chars().next().unwrap()).ok_or_else(|| {
            FerroError::ConversionError {
                msg: format!("Invalid reference base: {ref_trimmed}"),
            }
        })?;
        let alt_base = Base::from_char(alt_trimmed.chars().next().unwrap()).ok_or_else(|| {
            FerroError::ConversionError {
                msg: format!("Invalid alternate base: {alt_trimmed}"),
            }
        })?;
        NaEdit::Substitution {
            reference: ref_base,
            alternative: alt_base,
        }
    } else if ref_len > 0 && alt_len == 0 {
        // A deletion is described by its interval alone (`g.101_103del`), at
        // any length: the spec marks the deleted bases as redundant and the
        // form that carries them invalid (`recommendations/DNA/deletion.md`,
        // the one- and several-nucleotide examples), and `ferro parse` refuses
        // it in strict mode. The bases were validated above. A consumer that
        // needs them must fetch them from a reference: `hgvs_to_spdi_simple`
        // refuses this edit, while `hgvs_to_spdi` with a provider fills them.
        NaEdit::Deletion {
            sequence: None,
            length: None,
        }
    } else if ref_len == 0 && alt_len > 0 {
        let seq = Sequence::from_str(alt_trimmed).map_err(|_| FerroError::ConversionError {
            msg: format!("Invalid sequence: {alt_trimmed}"),
        })?;
        NaEdit::Insertion {
            sequence: InsertedSequence::Literal(seq),
        }
    } else {
        let seq = Sequence::from_str(alt_trimmed).map_err(|_| FerroError::ConversionError {
            msg: format!("Invalid sequence: {alt_trimmed}"),
        })?;
        NaEdit::Delins {
            sequence: InsertedSequence::Literal(seq),
            deleted: None,
            deleted_length: None,
            substitution_reference: None,
        }
    };

    let (start_pos, end_pos) = if is_identity {
        // The identity spans the untrimmed REF from POS, so no prefix offset
        // is applied.
        (pos, ref_end)
    } else {
        let pos_after_prefix = pos
            .checked_add(prefix_len as u64)
            .ok_or_else(position_overflow)?;
        if ref_len == 0 {
            // The insertion sits between `pos_after_prefix - 1` and
            // `pos_after_prefix`. At position 1 there is no preceding base:
            // VCF anchors such a record on the following base
            // (`1 A -> TGA`), and HGVS has no flanking-pair notation for it.
            // This is a house refusal, consistent with SPDI position 0 in
            // `spdi::convert`.
            if pos_after_prefix < 2 {
                return Err(FerroError::ConversionError {
                    msg: format!(
                        "Refusing insertion before the first base of {chrom}: HGVS has no \
                         flanking-base interval for it"
                    ),
                });
            }
            (pos_after_prefix - 1, pos_after_prefix)
        } else {
            let end = pos_after_prefix
                .checked_add(ref_len as u64 - 1)
                .ok_or_else(position_overflow)?;
            (pos_after_prefix, end)
        }
    };

    Ok(GenomicEdit {
        edit,
        start: start_pos,
        end: end_pos,
    })
}

/// A `g.` interval over `start..=end`: a single position when they coincide.
fn genome_interval(start: u64, end: u64) -> GenomeInterval {
    if start == end {
        GenomeInterval::point(GenomePos::new(start))
    } else {
        GenomeInterval::new(GenomePos::new(start), GenomePos::new(end))
    }
}

/// Convert a VCF record to a genomic HGVS variant (g. notation)
///
/// This is a reference-free conversion: it needs no transcript and no genome
/// sequence, and works only from the record's POS, REF and ALT. The output is
/// therefore **not normalized**. Bases shared by REF and ALT are trimmed, but
/// the remaining edit is not 3'-shifted through repeats, a tandem copy is
/// emitted as `ins` rather than `dup`, and an inversion is emitted as
/// `delins`. Callers that need the canonical HGVS form should normalize the
/// result against a reference.
///
/// REF and ALT are compared case-insensitively and emitted in upper case.
///
/// Returns `ConversionError` when the record cannot be described: an
/// out-of-range `alt_index`, an empty REF, POS 0, a position that would
/// overflow, an insertion before the first base, a contig with no RefSeq
/// genomic accession (one the human alias table does not list and whose name
/// is not itself a versioned `NC_`/`NT_`/`NW_` accession), or a base other
/// than `A`, `C`, `G`, `T` or `N` (any case) in REF or ALT.
pub fn vcf_to_genomic_hgvs(vcf: &VcfRecord, alt_index: usize) -> Result<GenomeVariant, FerroError> {
    let alt = vcf
        .alternate
        .get(alt_index)
        .ok_or_else(|| FerroError::ConversionError {
            msg: format!(
                "Alt index {} out of bounds (have {} alts)",
                alt_index,
                vcf.alternate.len()
            ),
        })?;

    // Build the edit first, so a record that cannot be described reports that
    // before an unknown contig does.
    let loc_edit = genomic_loc_edit(&vcf.chrom, vcf.pos, &vcf.reference, alt)?;

    // Build the genomic accession from the chromosome name and the record's
    // genome build, e.g. chr1 + GRCh38 → NC_000001.11 (#804).
    let accession = genomic_accession_for(&vcf.chrom, vcf.genome_build)?;

    Ok(GenomeVariant {
        accession,
        gene_symbol: None,
        loc_edit,
    })
}

/// The `g.` interval and edit [`vcf_to_genomic_hgvs`] gives one VCF allele,
/// without choosing an accession.
///
/// For a caller that names the genomic reference itself, such as the web
/// service's `vcf-to-hgvs` endpoint, which keeps its own contig table (#2303).
/// `chrom` is used only in error messages.
pub(crate) fn genomic_loc_edit(
    chrom: &str,
    pos: u64,
    reference: &str,
    alt: &str,
) -> Result<LocEdit<GenomeInterval, NaEdit>, FerroError> {
    let GenomicEdit { edit, start, end } = genomic_edit_from_alleles(chrom, pos, reference, alt)?;
    Ok(LocEdit::new(genome_interval(start, end), edit))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::transcript::{Exon, GenomeBuild, Strand};
    use std::sync::OnceLock;

    fn create_test_transcript() -> Transcript {
        Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            exons: vec![
                Exon::with_genomic(1, 1, 100, 1000, 1099),
                Exon::with_genomic(2, 101, 200, 2000, 2099),
                Exon::with_genomic(3, 201, 300, 3000, 3099),
            ],
            cds_start: Some(50),
            cds_end: Some(250),
            sequence: Some("ATGC".repeat(75)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(3099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::Select,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        }
    }

    #[test]
    fn test_trim_common_bases() {
        // SNV
        let (ref_t, alt_t, pre, suf) = trim_common_bases("A", "G");
        assert_eq!(ref_t, "A");
        assert_eq!(alt_t, "G");
        assert_eq!(pre, 0);
        assert_eq!(suf, 0);

        // Deletion with anchor
        let (ref_t, alt_t, pre, _suf) = trim_common_bases("ATG", "A");
        assert_eq!(ref_t, "TG");
        assert_eq!(alt_t, "");
        assert_eq!(pre, 1);

        // Insertion with anchor
        let (ref_t, alt_t, pre, _suf) = trim_common_bases("A", "ATG");
        assert_eq!(ref_t, "");
        assert_eq!(alt_t, "TG");
        assert_eq!(pre, 1);
    }

    #[test]
    fn test_vcf_to_genomic_snv() {
        // Default genome build is GRCh38, so chr1 → NC_000001.11 (#804).
        let vcf = VcfRecord::snv("chr1", 12345, 'A', 'G');
        let variant = vcf_to_genomic_hgvs(&vcf, 0).unwrap();
        assert_eq!(variant.to_string(), "NC_000001.11:g.12345A>G");
    }

    #[test]
    fn test_vcf_to_genomic_deletion() {
        let vcf = VcfRecord::deletion("chr1", 12345, "ATG");
        assert_genomic(&vcf, 0, "NC_000001.11:g.12346_12347del");
    }

    #[test]
    fn test_vcf_to_genomic_deletion_without_sequence_at_any_length() {
        // A deletion is described by its interval alone, whatever its length
        // (`recommendations/DNA/deletion.md`); `g.101_103delCGT` is refused by
        // the strict parser.
        let cases = [
            // The issue's reproducer.
            (100, "ACGT", "A", "NC_000001.11:g.101_103del"),
            // One base.
            (100, "AC", "A", "NC_000001.11:g.101del"),
            // Ten bases and eleven.
            (100, "ACGTACGTACG", "A", "NC_000001.11:g.101_110del"),
            (100, "ACGTACGTACGT", "A", "NC_000001.11:g.101_111del"),
            // Right-anchored, trimmed on the shared suffix.
            (100, "CGTA", "A", "NC_000001.11:g.100_102del"),
            // Lower-case REF.
            (100, "acgt", "a", "NC_000001.11:g.101_103del"),
        ];
        for (pos, reference, alt, expected) in cases {
            assert_genomic(&chr1_record(pos, reference, alt), 0, expected);
        }
    }

    /// Records whose REF holds a non-nucleotide base that no emitted edit
    /// would carry: a deleted base, a base of a delins REF, or a shared anchor
    /// base trimmed away. Each is refused rather than described by position.
    const INVALID_REF_CASES: [(u64, &str, &str); 7] = [
        (100, "AXG", "A"),
        (100, "ACGTACGTAXGT", "A"),
        (100, "AXG", "TTT"),
        (100, "XAC", "X"),
        (100, "AXCG", "AGG"),
        // `U` and IUPAC codes other than `N` are not VCF bases, although
        // `Base::from_char` takes them.
        (100, "AU", "A"),
        (100, "AR", "A"),
    ];

    #[test]
    fn test_vcf_to_genomic_allele_alphabet_is_acgtn() {
        // `U` or an IUPAC code in ALT is refused too.
        for alt in ["AU", "AR", "AuG"] {
            assert_conversion_error(&chr1_record(100, "A", alt), 0, "Invalid sequence");
        }
        // `N` is a VCF base in either case; lower case is folded.
        assert_genomic(
            &chr1_record(100, "A", "AN"),
            0,
            "NC_000001.11:g.100_101insN",
        );
        assert_genomic(&chr1_record(100, "an", "a"), 0, "NC_000001.11:g.101del");
    }

    #[test]
    fn test_vcf_to_genomic_whole_ref_span_must_exist() {
        // Trimming leaves a substitution at u64::MAX, but REF also names
        // u64::MAX + 1.
        assert_conversion_error(&chr1_record(u64::MAX, "AC", "GC"), 0, "overflow");
        // A one-base REF at u64::MAX is fine.
        assert_genomic(
            &chr1_record(u64::MAX, "A", "G"),
            0,
            &format!("NC_000001.11:g.{}A>G", u64::MAX),
        );
    }

    #[test]
    fn test_vcf_to_genomic_refuses_invalid_ref_bases() {
        for (pos, reference, alt) in INVALID_REF_CASES {
            assert_conversion_error(&chr1_record(pos, reference, alt), 0, "Invalid sequence");
        }
    }

    #[test]
    fn test_vcf_to_genomic_invalid_base_messages() {
        // The message names the trimmed allele when the bad base is in it, and
        // a substitution names the single base, so symbolic and reserved ALTs
        // keep their messages.
        let cases = [
            ("A", "*", "Invalid alternate base: *"),
            ("A", ".", "Invalid alternate base: ."),
            ("X", "G", "Invalid reference base: X"),
            ("AX", "AG", "Invalid reference base: X"),
            ("A", "<DEL>", "Invalid sequence: <DEL>"),
            ("AT", "*", "Invalid sequence: *"),
            ("A", "A]CHR2:5]", "Invalid sequence: ]CHR2:5]"),
            ("XA", "XA", "Invalid sequence: XA"),
            // The bad base sits only in the trimmed anchor: the whole allele.
            ("XAC", "X", "Invalid sequence: XAC"),
            ("A", "AXT", "Invalid sequence: XT"),
        ];
        for (reference, alt, message) in cases {
            match vcf_to_genomic_hgvs(&chr1_record(100, reference, alt), 0) {
                Err(FerroError::ConversionError { msg }) => {
                    assert_eq!(msg, message, "{reference}>{alt}")
                }
                other => panic!("{reference}>{alt}: expected ConversionError, got {other:?}"),
            }
        }
    }

    /// Build a single-ALT record on chr1 (GRCh38 → NC_000001.11).
    fn chr1_record(pos: u64, reference: &str, alt: &str) -> VcfRecord {
        VcfRecord::new(
            "chr1".to_string(),
            pos,
            reference.to_string(),
            vec![alt.to_string()],
        )
    }

    /// Convert, assert the exact HGVS string, and round-trip it through the
    /// strict parser (`ferro parse`'s default) with no warnings, so an emission
    /// ferro's own parser refuses cannot regress silently (#2293).
    fn assert_genomic(vcf: &VcfRecord, alt_index: usize, expected: &str) {
        use crate::error_handling::ErrorConfig;
        use crate::hgvs::parser::parse_hgvs_with_config;

        let emitted = vcf_to_genomic_hgvs(vcf, alt_index).unwrap().to_string();
        assert_eq!(emitted, expected);
        let reparsed =
            parse_hgvs_with_config(&emitted, ErrorConfig::strict()).unwrap_or_else(|e| {
                panic!("emitted {emitted:?} is rejected by the strict parser: {e}")
            });
        assert!(
            reparsed.warnings.is_empty(),
            "emitted {emitted:?} parsed with warnings: {:?}",
            reparsed.warnings
        );
        assert_eq!(reparsed.result.to_string(), emitted);
    }

    /// Assert a `ConversionError` whose message contains `needle`.
    fn assert_conversion_error(vcf: &VcfRecord, alt_index: usize, needle: &str) {
        match vcf_to_genomic_hgvs(vcf, alt_index) {
            Err(FerroError::ConversionError { msg }) => assert!(
                msg.contains(needle),
                "expected error mentioning {needle:?}, got {msg:?}"
            ),
            other => panic!("expected ConversionError mentioning {needle:?}, got {other:?}"),
        }
    }

    #[test]
    fn test_vcf_to_genomic_insertion() {
        // Left-anchored insertion
        let vcf = VcfRecord::insertion("chr1", 12345, 'A', "TG");
        assert_genomic(&vcf, 0, "NC_000001.11:g.12345_12346insTG");

        // Right-anchored insertion
        assert_genomic(
            &chr1_record(12345, "A", "TGA"),
            0,
            "NC_000001.11:g.12344_12345insTG",
        );

        // Insertion trimmed on both sides
        assert_genomic(
            &chr1_record(12345, "AC", "ATGC"),
            0,
            "NC_000001.11:g.12345_12346insTG",
        );
    }

    #[test]
    fn test_vcf_to_genomic_insertion_at_chromosome_start() {
        // Right-anchored at POS 2: the preceding base is position 1.
        assert_genomic(&chr1_record(2, "A", "TGA"), 0, "NC_000001.11:g.1_2insTG");

        // Left-anchored at POS 1: the insertion follows base 1.
        assert_genomic(&chr1_record(1, "A", "AT"), 0, "NC_000001.11:g.1_2insT");

        // An insertion before position 1 (VCF anchors it on the following
        // base) has no flanking-base interval; refused, as SPDI position 0 is.
        assert_conversion_error(&chr1_record(1, "A", "TGA"), 0, "first base");
    }

    #[test]
    fn test_vcf_to_genomic_identity() {
        // 1-base identity
        assert_genomic(&chr1_record(12345, "A", "A"), 0, "NC_000001.11:g.12345A=");

        // A multi-base identity
        assert_genomic(
            &chr1_record(12345, "ACG", "ACG"),
            0,
            "NC_000001.11:g.12345_12347ACG=",
        );

        // Identity is case-insensitive and emitted in upper case.
        assert_genomic(
            &chr1_record(12345, "AcG", "aCg"),
            0,
            "NC_000001.11:g.12345_12347ACG=",
        );
    }

    #[test]
    fn test_vcf_to_genomic_mixed_case_trims() {
        // Lower-case anchor must still trim as a shared base.
        assert_genomic(
            &chr1_record(12345, "A", "aT"),
            0,
            "NC_000001.11:g.12345_12346insT",
        );
        assert_genomic(&chr1_record(100, "AC", "ag"), 0, "NC_000001.11:g.101C>G");
    }

    #[test]
    fn test_vcf_to_genomic_multiallelic_alt_index() {
        let vcf = VcfRecord::new(
            "chr1".to_string(),
            12345,
            "A".to_string(),
            vec!["G".to_string(), "AT".to_string(), "A".to_string()],
        );
        assert_genomic(&vcf, 0, "NC_000001.11:g.12345A>G");
        assert_genomic(&vcf, 1, "NC_000001.11:g.12345_12346insT");
        assert_genomic(&vcf, 2, "NC_000001.11:g.12345A=");
        assert_conversion_error(&vcf, 3, "out of bounds");
    }

    #[test]
    fn test_vcf_to_genomic_empty_ref_refused() {
        // VCF requires REF to name at least one base.
        assert_conversion_error(&chr1_record(12345, "", "TG"), 0, "Empty REF");
        assert_conversion_error(&chr1_record(12345, "", ""), 0, "Empty REF");
    }

    #[test]
    fn test_vcf_to_genomic_position_zero_refused() {
        // HGVS positions are 1-based; every edit kind must refuse position 0,
        // including records whose shared prefix would shift the trimmed edit
        // onto position 1 (`0 AC -> AG` must not become `g.1C>G`).
        for (reference, alt) in [
            ("A", "A"),
            ("A", "G"),
            ("AT", "GC"),
            ("A", ""),
            ("AC", "AG"),
            ("A", "AT"),
            ("AT", "A"),
        ] {
            assert_conversion_error(&chr1_record(0, reference, alt), 0, "Position 0");
        }

        // The same prefix-trimmed record at POS 1 is valid.
        assert_genomic(&chr1_record(1, "AC", "AG"), 0, "NC_000001.11:g.2C>G");
    }

    #[test]
    fn test_vcf_to_genomic_position_overflow_refused() {
        // Position arithmetic past u64::MAX must be refused, not panic or wrap.
        for (reference, alt) in [("AT", "A"), ("A", "AT"), ("AC", "AG"), ("ACG", "ACG")] {
            assert_conversion_error(&chr1_record(u64::MAX, reference, alt), 0, "overflow");
        }

        // A 1-base identity at u64::MAX spans only that position, so it is
        // representable; the prefix offset used by other edits must not refuse it.
        let max = u64::MAX;
        assert_genomic(
            &chr1_record(max, "A", "A"),
            0,
            &format!("NC_000001.11:g.{max}A="),
        );
    }

    // ----- #804: genomic axis emits build-appropriate RefSeq NC_ accessions -----

    #[test]
    fn test_genomic_accession_grch38() {
        // chr1 on GRCh38 (the default) → NC_000001.11.
        let vcf = VcfRecord::snv("chr1", 12345, 'A', 'G');
        let variant = vcf_to_genomic_hgvs(&vcf, 0).unwrap();
        assert_eq!(variant.to_string(), "NC_000001.11:g.12345A>G");
    }

    #[test]
    fn test_genomic_accession_grch37() {
        // Same chromosome, GRCh37 → the older NC version NC_000001.10.
        let vcf = VcfRecord::snv("chr1", 12345, 'A', 'G').with_genome_build(GenomeBuild::GRCh37);
        let variant = vcf_to_genomic_hgvs(&vcf, 0).unwrap();
        assert_eq!(variant.to_string(), "NC_000001.10:g.12345A>G");
    }

    #[test]
    fn test_genomic_accession_ensembl_style_name() {
        // A bare Ensembl-style chromosome name (no "chr" prefix) resolves too.
        let vcf = VcfRecord::snv("1", 12345, 'A', 'G');
        let variant = vcf_to_genomic_hgvs(&vcf, 0).unwrap();
        assert_eq!(variant.to_string(), "NC_000001.11:g.12345A>G");
    }

    #[test]
    fn test_genomic_accession_sex_chromosomes() {
        let x38 = VcfRecord::snv("chrX", 100, 'A', 'G');
        assert_eq!(
            vcf_to_genomic_hgvs(&x38, 0).unwrap().to_string(),
            "NC_000023.11:g.100A>G"
        );
        let y37 = VcfRecord::snv("chrY", 100, 'A', 'G').with_genome_build(GenomeBuild::GRCh37);
        assert_eq!(
            vcf_to_genomic_hgvs(&y37, 0).unwrap().to_string(),
            "NC_000024.9:g.100A>G"
        );
    }

    #[test]
    fn test_genomic_accession_mitochondrial() {
        // chrM → the rCRS accession NC_012920.1, emitted on the g. axis. The
        // g.→m. coordinate-system coercion is left to normalize() (#804).
        let vcf = VcfRecord::snv("chrM", 100, 'A', 'G');
        let variant = vcf_to_genomic_hgvs(&vcf, 0).unwrap();
        assert_eq!(variant.to_string(), "NC_012920.1:g.100A>G");
        assert!(variant.accession.is_mitochondrial());

        // The common VCF/Ensembl `MT` spelling resolves to the same rCRS
        // accession (shared across builds), so guard it against regression too.
        let mt = VcfRecord::snv("MT", 100, 'A', 'G').with_genome_build(GenomeBuild::GRCh37);
        let mt_variant = vcf_to_genomic_hgvs(&mt, 0).unwrap();
        assert_eq!(mt_variant.to_string(), "NC_012920.1:g.100A>G");
        assert!(mt_variant.accession.is_mitochondrial());
    }

    #[test]
    fn test_genomic_accession_unmapped_contig_declines() {
        // An alt/unplaced contig the human alias table does not cover must
        // decline rather than emit a malformed NC_<name> accession.
        let vcf = VcfRecord::snv("chr1_GL383518v1_alt", 100, 'A', 'G');
        let result = vcf_to_genomic_hgvs(&vcf, 0);
        assert!(
            result.is_err(),
            "unmapped contig must decline, got {result:?}"
        );
    }

    #[test]
    fn test_converter_snv() {
        let transcript = create_test_transcript();
        let converter = VcfToHgvsConverter::new(&transcript);

        // SNV at position 1050 (within exon 1 at tx pos 51, CDS pos 2)
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let annotations = converter.convert(&vcf).unwrap();

        assert_eq!(annotations.len(), 1);
        let ann = &annotations[0];
        assert!(ann.is_coding);
        assert!(!ann.is_intronic);
        assert_eq!(ann.gene_symbol, Some("COL1A1".to_string()));
    }

    /// A literal sequence, for building expected edits.
    fn seq(bases: &str) -> Sequence {
        Sequence::from_str(bases).unwrap()
    }

    #[test]
    fn test_genomic_edit_snv() {
        let ge = genomic_edit_from_alleles("chr1", 100, "A", "G").unwrap();
        assert_eq!(
            ge.edit,
            NaEdit::Substitution {
                reference: Base::A,
                alternative: Base::G,
            }
        );
        assert_eq!((ge.start, ge.end), (100, 100));
    }

    #[test]
    fn test_genomic_edit_deletion() {
        // A deletion carries neither its bases nor a length at any size; the
        // interval alone describes it. (POS, REF, ALT, start, end).
        let long_ref = format!("A{}", "CGT".repeat(400));
        let cases = [
            (100, "ATG".to_string(), "A", 101, 102),
            (100, "AC".to_string(), "A", 101, 101),
            (100, "ACGTACGTACG".to_string(), "A", 101, 110),
            (100, "ACGTACGTACGT".to_string(), "A", 101, 111),
            // Right-anchored: the shared suffix is trimmed.
            (100, "CGTA".to_string(), "A", 100, 102),
            // 1200 deleted bases.
            (100, long_ref, "A", 101, 1300),
        ];
        for (pos, reference, alt, start, end) in cases {
            let ge = genomic_edit_from_alleles("chr1", pos, &reference, alt).unwrap();
            assert_eq!(
                ge.edit,
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
                "{reference}>{alt}"
            );
            assert_eq!((ge.start, ge.end), (start, end), "{reference}>{alt}");
        }
    }

    #[test]
    fn test_genomic_edit_insertion() {
        // An insertion names its two flanking positions: the anchor and the
        // base after it.
        let ge = genomic_edit_from_alleles("chr1", 100, "A", "ATG").unwrap();
        assert_eq!(
            ge.edit,
            NaEdit::Insertion {
                sequence: InsertedSequence::Literal(seq("TG")),
            }
        );
        assert_eq!((ge.start, ge.end), (100, 101));
    }

    #[test]
    fn test_genomic_edit_delins() {
        let ge = genomic_edit_from_alleles("chr1", 100, "ATG", "CCC").unwrap();
        assert_eq!(
            ge.edit,
            NaEdit::Delins {
                sequence: InsertedSequence::Literal(seq("CCC")),
                deleted: None,
                deleted_length: None,
                substitution_reference: None,
            }
        );
        assert_eq!((ge.start, ge.end), (100, 102));
    }

    #[test]
    fn test_genomic_edit_identity() {
        // REF == ALT is an identity over the whole REF, not an empty delins.
        let ge = genomic_edit_from_alleles("chr1", 100, "ACG", "acg").unwrap();
        assert_eq!(
            ge.edit,
            NaEdit::Identity {
                sequence: Some(seq("ACG")),
                whole_entity: false,
            }
        );
        assert_eq!((ge.start, ge.end), (100, 102));
    }

    #[test]
    fn test_genomic_edit_non_ascii_refused() {
        // A multi-byte character is refused before trimming, which slices by
        // byte index, rather than panicking there.
        for (reference, alt) in [("Aé", "A"), ("A", "Aé"), ("é", "é")] {
            match genomic_edit_from_alleles("chr1", 100, reference, alt) {
                Err(FerroError::ConversionError { msg }) => {
                    assert!(msg.contains("Non-ASCII"), "{reference}>{alt}: {msg}")
                }
                other => panic!("{reference}>{alt}: expected ConversionError, got {other:?}"),
            }
        }
    }

    #[test]
    fn test_genomic_edit_position_zero_refused_before_trim() {
        // POS 0 is refused from the record's own POS, before the shared prefix
        // is trimmed, so `0 AC -> AG` does not become a substitution at 1.
        for (reference, alt) in [("A", "A"), ("AC", "AG"), ("A", "AT"), ("AT", "A")] {
            match genomic_edit_from_alleles("chr1", 0, reference, alt) {
                Err(FerroError::ConversionError { msg }) => {
                    assert!(msg.contains("Position 0"), "{reference}>{alt}: {msg}")
                }
                other => panic!("{reference}>{alt}: expected ConversionError, got {other:?}"),
            }
        }
        let ge = genomic_edit_from_alleles("chr1", 1, "AC", "AG").unwrap();
        assert_eq!((ge.start, ge.end), (2, 2));
    }

    #[test]
    fn test_genomic_edit_identity_at_max_position() {
        // A 1-base identity at u64::MAX spans only that position, so the prefix
        // offset that other edits apply must not refuse it.
        let max = u64::MAX;
        let ge = genomic_edit_from_alleles("chr1", max, "A", "a").unwrap();
        assert_eq!(
            ge.edit,
            NaEdit::Identity {
                sequence: Some(seq("A")),
                whole_entity: false,
            }
        );
        assert_eq!((ge.start, ge.end), (max, max));

        // Every edit that steps past POS, or a longer identity, still overflows.
        for (reference, alt) in [("A", "AT"), ("AT", "A"), ("AC", "AG"), ("ACG", "ACG")] {
            match genomic_edit_from_alleles("chr1", max, reference, alt) {
                Err(FerroError::ConversionError { msg }) => {
                    assert!(msg.contains("overflow"), "{reference}>{alt}: {msg}")
                }
                other => panic!("{reference}>{alt}: expected ConversionError, got {other:?}"),
            }
        }
    }

    // ----- #2289 / #2295: the converter shares the g. path's edit builder -----

    /// Convert one single-ALT chr1 record through `VcfToHgvsConverter`, assert
    /// the exact HGVS string, and require that ferro's **strict** parse
    /// configuration accepts it unchanged and without warnings. The library's
    /// `parse_hgvs` is lenient on some malformed shapes (`c.3delins` with no
    /// sequence), so it would not catch a malformed emission.
    ///
    /// No strict rule is relaxed: an intronic position is written on the
    /// record's genomic reference (`NC_…(NM_…):c.`), which W4007 accepts
    /// (#2302).
    fn assert_converted(
        transcript: &Transcript,
        pos: u64,
        reference: &str,
        alt: &str,
        expected: &str,
    ) {
        assert_converted_record(transcript, &chr1_record(pos, reference, alt), expected);
    }

    /// [`assert_converted`] for a record on any contig and build.
    fn assert_converted_record(transcript: &Transcript, vcf: &VcfRecord, expected: &str) {
        use crate::error_handling::ErrorConfig;
        use crate::hgvs::parser::parse_hgvs_with_config;

        let (pos, reference) = (vcf.pos, &vcf.reference);
        let alt = &vcf.alternate[0];
        let converter = VcfToHgvsConverter::new(transcript);
        let annotations = converter
            .convert(vcf)
            .unwrap_or_else(|e| panic!("{pos} {reference}>{alt}: conversion failed: {e}"));
        assert_eq!(annotations.len(), 1);
        let emitted = annotations[0].hgvs_string();
        assert_eq!(emitted, expected, "{} {pos} {reference}>{alt}", vcf.chrom);

        let reparsed =
            parse_hgvs_with_config(&emitted, ErrorConfig::strict()).unwrap_or_else(|e| {
                panic!("emitted {emitted:?} is rejected by the strict parser: {e}")
            });
        assert!(
            reparsed.warnings.is_empty(),
            "emitted {emitted:?} parsed with warnings: {:?}",
            reparsed.warnings
        );
        assert_eq!(reparsed.result.to_string(), emitted);
        // The reference reads back as the same entity: the transcript stays
        // the reference (a wrapper's inner is not taken for a gene selector)
        // and the genomic context is the one emitted.
        assert_same_reference(&annotations[0].variant, &reparsed.result);
    }

    /// `reparsed` names the same reference as `emitted`: the same primary
    /// accession, the same genomic context, and no gene selector.
    fn assert_same_reference(emitted: &HgvsVariant, reparsed: &HgvsVariant) {
        let (Some(want), Some(got)) = (emitted.accession(), reparsed.accession()) else {
            panic!("{emitted} or {reparsed} has no accession");
        };
        assert_eq!(
            got.transcript_accession(),
            want.transcript_accession(),
            "{emitted}"
        );
        assert_eq!(
            got.genomic_context.as_deref().map(Accession::full),
            want.genomic_context.as_deref().map(Accession::full),
            "{emitted}"
        );
        assert_eq!(reparsed.gene_symbol(), None, "{emitted}");
    }

    /// Assert the converter refuses the record with a `ConversionError`
    /// mentioning `needle`.
    fn assert_converter_refuses(
        transcript: &Transcript,
        pos: u64,
        reference: &str,
        alt: &str,
        needle: &str,
    ) {
        let converter = VcfToHgvsConverter::new(transcript);
        match converter.convert(&chr1_record(pos, reference, alt)) {
            Err(FerroError::ConversionError { msg }) => assert!(
                msg.contains(needle),
                "expected error mentioning {needle:?}, got {msg:?}"
            ),
            other => panic!("expected ConversionError mentioning {needle:?}, got {other:?}"),
        }
    }

    /// The test transcript with its CDS removed, so the converter takes the
    /// `n.` path.
    fn create_noncoding_test_transcript() -> Transcript {
        let mut transcript = create_test_transcript();
        transcript.cds_start = None;
        transcript.cds_end = None;
        transcript
    }

    // Coordinates on the plus-strand test transcript: exons g.1000-1099,
    // g.2000-2099, g.3000-3099 are n.1-100, n.101-200, n.201-300; the CDS is
    // n.50-250, so c.1 is g.1049, c.51 is g.1099 (last base of exon 1), c.52
    // is g.2000 and c.*1 is g.3050.

    #[test]
    fn test_converter_insertion_exonic() {
        let tx = create_test_transcript();
        // Issue #2289's reproducer: an insertion names both flanking positions.
        assert_converted(&tx, 1050, "A", "ATG", "NM_000088.3:c.2_3insTG");
        // Right-anchored insertion: between c.1 and c.2.
        assert_converted(&tx, 1050, "A", "TGA", "NM_000088.3:c.1_2insTG");
        // Insertion trimmed on both sides.
        assert_converted(&tx, 1050, "AC", "ATGC", "NM_000088.3:c.2_3insTG");

        let nc = create_noncoding_test_transcript();
        assert_converted(&nc, 1050, "A", "ATG", "NM_000088.3:n.51_52insTG");
    }

    #[test]
    fn test_converter_identity_over_a_whole_intron_states_no_bases() {
        let tx = create_test_transcript();
        // g.1099-2000 holds intron 1 (g.1100-1999) between two exonic ends, so
        // c.51_52 does not contain the 902 REF bases: they are dropped.
        let reference = "A".repeat(902);
        assert_converted(&tx, 1099, &reference, &reference, "NM_000088.3:c.51_52=");
        let nc = create_noncoding_test_transcript();
        assert_converted(&nc, 1099, &reference, &reference, "NM_000088.3:n.100_101=");
        // An identity ending inside the intron names it with an offset and
        // keeps its bases.
        assert_converted(
            &tx,
            1098,
            "ACG",
            "ACG",
            "NC_000001.11(NM_000088.3):c.50_51+1ACG=",
        );
    }

    #[test]
    fn test_insertion_between_the_two_halves_of_an_intron_is_not_a_splice_site_variant() {
        let ins = NaEdit::Insertion {
            sequence: InsertedSequence::Literal(Sequence::from_str("T").unwrap()),
        };
        let consequence = |s: (i64, i64), e: (i64, i64)| {
            edit_intronic_consequence(
                &ins,
                Some(&CdsPos::with_offset(s.0, s.1)),
                Some(&CdsPos::with_offset(e.0, e.1)),
                // An insertion never consults the canonical-coverage tier.
                None,
            )
        };
        // A four-base intron: +1 +2 -2 -1. Between +2 and -2 the insertion is
        // in neither dinucleotide; the donor side wins the tie.
        assert_eq!(
            consequence((51, 2), (52, -2)),
            Some(IntronicConsequence::SpliceDonorRegionVariant)
        );
        // The same on the minus strand, where the flanks come the other way.
        assert_eq!(
            consequence((52, -2), (51, 2)),
            Some(IntronicConsequence::SpliceDonorRegionVariant)
        );
        // A five-base intron: +1 +2 +3 -2 -1. The acceptor flank is nearer.
        assert_eq!(
            consequence((51, 3), (52, -2)),
            Some(IntronicConsequence::SpliceAcceptorRegionVariant)
        );
        // Both flanks inside the donor dinucleotide: still a donor variant.
        assert_eq!(
            consequence((51, 1), (51, 2)),
            Some(IntronicConsequence::SpliceDonorVariant)
        );
    }

    /// A range covering no canonical base takes the consequence of its end
    /// nearest the exon, whichever end comes first in genomic order, so a
    /// `c.` range gets the same call on both strands (#2304).
    #[test]
    fn test_range_covering_no_canonical_base_is_classified_by_its_end_nearest_the_exon() {
        use crate::hgvs::parser::position::OFFSET_UNKNOWN_POSITIVE;
        use IntronicConsequence::*;

        let del = NaEdit::Deletion {
            sequence: None,
            length: None,
        };
        let consequence = |s: (i64, i64), e: (i64, i64)| {
            edit_intronic_consequence(
                &del,
                Some(&CdsPos::with_offset(s.0, s.1)),
                Some(&CdsPos::with_offset(e.0, e.1)),
                None,
            )
        };
        for (near, far, expected) in [
            ((51, 6), (51, 8), SpliceDonorRegionVariant),
            ((51, 20), (51, 22), SpliceRegionVariant),
            ((51, 5), (51, 100), SpliceDonorRegionVariant),
            ((52, -3), (52, -30), SpliceAcceptorRegionVariant),
            ((52, -20), (52, -22), SpliceRegionVariant),
            // An unknown offset states no distance, so the known end decides.
            (
                (51, 5),
                (51, OFFSET_UNKNOWN_POSITIVE),
                SpliceDonorRegionVariant,
            ),
        ] {
            assert_eq!(consequence(near, far), Some(expected), "{near:?}_{far:?}");
            assert_eq!(consequence(far, near), Some(expected), "{far:?}_{near:?}");
        }
    }

    #[test]
    fn test_converter_insertion_utr() {
        let tx = create_test_transcript();
        // 5'UTR.
        assert_converted(&tx, 1040, "A", "AT", "NM_000088.3:c.-9_-8insT");
        // Between the last 5'UTR base and the start codon.
        assert_converted(&tx, 1048, "A", "AT", "NM_000088.3:c.-1_1insT");
        // Between the last base of the stop codon (c.201) and c.*1.
        assert_converted(&tx, 3049, "A", "AT", "NM_000088.3:c.201_*1insT");
        // 3'UTR.
        assert_converted(&tx, 3095, "A", "AT", "NM_000088.3:c.*46_*47insT");
    }

    #[test]
    fn test_converter_insertion_intronic() {
        let tx = create_test_transcript();
        assert_converted(
            &tx,
            1500,
            "A",
            "AT",
            "NC_000001.11(NM_000088.3):c.51+401_51+402insT",
        );
        // 3' half of the intron: offsets count back from the next exon.
        assert_converted(
            &tx,
            1900,
            "A",
            "AT",
            "NC_000001.11(NM_000088.3):c.52-100_52-99insT",
        );

        let nc = create_noncoding_test_transcript();
        assert_converted(
            &nc,
            1500,
            "A",
            "AT",
            "NC_000001.11(NM_000088.3):n.100+401_100+402insT",
        );
    }

    #[test]
    fn test_converter_insertion_at_exon_edge() {
        let tx = create_test_transcript();
        // After the last base of exon 1: the second flank is intronic, and
        // both flanks are mapped.
        assert_converted(
            &tx,
            1099,
            "A",
            "AT",
            "NC_000001.11(NM_000088.3):c.51_51+1insT",
        );
        // Before the first base of exon 2: the first flank is intronic.
        assert_converted(
            &tx,
            1999,
            "A",
            "AT",
            "NC_000001.11(NM_000088.3):c.52-1_52insT",
        );

        let nc = create_noncoding_test_transcript();
        assert_converted(
            &nc,
            1099,
            "A",
            "AT",
            "NC_000001.11(NM_000088.3):n.100_100+1insT",
        );
        assert_converted(
            &nc,
            1999,
            "A",
            "AT",
            "NC_000001.11(NM_000088.3):n.101-1_101insT",
        );
    }

    /// Convert a single-ALT chr1 record and return its one annotation.
    fn convert_one(
        transcript: &Transcript,
        pos: u64,
        reference: &str,
        alt: &str,
    ) -> HgvsAnnotation {
        let converter = VcfToHgvsConverter::new(transcript);
        let mut annotations = converter
            .convert(&chr1_record(pos, reference, alt))
            .unwrap_or_else(|e| panic!("{pos} {reference}>{alt}: conversion failed: {e}"));
        assert_eq!(annotations.len(), 1);
        annotations.remove(0)
    }

    #[test]
    fn test_converter_insertion_splice_consequence() {
        use IntronicConsequence::*;

        // (VCF POS, intron offset of the first flank, expected consequence).
        // Exon 1 ends at g.1099 (c.51); exon 2 starts at g.2000 (c.52).
        let cases = [
            // Exon edge: the dinucleotide is intact; splice region.
            (1099, 1, SpliceRegionVariant),  // c.51_51+1insT
            (1999, -1, SpliceRegionVariant), // c.52-1_52insT
            // Strictly inside the canonical dinucleotide.
            (1100, 1, SpliceDonorVariant),     // c.51+1_51+2insT
            (1998, -2, SpliceAcceptorVariant), // c.52-2_52-1insT
            // Just outside it: the farther flank decides, not canonical.
            (1101, 2, SpliceDonorRegionVariant), // c.51+2_51+3insT
            (1997, -3, SpliceAcceptorRegionVariant), // c.52-3_52-2insT
        ];
        for transcript in [create_test_transcript(), create_noncoding_test_transcript()] {
            for (pos, offset, expected) in cases {
                let ann = convert_one(&transcript, pos, "A", "AT");
                let hgvs = ann.hgvs_string();
                assert!(ann.is_intronic, "{hgvs}");
                assert_eq!(ann.intron_number, Some(1), "{hgvs}");
                assert_eq!(
                    ann.intron_position.as_ref().map(|p| p.offset),
                    Some(offset),
                    "{hgvs}"
                );
                assert_eq!(ann.intronic_consequence, Some(expected), "{hgvs}");
            }
        }
    }

    #[test]
    fn test_converter_identity_has_no_consequence() {
        // An identity changes nothing, so even one on the canonical donor
        // dinucleotide has no splice consequence.
        for transcript in [create_test_transcript(), create_noncoding_test_transcript()] {
            for (pos, reference) in [(1100, "G"), (1100, "GT"), (1998, "AG")] {
                let ann = convert_one(&transcript, pos, reference, reference);
                let hgvs = ann.hgvs_string();
                assert!(ann.is_intronic, "{hgvs}");
                assert_eq!(ann.intronic_consequence, None, "{hgvs}");
            }
        }
    }

    #[test]
    fn test_converter_identity_mapping_at_one_end_refused() {
        // A three-base identity crossing the transcript's 5' edge (g.998-1000)
        // or its 3' edge (g.3098-3100) has one end outside the transcript, so
        // it would collapse onto its one mapped end while stating three bases.
        for transcript in [create_test_transcript(), create_noncoding_test_transcript()] {
            for pos in [998, 3098] {
                assert_converter_refuses(
                    &transcript,
                    pos,
                    "ACG",
                    "ACG",
                    "both ends of the identity",
                );
            }
        }
        // Fully intronic and fully exonic identities convert.
        let tx = create_test_transcript();
        assert_converted(
            &tx,
            1997,
            "ACG",
            "ACG",
            "NC_000001.11(NM_000088.3):c.52-3_52-1ACG=",
        );
        assert_converted(&tx, 3097, "ACG", "ACG", "NM_000088.3:c.*48_*50ACG=");
    }

    #[test]
    fn test_converter_identity_across_exon_intron_edge() {
        // An identity crossing an exon/intron edge maps both ends with the
        // intron-aware mapper, whichever direction it crosses the edge.
        let tx = create_test_transcript();
        // Exon 1 into intron 1 (g.1098-1100).
        assert_converted(
            &tx,
            1098,
            "ACG",
            "ACG",
            "NC_000001.11(NM_000088.3):c.50_51+1ACG=",
        );
        // Intron 1 into exon 2 (g.1999-2001).
        assert_converted(
            &tx,
            1999,
            "ACG",
            "ACG",
            "NC_000001.11(NM_000088.3):c.52-1_53ACG=",
        );

        let nc = create_noncoding_test_transcript();
        assert_converted(
            &nc,
            1098,
            "ACG",
            "ACG",
            "NC_000001.11(NM_000088.3):n.99_100+1ACG=",
        );
        assert_converted(
            &nc,
            1999,
            "ACG",
            "ACG",
            "NC_000001.11(NM_000088.3):n.101-1_102ACG=",
        );
    }

    #[test]
    fn test_converter_insertion_at_transcript_edge_refused() {
        // One flank lies outside the transcript, so there is no two-position
        // interval on it. A single-position `ins` is not HGVS; refuse.
        const NEEDLE: &str = "both flanking positions of the insertion";
        for transcript in [create_test_transcript(), create_noncoding_test_transcript()] {
            assert_converter_refuses(&transcript, 999, "A", "AT", NEEDLE);
            assert_converter_refuses(&transcript, 3099, "A", "AT", NEEDLE);
        }
        // The refusal names the transcript and the genomic interval.
        assert_converter_refuses(
            &create_test_transcript(),
            999,
            "A",
            "AT",
            "insertion at g.999_1000 onto transcript NM_000088.3",
        );
    }

    #[test]
    fn test_converter_identity() {
        // Issue #2289's reproducer: REF == ALT is an identity over the REF,
        // the same form as `vcf_to_genomic_hgvs` (`g.1050A=`).
        let tx = create_test_transcript();
        assert_converted(&tx, 1050, "A", "A", "NM_000088.3:c.2A=");
        assert_converted(&tx, 1050, "ACG", "acg", "NM_000088.3:c.2_4ACG=");

        let nc = create_noncoding_test_transcript();
        assert_converted(&nc, 1050, "A", "A", "NM_000088.3:n.51A=");
    }

    #[test]
    fn test_converter_mixed_case_trims() {
        // Issue #2295's reproducers: REF/ALT are compared case-insensitively,
        // so shared bases are trimmed whatever their case.
        let tx = create_test_transcript();
        assert_converted(&tx, 1050, "AC", "ag", "NM_000088.3:c.3C>G");
        assert_converted(&tx, 1050, "A", "aT", "NM_000088.3:c.2_3insT");
        // Lower-case bases are emitted upper case.
        assert_converted(&tx, 1050, "a", "g", "NM_000088.3:c.2A>G");
    }

    #[test]
    fn test_converter_other_edits_round_trip() {
        let tx = create_test_transcript();
        assert_converted(&tx, 1050, "A", "G", "NM_000088.3:c.2A>G");
        assert_converted(&tx, 1050, "ACG", "TTT", "NM_000088.3:c.2_4delinsTTT");
        assert_converted(&tx, 1500, "A", "G", "NC_000001.11(NM_000088.3):c.51+401A>G");
    }

    #[test]
    fn test_converter_deletion_without_sequence_at_any_length() {
        // A deletion carries no sequence at any length, on c. and n. alike;
        // `c.3_4delCG` is refused by the strict parser.
        let tx = create_test_transcript();
        assert_converted(&tx, 1050, "AC", "A", "NM_000088.3:c.3del");
        assert_converted(&tx, 1050, "ACG", "A", "NM_000088.3:c.3_4del");
        // Ten bases and eleven.
        assert_converted(&tx, 1050, "ACGTACGTACG", "A", "NM_000088.3:c.3_12del");
        assert_converted(&tx, 1050, "ACGTACGTACGT", "A", "NM_000088.3:c.3_13del");
        // Intronic.
        assert_converted(
            &tx,
            1500,
            "ACG",
            "A",
            "NC_000001.11(NM_000088.3):c.51+402_51+403del",
        );

        let nc = create_noncoding_test_transcript();
        assert_converted(&nc, 1050, "ACG", "A", "NM_000088.3:n.52_53del");
        assert_converted(&nc, 1050, "ACGTACGTACGT", "A", "NM_000088.3:n.52_62del");
    }

    #[test]
    fn test_converter_refuses_like_genomic_path() {
        // The converter shares the g. path's refusals, with the same messages.
        let tx = create_test_transcript();
        let cases = [
            (1050, "", "TG", "Empty REF"),
            (u64::MAX, "AT", "A", "overflow"),
            (0, "A", "G", "Position 0"),
            // A shared prefix must not lift a POS-0 record onto position 1.
            (0, "AC", "AG", "Position 0"),
            (0, "A", "AT", "Position 0"),
            (1, "A", "TA", "before the first base"),
            (1050, "Aé", "A", "Non-ASCII reference allele"),
            (1050, "A", "Aé", "Non-ASCII alternate allele"),
        ];
        let invalid_ref = INVALID_REF_CASES.map(|(pos, r, a)| (pos, r, a, "Invalid sequence"));
        for (pos, reference, alt, needle) in cases.into_iter().chain(invalid_ref) {
            assert_conversion_error(&chr1_record(pos, reference, alt), 0, needle);
            assert_converter_refuses(&tx, pos, reference, alt, needle);
        }
    }

    #[test]
    fn test_converter_identity_at_max_position_refused_by_mapping() {
        // The builder accepts a 1-base identity at u64::MAX (the g. path emits
        // it), but no transcript reaches that position. The converter refuses
        // it at the mapping step exactly as it refuses a substitution there.
        let tx = create_test_transcript();
        assert_converter_refuses(&tx, u64::MAX, "A", "A", "Cannot map position");
        assert_converter_refuses(&tx, u64::MAX, "A", "G", "Cannot map position");
        let nc = create_noncoding_test_transcript();
        assert_converter_refuses(&nc, u64::MAX, "A", "A", "Cannot map position");
    }

    /// An end's intron fields follow the exon table, not the transcript's
    /// intron cache: after the cache is filled, extending exon 1 over g.1100
    /// makes an SNV there exonic, with no intron position, and a range into
    /// the intron takes its offset and canonical site from the edited
    /// geometry (g.1101 is now +1, and g.1100 is no longer a donor base).
    #[test]
    fn test_converter_exonic_end_ignores_a_stale_intron_cache() {
        let mut tx = create_test_transcript();
        // Fill the transcript cache while g.1100 is intronic (c.51+1).
        assert_eq!(tx.introns()[0].genomic_start, Some(1100));
        assert_converted(&tx, 1100, "A", "G", "NC_000001.11(NM_000088.3):c.51+1A>G");
        tx.exons[0] = Exon::with_genomic(1, 1, 101, 1000, 1100);
        tx.exons[1] = Exon::with_genomic(2, 102, 201, 2000, 2099);
        tx.exons[2] = Exon::with_genomic(3, 202, 301, 3000, 3099);
        assert_eq!(
            tx.introns()[0].genomic_start,
            Some(1100),
            "the original geometry is still cached"
        );
        let ann = convert_one(&tx, 1100, "A", "G");
        assert_eq!(ann.hgvs_string(), "NM_000088.3:c.52A>G");
        assert!(!ann.is_intronic);
        assert_eq!(ann.intron_number, None);
        assert_eq!(ann.intron_position, None);

        // Deletes g.1099-1101: c.51, c.52 and c.52+1 under the edited exons
        // (the stale cache read g.1101 as c.51+2).
        let ann = convert_one(&tx, 1098, "AAAA", "A");
        assert_eq!(ann.hgvs_string(), "NC_000001.11(NM_000088.3):c.51_52+1del");
        assert_eq!(
            ann.intronic_consequence,
            Some(IntronicConsequence::SpliceDonorVariant)
        );
        let position = ann.intron_position.expect("the range covers +1");
        assert_eq!(position.offset, 1);
        assert_eq!(position.tx_boundary_pos, 101);
        let ann = convert_one(&tx, 1101, "A", "G");
        assert_eq!(ann.hgvs_string(), "NC_000001.11(NM_000088.3):c.52+1A>G");
        let HgvsVariant::Cds(v) = ann.variant else {
            panic!("expected coding annotation")
        };
        let mapper = CoordinateMapper::new(&tx);
        assert_eq!(
            mapper
                .cds_to_genomic_with_intron(v.loc_edit.location.start.inner().unwrap())
                .unwrap(),
            1101
        );
        // g.1100 alone is now exonic, so a deletion of it and g.1099 covers
        // no canonical site.
        let ann = convert_one(&tx, 1098, "AAA", "A");
        assert_eq!(ann.hgvs_string(), "NM_000088.3:c.51_52del");
        assert_eq!(ann.intronic_consequence, None);
        assert!(!ann.is_intronic);
    }

    // ----- #2290: minus-strand transcripts -----

    /// A minus-strand transcript: exons g.3000-3099, g.2000-2099, g.1000-1099
    /// are n.1-100, n.101-200, n.201-300, read from the high genomic end. On
    /// exon 1, n.N is g.(3100 - N). The CDS is n.50-250, so c.1 is g.3050,
    /// c.-1 is g.3051, c.51 is g.3000 (last base of exon 1), c.51+1 is g.2999,
    /// c.52 is g.2099 (first base of exon 2), c.52-1 is g.2100, c.201 is g.1050
    /// and c.*1 is g.1049.
    fn create_minus_strand_test_transcript() -> Transcript {
        let mut transcript = create_test_transcript();
        transcript.id = "NM_000099.1".to_string();
        transcript.strand = Strand::Minus;
        transcript.exons = vec![
            Exon::with_genomic(1, 1, 100, 3000, 3099),
            Exon::with_genomic(2, 101, 200, 2000, 2099),
            Exon::with_genomic(3, 201, 300, 1000, 1099),
        ];
        transcript
    }

    /// The minus-strand test transcript with its CDS removed (`n.`).
    fn create_minus_strand_noncoding_test_transcript() -> Transcript {
        let mut transcript = create_minus_strand_test_transcript();
        transcript.cds_start = None;
        transcript.cds_end = None;
        transcript
    }

    #[test]
    fn test_converter_minus_strand_substitution() {
        // Issue #2290's dangerous row: `c.1A>G` parses and names a different
        // variant. The bases are complemented onto the transcript strand.
        let tx = create_minus_strand_test_transcript();
        assert_converted(&tx, 3050, "A", "G", "NM_000099.1:c.1T>C");
        assert_converted(&tx, 3051, "c", "t", "NM_000099.1:c.-1G>A");
        assert_converted(&tx, 1049, "G", "T", "NM_000099.1:c.*1C>A");
        assert_converted(&tx, 2500, "A", "G", "NC_000001.11(NM_000099.1):c.52-401T>C");
        assert_converted(&tx, 2999, "C", "A", "NC_000001.11(NM_000099.1):c.51+1G>T");

        let nc = create_minus_strand_noncoding_test_transcript();
        assert_converted(&nc, 3050, "A", "G", "NM_000099.1:n.50T>C");
        assert_converted(
            &nc,
            2500,
            "A",
            "G",
            "NC_000001.11(NM_000099.1):n.101-401T>C",
        );
    }

    #[test]
    fn test_converter_minus_strand_deletion() {
        let tx = create_minus_strand_test_transcript();
        // Deletes g.3051-3052 (c.-1, c.-2); listed 5' to 3' on the transcript.
        assert_converted(&tx, 3050, "ACG", "A", "NM_000099.1:c.-2_-1del");
        // Intronic: g.2501-2502 are c.52-402 and c.52-403.
        assert_converted(
            &tx,
            2500,
            "AAA",
            "A",
            "NC_000001.11(NM_000099.1):c.52-403_52-402del",
        );
        // From exon 1 into intron 1: g.2996-3002 are c.51+4 .. c.49.
        assert_converted(
            &tx,
            2995,
            "AAAAAAAC",
            "A",
            "NC_000001.11(NM_000099.1):c.49_51+4del",
        );
        // g.3040-3050 are c.1 .. c.11.
        assert_converted(&tx, 3039, "AACGTACGTACG", "A", "NM_000099.1:c.1_11del");

        let nc = create_minus_strand_noncoding_test_transcript();
        assert_converted(&nc, 3050, "ACG", "A", "NM_000099.1:n.48_49del");
        assert_converted(
            &nc,
            2500,
            "AAA",
            "A",
            "NC_000001.11(NM_000099.1):n.101-403_101-402del",
        );
        assert_converted(&nc, 3039, "AACGTACGTACG", "A", "NM_000099.1:n.50_60del");
    }

    #[test]
    fn test_converter_minus_strand_delins() {
        let tx = create_minus_strand_test_transcript();
        // g.3050-3051 (c.1, c.-1) replaced by `GT`, i.e. `AC` on the transcript.
        assert_converted(&tx, 3050, "AC", "GT", "NM_000099.1:c.-1_1delinsAC");
        assert_converted(&tx, 1049, "GAT", "CCA", "NM_000099.1:c.200_*1delinsTGG");

        let nc = create_minus_strand_noncoding_test_transcript();
        assert_converted(&nc, 3050, "AC", "GT", "NM_000099.1:n.49_50delinsAC");
    }

    #[test]
    fn test_converter_minus_strand_insertion() {
        // Refused before #2290 rather than emitted with plus-strand bases and
        // reversed flanks.
        let tx = create_minus_strand_test_transcript();
        // Between g.3050 (c.1) and g.3051 (c.-1); `TG` reads `CA`.
        assert_converted(&tx, 3050, "A", "ATG", "NM_000099.1:c.-1_1insCA");
        // Right-anchored: between g.3049 (c.2) and g.3050 (c.1).
        assert_converted(&tx, 3050, "A", "TGA", "NM_000099.1:c.1_2insCA");
        // Between the stop codon's last base (c.201, g.1050) and c.*1.
        assert_converted(&tx, 1049, "A", "AGT", "NM_000099.1:c.201_*1insAC");
        // Intronic, and at both exon edges.
        assert_converted(
            &tx,
            2500,
            "A",
            "AT",
            "NC_000001.11(NM_000099.1):c.52-402_52-401insA",
        );
        assert_converted(
            &tx,
            2999,
            "A",
            "AT",
            "NC_000001.11(NM_000099.1):c.51_51+1insA",
        );
        assert_converted(
            &tx,
            2099,
            "A",
            "AT",
            "NC_000001.11(NM_000099.1):c.52-1_52insA",
        );

        let nc = create_minus_strand_noncoding_test_transcript();
        assert_converted(&nc, 3050, "A", "ATG", "NM_000099.1:n.49_50insCA");
        assert_converted(
            &nc,
            2999,
            "A",
            "AT",
            "NC_000001.11(NM_000099.1):n.100_100+1insA",
        );
        assert_converted(
            &nc,
            2099,
            "A",
            "AT",
            "NC_000001.11(NM_000099.1):n.101-1_101insA",
        );
    }

    #[test]
    fn test_converter_minus_strand_insertion_splice_consequence() {
        use IntronicConsequence::*;

        // #2305's flank-order-independent consequence holds once the flanks
        // are reordered. `intron_position` is the genomic-first flank, which on
        // the minus strand is the transcript's 3' one.
        // (VCF POS, expected string suffix, intron_position offset, consequence)
        let cases = [
            (2999, "c.51_51+1insA", 1, SpliceRegionVariant),
            (2099, "c.52-1_52insA", -1, SpliceRegionVariant),
            (2998, "c.51+1_51+2insA", 2, SpliceDonorVariant),
            (2100, "c.52-2_52-1insA", -1, SpliceAcceptorVariant),
            (2997, "c.51+2_51+3insA", 3, SpliceDonorRegionVariant),
            (2101, "c.52-3_52-2insA", -2, SpliceAcceptorRegionVariant),
        ];
        let tx = create_minus_strand_test_transcript();
        for (pos, suffix, offset, expected) in cases {
            let ann = convert_one(&tx, pos, "A", "AT");
            let hgvs = ann.hgvs_string();
            assert_eq!(hgvs, format!("NC_000001.11(NM_000099.1):{suffix}"));
            assert!(ann.is_intronic, "{hgvs}");
            assert_eq!(ann.intron_number, Some(1), "{hgvs}");
            assert_eq!(
                ann.intron_position.as_ref().map(|p| p.offset),
                Some(offset),
                "{hgvs}"
            );
            assert_eq!(ann.intronic_consequence, Some(expected), "{hgvs}");
        }
    }

    #[test]
    fn test_converter_minus_strand_identity() {
        // Multi-base identities were refused before #2290.
        let tx = create_minus_strand_test_transcript();
        assert_converted(&tx, 3050, "A", "A", "NM_000099.1:c.1T=");
        assert_converted(&tx, 3050, "ACG", "acg", "NM_000099.1:c.-2_1CGT=");
        // Across the exon 1 / intron 1 edge: g.2999-3001 are c.51+1 .. c.50.
        assert_converted(
            &tx,
            2999,
            "ACG",
            "ACG",
            "NC_000001.11(NM_000099.1):c.50_51+1CGT=",
        );
        // Over the whole of intron 1 (g.2100-2999): c.51 is g.3000 and c.52 is
        // g.2099, so the interval holds none of the intronic bases and they are
        // dropped after re-orientation as on the plus strand (#2305).
        let reference = "A".repeat(902);
        assert_converted(&tx, 2099, &reference, &reference, "NM_000099.1:c.51_52=");

        let nc = create_minus_strand_noncoding_test_transcript();
        assert_converted(&nc, 3050, "A", "A", "NM_000099.1:n.50T=");
        assert_converted(&nc, 3050, "ACG", "ACG", "NM_000099.1:n.48_50CGT=");
    }

    #[test]
    fn test_converter_minus_strand_transcript_edge_refused() {
        // The edge refusals hold on the minus strand: g.3099/g.3100 straddle
        // the transcript's 5' end, g.999/g.1000 its 3' end.
        let tx = create_minus_strand_test_transcript();
        for pos in [999, 3099] {
            assert_converter_refuses(
                &tx,
                pos,
                "A",
                "AT",
                "both flanking positions of the insertion",
            );
        }
        assert_converter_refuses(&tx, 3098, "ACG", "ACG", "both ends of the identity");
    }

    #[test]
    fn test_convert_each_keeps_sibling_alleles() {
        // g.1000 is the plus-strand transcript's first base. The insertion of
        // `T` before it (ALT `TA`) has its 5' flank, g.999, outside the
        // transcript, so it is refused; the substitution beside it must still
        // convert (#2292).
        let tx = create_test_transcript();
        let converter = VcfToHgvsConverter::new(&tx);
        let vcf = VcfRecord::new(
            "chr1".to_string(),
            1000,
            "A".to_string(),
            vec!["G".to_string(), "TA".to_string()],
        );
        let each = converter.convert_each(&vcf);
        assert_eq!(each.len(), 2);
        assert_eq!(
            each[0].as_ref().unwrap().hgvs_string(),
            "NM_000088.3:c.-49A>G"
        );
        let err = each[1].as_ref().unwrap_err().to_string();
        assert!(
            err.contains("both flanking positions of the insertion"),
            "{err}"
        );
        // `convert` keeps its all-or-nothing contract.
        assert!(converter.convert(&vcf).is_err());
    }

    #[test]
    fn test_converter_agrees_with_genomic_path_without_coords() {
        // With no genomic coordinates the converter falls back to g., and must
        // emit the same accession, location and edit as `vcf_to_genomic_hgvs`
        // for the same record. The two may differ in the gene symbol, which
        // the converter takes from the transcript and the g. path never sets.
        let mut transcript = create_test_transcript();
        transcript.chromosome = None;
        transcript.genomic_start = None;
        transcript.genomic_end = None;
        let converter = VcfToHgvsConverter::new(&transcript);
        for (pos, reference, alt) in [
            (12345, "A", "ATG"),
            (12345, "A", "A"),
            (12345, "AC", "ag"),
            (12345, "A", "aT"),
            (12345, "ATG", "A"),
            (1, "AC", "AG"),
            // A 1-base identity at u64::MAX is representable on both paths.
            (u64::MAX, "A", "A"),
        ] {
            let vcf = chr1_record(pos, reference, alt);
            let via_genomic = vcf_to_genomic_hgvs(&vcf, 0).unwrap();
            match &converter.convert(&vcf).unwrap()[0].variant {
                HgvsVariant::Genome(via_converter) => {
                    assert_eq!(
                        via_converter.accession, via_genomic.accession,
                        "{pos} {reference}>{alt}"
                    );
                    assert_eq!(
                        via_converter.loc_edit, via_genomic.loc_edit,
                        "{pos} {reference}>{alt}"
                    );
                }
                other => panic!("{pos} {reference}>{alt}: expected a g. variant, got {other}"),
            }
        }
    }

    #[test]
    fn test_build_accession_refseq() {
        let mut transcript = create_test_transcript();
        transcript.id = "NM_000088.3".to_string();
        let converter = VcfToHgvsConverter::new(&transcript);
        let acc = converter.build_accession().unwrap();
        assert_eq!(&*acc.prefix, "NM");
        assert_eq!(&*acc.number, "000088");
        assert_eq!(acc.version, Some(3));
    }

    #[test]
    fn test_build_accession_ensembl() {
        let mut transcript = create_test_transcript();
        transcript.id = "ENST00000000123.4".to_string();
        let converter = VcfToHgvsConverter::new(&transcript);
        let acc = converter.build_accession().unwrap();
        assert_eq!(&*acc.prefix, "ENST");
        assert_eq!(&*acc.number, "00000000123");
        assert_eq!(acc.version, Some(4));
        assert!(acc.ensembl_style);
    }

    #[test]
    fn test_build_accession_no_version() {
        let mut transcript = create_test_transcript();
        transcript.id = "NM_000088".to_string();
        let converter = VcfToHgvsConverter::new(&transcript);
        let acc = converter.build_accession().unwrap();
        assert_eq!(&*acc.prefix, "NM");
        assert_eq!(&*acc.number, "000088");
        assert_eq!(acc.version, None);
    }

    #[test]
    fn test_build_accession_plain() {
        let mut transcript = create_test_transcript();
        transcript.id = "TRANSCRIPT123".to_string();
        let converter = VcfToHgvsConverter::new(&transcript);
        let acc = converter.build_accession().unwrap();
        assert_eq!(acc.to_string(), "TRANSCRIPT123");
    }

    /// Each ID renders back exactly as loaded (#2341).
    #[test]
    fn test_build_accession_renders_the_id_as_loaded() {
        for id in [
            "tx1",
            "U43746.1",
            "ENSMUST00000000001.2",
            "ENST00000000001.1_PAR_Y",
            "NM_000088.3",
            "ENST00000367770.5",
            "LRG_199t1",
            "rna-NM_000088.3",
            "MYTX.4294967296",
            "gene:tx1",
        ] {
            let mut transcript = create_test_transcript();
            transcript.id = id.to_string();
            let acc = VcfToHgvsConverter::new(&transcript)
                .build_accession()
                .unwrap_or_else(|e| panic!("{id}: {e}"));
            assert_eq!(acc.to_string(), id);
            assert!(acc.genomic_context.is_none(), "{id}");
        }
    }

    /// The accession is the parser's own reading, so a parsed description
    /// compares equal field by field, not only as text.
    #[test]
    fn test_build_accession_is_the_parsers_reading() {
        for id in [
            "tx1",
            "U43746.1",
            "ENSMUST00000000001.2",
            "NM_000088.3",
            "ENST00000367770.5",
            "LRG_199t1",
            "rna-NM_000088.3",
            "MYTX.4294967296",
            "gene:tx1",
        ] {
            let mut transcript = create_test_transcript();
            transcript.id = id.to_string();
            let acc = VcfToHgvsConverter::new(&transcript)
                .build_accession()
                .unwrap();
            let written = CdsVariant {
                accession: acc.clone(),
                gene_symbol: transcript.gene_symbol.clone(),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(1)),
                    NaEdit::position_identity(),
                ),
            }
            .to_string();
            let parsed = crate::parse_hgvs(&written).unwrap();
            assert_eq!(parsed.accession(), Some(&acc), "{written}");
            let gene = if acc.admits_gene_selector() {
                transcript.gene_symbol.as_deref()
            } else {
                None
            };
            assert_eq!(parsed.gene_symbol(), gene, "{written}");
        }
    }

    /// An ID the parser reads as another accession, or whose text could read
    /// as a separator, selector or compound reference, is refused rather than
    /// written (#2341).
    #[test]
    fn test_build_accession_refuses_an_id_it_cannot_write() {
        for (id, reason) in [
            ("NM_000088.03", "reads back as 'NM_000088.3'"),
            ("LRG_199t1.1", "reads back as 'LRG_199t1'"),
            ("tx(1)", "contains '('"),
            ("tx1(g1", "contains '('"),
            (
                "NC_000001.11(NM_000088.3)",
                "compound reference to 'NM_000088.3' on 'NC_000001.11'",
            ),
            ("tx:c.1", "contains ':'"),
            ("tx 1", "contains ' '"),
            ("tx\t1", "contains '\\t'"),
            ("tx\u{00e9}", "contains '\u{00e9}'"),
            ("", "it is empty"),
        ] {
            let mut transcript = create_test_transcript();
            transcript.id = id.to_string();
            match VcfToHgvsConverter::new(&transcript).build_accession() {
                Err(FerroError::ConversionError { msg }) => {
                    assert!(msg.contains(&format!("'{id}'")), "{id}: {msg}");
                    assert!(msg.contains(reason), "{id}: {msg}");
                }
                other => panic!("{id}: expected a refusal, got {other:?}"),
            }
        }
    }

    #[test]
    fn test_trim_common_bases_delins() {
        let (ref_t, alt_t, pre, _suf) = trim_common_bases("ATGC", "AGGG");
        assert_eq!(pre, 1); // "A" is common prefix
        assert_eq!(ref_t, "TGC");
        assert_eq!(alt_t, "GGG");
    }

    #[test]
    fn test_trim_common_bases_suffix() {
        let (ref_t, alt_t, pre, suf) = trim_common_bases("ATGC", "AGGC");
        // Common prefix "A", common suffix "GC" (2 chars)
        assert_eq!(pre, 1);
        assert_eq!(suf, 2);
        assert_eq!(ref_t, "T");
        assert_eq!(alt_t, "G");
    }

    #[test]
    fn test_trim_common_bases_identical() {
        let (ref_t, alt_t, pre, suf) = trim_common_bases("ATGC", "ATGC");
        assert_eq!(ref_t, "");
        assert_eq!(alt_t, "");
        assert_eq!(pre, 4);
        assert_eq!(suf, 0); // Suffix is found after prefix is removed
    }

    #[test]
    fn test_trim_common_bases_empty() {
        let (ref_t, alt_t, pre, suf) = trim_common_bases("", "");
        assert_eq!(ref_t, "");
        assert_eq!(alt_t, "");
        assert_eq!(pre, 0);
        assert_eq!(suf, 0);
    }

    #[test]
    fn test_hgvs_annotation_methods() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NM_000088.3:c.459A>G").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NM_000088.3".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::Select,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        assert_eq!(ann.hgvs_string(), "NM_000088.3:c.459A>G");
        assert!(ann.is_mane_select());
        assert!(!ann.is_mane_plus_clinical());
        assert!(ann.is_mane());
        assert!(!ann.is_deep_intronic());
        assert!(!ann.affects_splice_site());
        assert!(ann.intronic_impact().is_none());
        assert!(ann.intronic_so_term().is_none());
        assert!(ann.distance_from_exon().is_none());
    }

    #[test]
    fn test_hgvs_annotation_mane_plus_clinical() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NM_000088.3:c.459A>G").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NM_000088.3".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::PlusClinical,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        assert!(!ann.is_mane_select());
        assert!(ann.is_mane_plus_clinical());
        assert!(ann.is_mane());
    }

    #[test]
    fn test_hgvs_annotation_intronic() {
        use crate::convert::noncoding::IntronicConsequence;
        use crate::hgvs::parser::parse_hgvs;
        use crate::reference::transcript::IntronBoundary;

        let variant = parse_hgvs("NM_000088.3:c.100+50A>G").unwrap();
        let intron_position = IntronPosition {
            intron_number: 1,
            boundary: IntronBoundary::FivePrime,
            offset: 50,
            tx_boundary_pos: 100,
            intron_length: 1000,
        };
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NM_000088.3".to_string()),
            is_coding: true,
            is_intronic: true,
            mane_status: ManeStatus::Select,
            intron_number: Some(1),
            intron_position: Some(intron_position),
            intronic_consequence: Some(IntronicConsequence::NearSpliceSiteVariant),
        };

        assert!(!ann.is_deep_intronic());
        assert!(!ann.affects_splice_site());
        assert_eq!(ann.intronic_impact(), Some("MODIFIER"));
        assert_eq!(ann.intronic_so_term(), Some("intron_variant"));
        assert_eq!(ann.distance_from_exon(), Some(50));
    }

    #[test]
    fn test_hgvs_annotation_deep_intronic() {
        use crate::convert::noncoding::IntronicConsequence;
        use crate::hgvs::parser::parse_hgvs;
        use crate::reference::transcript::IntronBoundary;

        let variant = parse_hgvs("NM_000088.3:c.100+500A>G").unwrap();
        let intron_position = IntronPosition {
            intron_number: 1,
            boundary: IntronBoundary::FivePrime,
            offset: 500,
            tx_boundary_pos: 100,
            intron_length: 1000,
        };
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NM_000088.3".to_string()),
            is_coding: true,
            is_intronic: true,
            mane_status: ManeStatus::Select,
            intron_number: Some(1),
            intron_position: Some(intron_position),
            intronic_consequence: Some(IntronicConsequence::IntronVariant),
        };

        assert!(ann.is_deep_intronic());
        assert!(!ann.affects_splice_site());
        assert_eq!(ann.intronic_impact(), Some("MODIFIER"));
    }

    #[test]
    fn test_hgvs_annotation_affects_splice_site() {
        use crate::convert::noncoding::IntronicConsequence;
        use crate::hgvs::parser::parse_hgvs;
        use crate::reference::transcript::IntronBoundary;

        let variant = parse_hgvs("NM_000088.3:c.100+1A>G").unwrap();
        let intron_position = IntronPosition {
            intron_number: 1,
            boundary: IntronBoundary::FivePrime,
            offset: 1,
            tx_boundary_pos: 100,
            intron_length: 1000,
        };
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NM_000088.3".to_string()),
            is_coding: true,
            is_intronic: true,
            mane_status: ManeStatus::Select,
            intron_number: Some(1),
            intron_position: Some(intron_position),
            intronic_consequence: Some(IntronicConsequence::SpliceDonorVariant),
        };

        assert!(!ann.is_deep_intronic());
        assert!(ann.affects_splice_site());
        assert_eq!(ann.intronic_impact(), Some("HIGH"));
        assert_eq!(ann.intronic_so_term(), Some("splice_donor_variant"));
    }

    #[test]
    fn test_convert_genomic_only_emits_nc_accession() {
        // When the transcript carries no genomic coordinates the converter
        // falls back to the genomic-only path. It must emit a real RefSeq
        // accession (NC_000001.11), not the old NC_chr1 garbage (#804).
        let mut transcript = create_test_transcript();
        transcript.chromosome = None;
        transcript.genomic_start = None;
        transcript.genomic_end = None;
        assert!(!transcript.has_genomic_coords());

        let converter = VcfToHgvsConverter::new(&transcript);
        let vcf = VcfRecord::snv("chr1", 12345, 'A', 'G');
        let annotations = converter.convert(&vcf).unwrap();
        assert_eq!(annotations.len(), 1);
        let hgvs = annotations[0].hgvs_string();
        // The genomic-only path attaches the transcript's gene symbol, so the
        // accession renders as NC_000001.11(COL1A1). The point of the test is
        // that it is a real NC_ accession, not the old NC_chr1 garbage (#804).
        assert!(
            hgvs.starts_with("NC_000001.11"),
            "expected NC_000001.11 genomic accession, got {hgvs}"
        );
        assert!(
            !hgvs.contains("chr1"),
            "must not emit the bare chromosome name, got {hgvs}"
        );
    }

    #[test]
    fn test_vcf_to_genomic_hgvs_invalid_alt_index() {
        let vcf = VcfRecord::snv("chr1", 12345, 'A', 'G');
        let result = vcf_to_genomic_hgvs(&vcf, 1);
        assert!(result.is_err());
    }

    /// REF `é` and ALT `è` share their first byte, so trimming byte-wise
    /// would slice inside a character and panic. Each non-ASCII ALT is
    /// declined on its own, and an ASCII sibling still converts.
    #[test]
    fn test_vcf_to_genomic_hgvs_declines_non_ascii_alleles() {
        let mut vcf = VcfRecord::snv("chr1", 12345, 'A', 'G');
        vcf.reference = "\u{e9}".to_string();
        vcf.alternate = vec!["\u{e8}".to_string()];
        let err = vcf_to_genomic_hgvs(&vcf, 0).unwrap_err();
        assert!(
            err.to_string().contains("Non-ASCII reference allele"),
            "{err}"
        );

        let mut vcf = VcfRecord::snv("chr1", 12345, 'A', 'G');
        vcf.alternate = vec!["\u{e8}".to_string(), "G".to_string()];
        let err = vcf_to_genomic_hgvs(&vcf, 0).unwrap_err();
        assert!(
            err.to_string().contains("Non-ASCII alternate allele"),
            "{err}"
        );
        assert!(vcf_to_genomic_hgvs(&vcf, 1).is_ok());
    }

    #[test]
    fn test_vcf_to_genomic_hgvs_delins() {
        let mut vcf = VcfRecord::snv("chr1", 12345, 'A', 'G');
        vcf.reference = "ATG".to_string();
        vcf.alternate = vec!["GGG".to_string()];
        let variant = vcf_to_genomic_hgvs(&vcf, 0).unwrap();
        let result_str = variant.to_string();
        assert!(result_str.contains("delins"));
    }

    #[test]
    fn test_converter_deletion() {
        let transcript = create_test_transcript();
        let converter = VcfToHgvsConverter::new(&transcript);

        // Deletion at position 1050
        let vcf = VcfRecord::deletion("chr1", 1049, "ATG");
        let annotations = converter.convert(&vcf).unwrap();

        assert_eq!(annotations.len(), 1);
        let ann = &annotations[0];
        assert!(ann.is_coding);
    }

    #[test]
    fn test_converter_insertion() {
        let transcript = create_test_transcript();
        let converter = VcfToHgvsConverter::new(&transcript);

        // Insertion at position 1050
        let vcf = VcfRecord::insertion("chr1", 1049, 'A', "TG");
        let annotations = converter.convert(&vcf).unwrap();

        assert_eq!(annotations.len(), 1);
        let ann = &annotations[0];
        assert!(ann.is_coding);
    }

    #[test]
    fn test_converter_cds_start_nf_declines_c_falls_back_to_n() {
        // A coding transcript flagged cds_start_NF must NOT emit a c. annotation
        // (CDS-relative numbering is ill-defined without a confirmed start
        // codon); `ferro annotate` falls back to the transcript-native n. form,
        // consistent with `ferro project`/`ferro normalize` declining c./p./r.
        // on such transcripts (#972).
        let transcript = Transcript {
            cds_start_incomplete: true,
            ..create_test_transcript()
        };
        let converter = VcfToHgvsConverter::new(&transcript);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let ann = &converter.convert(&vcf).unwrap()[0];
        assert!(
            !ann.is_coding,
            "cds_start_NF coding transcript must not emit a c. annotation"
        );
        assert!(
            ann.hgvs_string().contains(":n."),
            "must fall back to the n. form, got {:?}",
            ann.hgvs_string()
        );

        // Guardrail: the identical transcript with the flag OFF still emits c.
        let complete = create_test_transcript();
        let ann_c = &VcfToHgvsConverter::new(&complete).convert(&vcf).unwrap()[0];
        assert!(
            ann_c.is_coding,
            "flag off must still emit the c. annotation — decline is flag-specific"
        );
    }

    #[test]
    fn test_converter_noncoding_transcript() {
        // Create a non-coding transcript
        let transcript = Transcript {
            cds_start_incomplete: false,
            id: "NR_000001.1".to_string(),
            gene_symbol: Some("NCRNA".to_string()),
            strand: Strand::Plus,
            exons: vec![
                Exon::with_genomic(1, 1, 100, 1000, 1099),
                Exon::with_genomic(2, 101, 200, 2000, 2099),
            ],
            cds_start: None, // Non-coding
            cds_end: None,
            sequence: Some("ATGC".repeat(50)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(2099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::None,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let converter = VcfToHgvsConverter::new(&transcript);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let annotations = converter.convert(&vcf).unwrap();

        assert_eq!(annotations.len(), 1);
        let ann = &annotations[0];
        assert!(!ann.is_coding);
        assert!(ann.hgvs_string().contains(":n."));
    }

    #[test]
    fn test_converter_no_genomic_coords() {
        // Create transcript without genomic coordinates
        let transcript = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            exons: vec![Exon::new(1, 1, 100), Exon::new(2, 101, 200)],
            cds_start: Some(50),
            cds_end: Some(150),
            sequence: Some("ATGC".repeat(50)),
            chromosome: None, // No genomic coords
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::Select,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let converter = VcfToHgvsConverter::new(&transcript);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let annotations = converter.convert(&vcf).unwrap();

        assert_eq!(annotations.len(), 1);
        let ann = &annotations[0];
        // Should fall back to genomic notation
        assert!(ann.hgvs_string().contains(":g."));
    }

    #[test]
    fn test_converter_multi_allele() {
        let transcript = create_test_transcript();
        let converter = VcfToHgvsConverter::new(&transcript);

        // Multi-allelic VCF record
        let mut vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        vcf.alternate = vec!["G".to_string(), "T".to_string(), "C".to_string()];

        let annotations = converter.convert(&vcf).unwrap();
        assert_eq!(annotations.len(), 3);
    }

    // ----- #2291: a range is mapped at both ends, never collapsed -----

    #[test]
    fn test_converter_range_from_exon_into_intron() {
        // Issue #2291's reproducers. Before, the intronic end was dropped and
        // the range collapsed onto its exonic end (`c.50delAAAA`,
        // `c.51delinsGT`), which parses as a shorter variant.
        let tx = create_test_transcript();
        // g.1098-1101: c.50, c.51, c.51+1, c.51+2.
        assert_converted(
            &tx,
            1097,
            "AAAAA",
            "A",
            "NC_000001.11(NM_000088.3):c.50_51+2del",
        );
        // g.1099-1100: c.51, c.51+1.
        assert_converted(
            &tx,
            1099,
            "AA",
            "GT",
            "NC_000001.11(NM_000088.3):c.51_51+1delinsGT",
        );
        // g.1090-1100.
        assert_converted(
            &tx,
            1089,
            "AAAAAAAAAAAA",
            "A",
            "NC_000001.11(NM_000088.3):c.42_51+1del",
        );

        let nc = create_noncoding_test_transcript();
        assert_converted(
            &nc,
            1097,
            "AAAAA",
            "A",
            "NC_000001.11(NM_000088.3):n.99_100+2del",
        );
        assert_converted(
            &nc,
            1099,
            "AA",
            "GT",
            "NC_000001.11(NM_000088.3):n.100_100+1delinsGT",
        );
    }

    #[test]
    fn test_converter_range_from_intron_into_exon() {
        // The direction that already worked before #2291 keeps working.
        let tx = create_test_transcript();
        // g.1996-2002: c.52-4 .. c.54.
        assert_converted(
            &tx,
            1995,
            "AAAAAAAA",
            "A",
            "NC_000001.11(NM_000088.3):c.52-4_54del",
        );
        assert_converted(
            &tx,
            1998,
            "AAA",
            "GT",
            "NC_000001.11(NM_000088.3):c.52-2_52delinsGT",
        );

        let nc = create_noncoding_test_transcript();
        assert_converted(
            &nc,
            1995,
            "AAAAAAAA",
            "A",
            "NC_000001.11(NM_000088.3):n.101-4_103del",
        );
    }

    #[test]
    fn test_converter_minus_strand_range_across_exon_intron_edge() {
        // The mirror image: on the minus strand the genomic start of a range
        // entering exon 2 from the low side is exonic and its end intronic.
        let tx = create_minus_strand_test_transcript();
        // g.2098-2101 are c.53, c.52, c.52-1, c.52-2.
        assert_converted(
            &tx,
            2097,
            "AAAAA",
            "A",
            "NC_000001.11(NM_000099.1):c.52-2_53del",
        );
        // g.2099-2100 are c.52, c.52-1; `GT` reads `AC` on the transcript.
        assert_converted(
            &tx,
            2099,
            "AA",
            "GT",
            "NC_000001.11(NM_000099.1):c.52-1_52delinsAC",
        );
        // g.2999-3000 are c.51+1, c.51 (exon 1 into intron 1, genomic start intronic).
        assert_converted(
            &tx,
            2999,
            "AA",
            "GT",
            "NC_000001.11(NM_000099.1):c.51_51+1delinsAC",
        );

        let nc = create_minus_strand_noncoding_test_transcript();
        assert_converted(
            &nc,
            2097,
            "AAAAA",
            "A",
            "NC_000001.11(NM_000099.1):n.101-2_102del",
        );
        assert_converted(
            &nc,
            2099,
            "AA",
            "GT",
            "NC_000001.11(NM_000099.1):n.101-1_101delinsAC",
        );
    }

    #[test]
    fn test_converter_range_across_utr_exon_edge() {
        // 5'UTR and 3'UTR exon edges: the UTR prefixes are kept on both ends.
        let mut tx = create_test_transcript();
        // Move the CDS so that exon 1 is all 5'UTR and exon 3 all 3'UTR.
        tx.cds_start = Some(101);
        tx.cds_end = Some(200);
        // g.1098-1101: c.-2, c.-1 (n.99, n.100), then c.-1+1, c.-1+2.
        assert_converted(
            &tx,
            1097,
            "AAAAA",
            "A",
            "NC_000001.11(NM_000088.3):c.-2_-1+2del",
        );
        // g.2098-2101: c.99, c.100, c.100+1, c.100+2.
        assert_converted(
            &tx,
            2097,
            "AAAAA",
            "A",
            "NC_000001.11(NM_000088.3):c.99_100+2del",
        );
        // g.2998-3001: c.*1-2, c.*1-1, c.*1, c.*2 (intron 2 counts back from c.*1).
        assert_converted(
            &tx,
            2997,
            "AAAAA",
            "A",
            "NC_000001.11(NM_000088.3):c.*1-2_*2del",
        );
    }

    #[test]
    fn test_converter_range_across_transcript_edge_refused() {
        // A transcript reference cannot describe bases beyond its boundaries
        // (`background/numbering.md:44`), as an SNV there is refused. Before
        // #2291 these collapsed onto their one mapped end (`c.*47del…`,
        // `c.-45del…`).
        for transcript in [create_test_transcript(), create_noncoding_test_transcript()] {
            // g.3096-3104 runs past the 3' end (g.3099).
            assert_converter_refuses(
                &transcript,
                3095,
                "AAAAAAAAAA",
                "A",
                "both ends of the deletion",
            );
            // g.996-1004 starts before the 5' end (g.1000).
            assert_converter_refuses(
                &transcript,
                995,
                "AAAAAAAAAA",
                "A",
                "both ends of the deletion",
            );
            // Two bases straddling either edge (g.3099-3100, g.999-1000):
            // refused, not collapsed onto the one mapped base (`c.*47del`).
            assert_converter_refuses(&transcript, 3098, "AAA", "A", "both ends of the deletion");
            assert_converter_refuses(&transcript, 998, "AAA", "A", "both ends of the deletion");
            // Delins at either edge.
            assert_converter_refuses(&transcript, 999, "AA", "GT", "both ends of the delins");
            assert_converter_refuses(&transcript, 3099, "AA", "GT", "both ends of the delins");
            // The SNV just outside is refused too.
            assert_converter_refuses(&transcript, 999, "A", "G", "Cannot map position");
        }
        for transcript in [
            create_minus_strand_test_transcript(),
            create_minus_strand_noncoding_test_transcript(),
        ] {
            assert_converter_refuses(
                &transcript,
                3095,
                "AAAAAAAAAA",
                "A",
                "both ends of the deletion",
            );
            assert_converter_refuses(
                &transcript,
                995,
                "AAAAAAAAAA",
                "A",
                "both ends of the deletion",
            );
            assert_converter_refuses(&transcript, 3099, "AA", "GT", "both ends of the delins");
        }
        // The refusal names the transcript and the genomic interval.
        assert_converter_refuses(
            &create_test_transcript(),
            3095,
            "AAAAAAAAAA",
            "A",
            "deletion at g.3096_3104 onto transcript NM_000088.3",
        );
        // A range lying wholly inside the transcript up to its last base converts.
        assert_converted(
            &create_test_transcript(),
            3095,
            "AAAAA",
            "A",
            "NM_000088.3:c.*47_*50del",
        );
    }

    #[test]
    fn test_converter_whole_intron_deletion() {
        use IntronicConsequence::*;

        let tx = create_test_transcript();
        // Exactly intron 1 (g.1100-1999): both ends intronic.
        let intron = "A".repeat(901);
        assert_converted(
            &tx,
            1099,
            &intron,
            "A",
            "NC_000001.11(NM_000088.3):c.51+1_52-1del",
        );
        // Intron 1 with its flanking exonic bases (g.1099-2000): both ends are
        // exonic, and the only names those two bases have are c.51 and c.52
        // (`background/numbering.md`: an exonic base carries no offset).
        let with_flanks = "A".repeat(903);
        assert_converted(&tx, 1098, &with_flanks, "A", "NM_000088.3:c.51_52del");
        // Both delete both canonical dinucleotides; the 5'-most, the donor, is
        // reported.
        for (pos, reference) in [(1099, &intron), (1098, &with_flanks)] {
            let ann = convert_one(&tx, pos, reference, "A");
            assert_eq!(
                ann.intronic_consequence,
                Some(SpliceDonorVariant),
                "{}",
                ann.hgvs_string()
            );
        }
        let ann = convert_one(&tx, 1098, &with_flanks, "A");
        assert!(!ann.is_intronic);
        assert!(ann.affects_splice_site());

        let minus = create_minus_strand_test_transcript();
        // Intron 1 is g.2100-2999 on the minus strand.
        assert_converted(
            &minus,
            2099,
            &intron,
            "A",
            "NC_000001.11(NM_000099.1):c.51+1_52-1del",
        );
        assert_converted(&minus, 2098, &with_flanks, "A", "NM_000099.1:c.51_52del");
        let ann = convert_one(&minus, 2098, &with_flanks, "A");
        assert_eq!(ann.intronic_consequence, Some(SpliceDonorVariant));
    }

    #[test]
    fn test_converter_range_splice_consequence() {
        use IntronicConsequence::*;

        // (VCF POS, REF, ALT, expected string suffix, expected consequence).
        // A range covering any canonical splice-site base (+1, +2, -2, -1) is
        // a canonical splice-site variant, whichever of its ends is reported.
        let plus = [
            // Exon into intron: covers +1, +2.
            (1097, "AAAAA", "A", "c.50_51+2del", SpliceDonorVariant),
            (1099, "AA", "GT", "c.51_51+1delinsGT", SpliceDonorVariant),
            // Intron into exon: covers -2, -1.
            (1995, "AAAAAAAA", "A", "c.52-4_54del", SpliceAcceptorVariant),
            // Inside the intron across -3/-2: the first end (-3) alone said
            // region; -2 is covered.
            (1996, "AAA", "A", "c.52-3_52-2del", SpliceAcceptorVariant),
            // Across +2/+3: the first end (+2) was already canonical.
            (1100, "AAA", "A", "c.51+2_51+3del", SpliceDonorVariant),
            // Not covering the dinucleotide: unchanged.
            (
                1101,
                "AAAA",
                "A",
                "c.51+3_51+5del",
                SpliceDonorRegionVariant,
            ),
            (
                1993,
                "AAAA",
                "A",
                "c.52-6_52-4del",
                SpliceAcceptorRegionVariant,
            ),
            // Single bases: unchanged.
            (1100, "A", "G", "c.51+1A>G", SpliceDonorVariant),
            (1997, "A", "G", "c.52-3A>G", SpliceAcceptorRegionVariant),
        ];
        let tx = create_test_transcript();
        for (pos, reference, alt, suffix, expected) in plus {
            let ann = convert_one(&tx, pos, reference, alt);
            assert_eq!(
                ann.hgvs_string(),
                format!("NC_000001.11(NM_000088.3):{suffix}")
            );
            assert!(ann.is_intronic, "{suffix}");
            assert_eq!(ann.intron_number, Some(1), "{suffix}");
            assert_eq!(ann.intronic_consequence, Some(expected), "{suffix}");
        }

        // The minus strand. Its genomic-first end is the transcript's 3' one,
        // which the one-end rule read: across +2/+3 it took +3 (region).
        let minus = [
            // g.2997-2998 are c.51+3, c.51+2.
            (2996, "AAA", "A", "c.51+2_51+3del", SpliceDonorVariant),
            // g.2098-2101: c.53 .. c.52-2.
            (2097, "AAAAA", "A", "c.52-2_53del", SpliceAcceptorVariant),
            // g.2999-3000: c.51+1, c.51.
            (2999, "AA", "GT", "c.51_51+1delinsAC", SpliceDonorVariant),
            // g.2101-2103 are c.52-4 .. c.52-2.
            (2100, "AAAA", "A", "c.52-4_52-2del", SpliceAcceptorVariant),
            // Not covering the dinucleotide: g.2994-2996 are c.51+6 .. c.51+4.
            (
                2993,
                "AAAA",
                "A",
                "c.51+4_51+6del",
                SpliceDonorRegionVariant,
            ),
        ];
        let tx = create_minus_strand_test_transcript();
        for (pos, reference, alt, suffix, expected) in minus {
            let ann = convert_one(&tx, pos, reference, alt);
            assert_eq!(
                ann.hgvs_string(),
                format!("NC_000001.11(NM_000099.1):{suffix}")
            );
            assert_eq!(ann.intronic_consequence, Some(expected), "{suffix}");
        }

        // The n. path applies the same rule.
        let nc = create_noncoding_test_transcript();
        let ann = convert_one(&nc, 1996, "AAA", "A");
        assert_eq!(
            ann.hgvs_string(),
            "NC_000001.11(NM_000088.3):n.101-3_101-2del"
        );
        assert_eq!(ann.intronic_consequence, Some(SpliceAcceptorVariant));
    }

    #[test]
    fn test_converter_range_across_an_exon_takes_the_5prime_site() {
        use IntronicConsequence::*;

        // g.1998-2101 covers intron 1's acceptor (-2, -1), all of exon 2 and
        // intron 2's donor (+1, +2). The 5'-most site, intron 1's acceptor, is
        // reported, and the intron fields name the same intron.
        let reference = "A".repeat(105);
        let plus = create_test_transcript();
        assert_converted(
            &plus,
            1997,
            &reference,
            "A",
            "NC_000001.11(NM_000088.3):c.52-2_151+2del",
        );
        let ann = convert_one(&plus, 1997, &reference, "A");
        assert_eq!(ann.intronic_consequence, Some(SpliceAcceptorVariant));
        assert_eq!(ann.intron_number, Some(1));
        assert_eq!(ann.intron_position.map(|p| p.offset), Some(-1));

        // Minus strand: g.1998-1999 are intron 2's donor (c.151+2, c.151+1)
        // and g.2100-2101 intron 1's acceptor (c.52-1, c.52-2). Intron 1 is
        // still the 5'-most, although the genomic-first end lies in intron 2.
        let minus = create_minus_strand_test_transcript();
        assert_converted(
            &minus,
            1997,
            &reference,
            "A",
            "NC_000001.11(NM_000099.1):c.52-2_151+2del",
        );
        let ann = convert_one(&minus, 1997, &reference, "A");
        assert_eq!(ann.intronic_consequence, Some(SpliceAcceptorVariant));
        assert_eq!(ann.intron_number, Some(1));
        assert_eq!(ann.intron_position.map(|p| p.offset), Some(-1));
        assert!(ann.is_intronic);

        // The n. path agrees.
        let ann = convert_one(
            &create_minus_strand_noncoding_test_transcript(),
            1997,
            &reference,
            "A",
        );
        assert_eq!(
            ann.hgvs_string(),
            "NC_000001.11(NM_000099.1):n.101-2_200+2del"
        );
        assert_eq!(ann.intronic_consequence, Some(SpliceAcceptorVariant));
        assert_eq!(ann.intron_number, Some(1));
    }

    #[test]
    fn test_converter_canonical_range_reports_the_site_nearest_the_exon() {
        use IntronicConsequence::*;

        // g.1099-1600: c.51 and 501 bases of intron 1, whose far end is nearer
        // exon 2 (c.52-400). The range deletes the donor, so its intron
        // position is the deleted donor base nearest exon 1 (+1), not -400.
        let tx = create_test_transcript();
        let reference = "A".repeat(503);
        let ann = convert_one(&tx, 1098, &reference, "A");
        assert_eq!(
            ann.hgvs_string(),
            "NC_000001.11(NM_000088.3):c.51_52-400del"
        );
        assert_eq!(ann.intronic_consequence, Some(SpliceDonorVariant));
        assert!(ann.affects_splice_site());
        assert!(ann.is_intronic);
        assert_eq!(ann.intron_number, Some(1));
        assert_eq!(ann.intron_position.map(|p| p.offset), Some(1));
        assert_eq!(ann.distance_from_exon(), Some(1));
        assert!(!ann.is_deep_intronic());

        // A range that covers no canonical base keeps its first intronic end.
        let ann = convert_one(&tx, 1101, "AAAA", "A");
        assert_eq!(ann.intron_position.map(|p| p.offset), Some(3));
    }

    /// A two-exon test transcript on `strand` with a 2-bp intron
    /// (g.1100-1101): on the plus strand exon 1 is g.1000-1099 and exon 2
    /// g.1102-1201; on the minus strand exon 1 is g.1102-1201 and exon 2
    /// g.1000-1099.
    fn create_short_intron_test_transcript(strand: Strand) -> Transcript {
        let mut transcript = create_test_transcript();
        transcript.strand = strand;
        transcript.exons = match strand {
            Strand::Minus => vec![
                Exon::with_genomic(1, 1, 100, 1102, 1201),
                Exon::with_genomic(2, 101, 200, 1000, 1099),
            ],
            _ => vec![
                Exon::with_genomic(1, 1, 100, 1000, 1099),
                Exon::with_genomic(2, 101, 200, 1102, 1201),
            ],
        };
        transcript.cds_end = Some(150);
        transcript.genomic_end = Some(1201);
        transcript
    }

    #[test]
    fn test_converter_short_intron_donor_and_acceptor() {
        use IntronicConsequence::*;

        // A base belongs to the site of its nearer boundary, as in
        // `find_intron_at_genomic`: in a 2-bp intron the 5' base is +1 (donor)
        // and the 3' base -1 (acceptor), for a single base and for a range.
        let tx = create_short_intron_test_transcript(Strand::Plus);
        for (pos, reference, alt, expected, consequence) in [
            (
                1100,
                "A",
                "G",
                "NC_000001.11(NM_000088.3):c.51+1A>G",
                SpliceDonorVariant,
            ),
            (
                1101,
                "A",
                "G",
                "NC_000001.11(NM_000088.3):c.52-1A>G",
                SpliceAcceptorVariant,
            ),
            // -1 and the first base of exon 2: only the acceptor is covered.
            (
                1100,
                "AAA",
                "A",
                "NC_000001.11(NM_000088.3):c.52-1_52del",
                SpliceAcceptorVariant,
            ),
            // c.51 and +1: only the donor.
            (
                1098,
                "AAA",
                "A",
                "NC_000001.11(NM_000088.3):c.51_51+1del",
                SpliceDonorVariant,
            ),
            // The whole intron: both sites, the 5'-most (donor) is reported.
            (
                1099,
                "AAA",
                "A",
                "NC_000001.11(NM_000088.3):c.51+1_52-1del",
                SpliceDonorVariant,
            ),
        ] {
            let ann = convert_one(&tx, pos, reference, alt);
            assert_eq!(ann.hgvs_string(), expected);
            assert_eq!(ann.intronic_consequence, Some(consequence), "{expected}");
        }

        // c.51 through c.52 deletes the whole intron. Like every deletion
        // (#2293), neither description states the deleted bases.
        let ann = convert_one(&tx, 1098, "CAAAA", "C");
        assert_eq!(ann.hgvs_string(), "NM_000088.3:c.51_52del");
        let genomic = vcf_to_genomic_hgvs(
            &VcfRecord::new(
                "NC_000001.11".to_string(),
                1098,
                "CAAAA".to_string(),
                vec!["C".to_string()],
            ),
            0,
        )
        .unwrap();
        assert_eq!(genomic.to_string(), "NC_000001.11:g.1099_1102del");

        // Minus strand: g.1101 is +1 and g.1100 is -1.
        let minus = create_short_intron_test_transcript(Strand::Minus);
        let ann = convert_one(&minus, 1100, "A", "G");
        assert_eq!(ann.hgvs_string(), "NC_000001.11(NM_000088.3):c.52-1T>C");
        assert_eq!(ann.intronic_consequence, Some(SpliceAcceptorVariant));
        let ann = convert_one(&minus, 1101, "A", "G");
        assert_eq!(ann.hgvs_string(), "NC_000001.11(NM_000088.3):c.51+1T>C");
        assert_eq!(ann.intronic_consequence, Some(SpliceDonorVariant));
    }

    #[test]
    fn test_converter_range_spanning_the_whole_transcript_refused() {
        // g.999-3100 covers the whole plus-strand transcript (g.1000-3099), so
        // neither end maps onto it.
        let reference = "A".repeat(2103);
        for transcript in [create_test_transcript(), create_noncoding_test_transcript()] {
            assert_converter_refuses(
                &transcript,
                998,
                &reference,
                "A",
                "Cannot map position g.999_3100",
            );
            assert_converter_refuses(
                &transcript,
                998,
                &reference,
                "A",
                "transcript NM_000088.3: the range spans the whole transcript",
            );
        }
        // A position outside the transcript names itself and the transcript.
        assert_converter_refuses(
            &create_test_transcript(),
            999,
            "A",
            "G",
            "Cannot map position g.999 to CDS coordinates of transcript NM_000088.3",
        );
    }

    #[test]
    fn test_converter_multi_allele_with_one_refused_allele() {
        // g.3096-3104 runs past the transcript's 3' end and is refused; its
        // sibling ALT, `A>G` at g.3095 once the shared bases are trimmed, is a
        // valid c.*46 substitution. `convert` fails the whole record on the
        // first refused allele, while `convert_each` (#2292) still converts
        // the sibling.
        let tx = create_test_transcript();
        let converter = VcfToHgvsConverter::new(&tx);
        let mut vcf = chr1_record(3095, "AAAAAAAAAA", "A");
        vcf.alternate = vec!["A".to_string(), "GAAAAAAAAA".to_string()];
        match converter.convert(&vcf) {
            Err(FerroError::ConversionError { msg }) => {
                assert!(msg.contains("both ends of the deletion"), "{msg}")
            }
            other => panic!("expected the record to be refused, got {other:?}"),
        }
        let each = converter.convert_each(&vcf);
        assert!(each[0].is_err());
        let sibling = each[1]
            .as_ref()
            .expect("the sibling ALT converts on its own");
        assert_eq!(sibling.hgvs_string(), "NM_000088.3:c.*46A>G");
    }

    #[test]
    fn test_unmapped_end_names_the_edit_kind() {
        let msg = |edit: &NaEdit| match unmapped_end(edit, "NM_1.1", 1, 2) {
            FerroError::ConversionError { msg } => msg,
            other => panic!("{other:?}"),
        };
        let deletion = NaEdit::Deletion {
            sequence: None,
            length: None,
        };
        assert!(msg(&deletion).contains("both ends of the deletion"));
        let inversion = NaEdit::Inversion {
            sequence: None,
            length: None,
        };
        assert!(
            msg(&inversion).contains("both ends of the Inversion"),
            "{}",
            msg(&inversion)
        );
    }

    // ----- #2302: which c./n. descriptions name a genomic reference -----

    fn record_on(chrom: &str, pos: u64, reference: &str, alt: &str) -> VcfRecord {
        VcfRecord::new(
            chrom.to_string(),
            pos,
            reference.to_string(),
            vec![alt.to_string()],
        )
    }

    #[test]
    fn test_ensembl_intronic_position_is_written_on_the_genomic_reference() {
        let mut tx = create_test_transcript();
        tx.id = "ENST00000000001.1".to_string();
        assert_converted(
            &tx,
            1500,
            "A",
            "G",
            "NC_000001.11(ENST00000000001.1):c.51+401A>G",
        );
        assert_converted(&tx, 1050, "A", "G", "ENST00000000001.1:c.2A>G");

        let mut nc = create_noncoding_test_transcript();
        nc.id = "ENST00000000001.1".to_string();
        assert_converted(
            &nc,
            1500,
            "A",
            "G",
            "NC_000001.11(ENST00000000001.1):n.100+401A>G",
        );
    }

    #[test]
    fn test_coding_transcript_on_the_n_axis_is_written_on_the_genomic_reference() {
        // An NM_ transcript the converter describes on `n.` (no usable CDS,
        // e.g. `cds_start_NF`) is outside W4007's scope, but its intronic
        // positions still have no place on the bare transcript.
        let nc = create_noncoding_test_transcript();
        assert_converted(
            &nc,
            1500,
            "A",
            "G",
            "NC_000001.11(NM_000088.3):n.100+401A>G",
        );
        assert_converted(&nc, 1050, "A", "G", "NM_000088.3:n.51A>G");
    }

    #[test]
    fn test_lrg_transcript_keeps_its_own_genomic_reference() {
        use crate::error_handling::{ErrorConfig, ErrorType};
        use crate::hgvs::parser::parse_hgvs_with_config;

        // An LRG transcript is annotated on its own LRG genomic sequence:
        // `background/refseq.md:49` lists `LRG_199t1:c.357+1G>A` as correct.
        // W4007 still refuses a bare intronic LRG position under strict
        // parsing; #2340 tracks exempting LRG from it. Until then this pins
        // the disagreement on purpose, on both axes, so the follow-up flips it
        // here rather than finding it by accident.
        let mut tx = create_test_transcript();
        tx.id = "LRG_1t1".to_string();
        let mut nc = create_noncoding_test_transcript();
        nc.id = "LRG_1t1".to_string();
        for (transcript, expected) in [(&tx, "LRG_1t1:c.51+401A>G"), (&nc, "LRG_1t1:n.100+401A>G")]
        {
            let emitted = convert_one(transcript, 1500, "A", "G").hgvs_string();
            assert_eq!(emitted, expected);
            let reparsed = parse_hgvs_with_config(&emitted, ErrorConfig::lenient())
                .unwrap_or_else(|e| panic!("{emitted}: {e}"));
            assert_eq!(reparsed.result.to_string(), emitted);
            assert!(
                reparsed
                    .warnings
                    .iter()
                    .any(|w| w.error_type == ErrorType::IntronicOnBareTranscript),
                "{emitted}: {:?}",
                reparsed.warnings
            );
            let refused = parse_hgvs_with_config(&emitted, ErrorConfig::strict())
                .expect_err("strict now accepts it; update this test for #2340");
            let w4007 = format!("[{}]", ErrorType::IntronicOnBareTranscript.code());
            assert!(
                matches!(&refused, FerroError::Parse { msg, .. } if msg.contains(&w4007)),
                "{emitted}: {refused}"
            );
        }
    }

    #[test]
    fn test_genomic_reference_comes_from_the_transcript_placement() {
        // The offsets are computed on the transcript's exons, so the genomic
        // reference is the transcript's build, whatever the record says.
        let mut grch37 = create_test_transcript();
        grch37.genome_build = GenomeBuild::GRCh37;
        let record = record_on("chr1", 1500, "A", "G");
        assert_converted_record(&grch37, &record, "NC_000001.10(NM_000088.3):c.51+401A>G");
        let tx = create_test_transcript();
        let record = record.with_genome_build(GenomeBuild::GRCh37);
        assert_converted_record(&tx, &record, "NC_000001.11(NM_000088.3):c.51+401A>G");

        // Any spelling of the same contig agrees with the transcript's.
        for chrom in ["1", "NC_000001.11"] {
            let record = record_on(chrom, 1500, "A", "G");
            assert_converted_record(&tx, &record, "NC_000001.11(NM_000088.3):c.51+401A>G");
        }
    }

    #[test]
    fn test_record_on_another_sequence_keeps_the_bare_form() {
        // A record on another chromosome than the transcript (or on the other
        // build's NC_ version of it) is not on the sequence the offsets were
        // computed on; no genomic reference is named for it.
        let tx = create_test_transcript();
        // A record contig with no accession of its own (an unplaced scaffold)
        // cannot be shown to be the transcript's sequence either.
        for chrom in ["chr2", "NC_000001.10", "chrUn_KI270302v1"] {
            let converter = VcfToHgvsConverter::new(&tx);
            let emitted = converter
                .convert(&record_on(chrom, 1500, "A", "G"))
                .unwrap()[0]
                .hgvs_string();
            assert_eq!(emitted, "NM_000088.3:c.51+401A>G", "{chrom}");
        }
    }

    #[test]
    fn test_refseq_genomic_contig_outside_the_alias_table_is_used_directly() {
        for chrom in [
            "NW_025791756.1",
            "NT_187361.1",
            "NC_007112.7",
            "NC_000001.10",
        ] {
            let mut tx = create_test_transcript();
            tx.chromosome = Some(chrom.to_string());
            let record = record_on(chrom, 1500, "A", "G");
            assert_converted_record(&tx, &record, &format!("{chrom}(NM_000088.3):c.51+401A>G"));
            let genomic = vcf_to_genomic_hgvs(&record, 0).unwrap();
            assert_eq!(genomic.to_string(), format!("{chrom}:g.1500A>G"));
        }
    }

    #[test]
    fn test_contig_without_a_genomic_accession_keeps_the_bare_form() {
        // No RefSeq genomic accession: neither an unversioned NC_ nor an
        // unknown name is invented into one.
        for chrom in ["NC_000001", "chrUn_KI270302v1", "scaffold_1"] {
            let mut tx = create_test_transcript();
            tx.chromosome = Some(chrom.to_string());
            let converter = VcfToHgvsConverter::new(&tx);
            let emitted = converter
                .convert(&record_on(chrom, 1500, "A", "G"))
                .unwrap()[0]
                .hgvs_string();
            assert_eq!(emitted, "NM_000088.3:c.51+401A>G", "{chrom}");
            let err = vcf_to_genomic_hgvs(&record_on(chrom, 1500, "A", "G"), 0).unwrap_err();
            assert!(
                matches!(&err, FerroError::ConversionError { msg }
                    if msg.contains("no RefSeq genomic accession")),
                "{chrom}: {err}"
            );
        }
    }

    #[test]
    fn test_transcript_on_an_unknown_build_keeps_the_bare_form() {
        // A UCSC name says nothing about the assembly without a build, so no
        // RefSeq accession is chosen for it; a contig that is itself a
        // versioned accession needs no build.
        let mut tx = create_test_transcript();
        tx.chromosome = Some("chr1".to_string());
        tx.genome_build = GenomeBuild::Unknown;
        let record = record_on("chr1", 1500, "A", "G");
        let emitted = VcfToHgvsConverter::new(&tx).convert(&record).unwrap()[0].hgvs_string();
        assert_eq!(emitted, "NM_000088.3:c.51+401A>G");

        tx.chromosome = Some("NC_000001.11".to_string());
        let record = record_on("NC_000001.11", 1500, "A", "G");
        assert_converted_record(&tx, &record, "NC_000001.11(NM_000088.3):c.51+401A>G");
    }

    #[test]
    fn test_custom_transcript_id_is_wrapped_only_when_it_reads_back_as_the_reference() {
        // An unversioned custom ID inside `NC_…(…)` parses back as a gene
        // selector on the chromosome, so it keeps the bare form rather than
        // lose the transcript as the reference.
        for id in ["CUSTOM_TX", "tx1", "gene1.t1"] {
            let mut tx = create_test_transcript();
            tx.id = id.to_string();
            let emitted = convert_one(&tx, 1500, "A", "G").hgvs_string();
            // (The fixture's gene symbol still renders as a selector.)
            assert!(!emitted.contains("NC_000001.11("), "{id}: {emitted}");
            assert!(emitted.ends_with(":c.51+401A>G"), "{id}: {emitted}");
        }
        // A versioned custom ID is read back as the transcript in genomic
        // context, so it is wrapped like any other.
        let mut tx = create_test_transcript();
        tx.id = "CUSTOM_TX.1".to_string();
        assert_converted(&tx, 1500, "A", "G", "NC_000001.11(CUSTOM_TX.1):c.51+401A>G");

        // The parser recognizes an Ensembl transcript without a version too;
        // preserving its loaded ID makes that compound reference round-trip.
        tx.id = "ENST00000000001".to_string();
        let emitted = convert_one(&tx, 1500, "A", "G").hgvs_string();
        assert_eq!(emitted, "NC_000001.11(ENST00000000001):c.51+401A>G");
        let parsed = crate::parse_hgvs(&emitted).unwrap();
        let accession = parsed.accession().unwrap();
        assert_eq!(accession.transcript_accession(), tx.id);
        assert_eq!(
            accession
                .genomic_context
                .as_ref()
                .map(|a| a.full())
                .as_deref(),
            Some("NC_000001.11")
        );
        assert_eq!(parsed.gene_symbol(), None);
        assert_eq!(parsed.to_string(), emitted);

        // Strict mode still requires a version independently of the compound
        // identity check; lenient mode warns without changing that identity.
        use crate::error_handling::{ErrorConfig, ErrorType};
        use crate::hgvs::parser::parse_hgvs_with_config;
        let lenient = parse_hgvs_with_config(&emitted, ErrorConfig::lenient()).unwrap();
        assert_eq!(lenient.result, parsed);
        assert_eq!(
            lenient
                .warnings
                .iter()
                .map(|w| w.error_type)
                .collect::<Vec<_>>(),
            vec![ErrorType::MissingVersion]
        );
        let strict = parse_hgvs_with_config(&emitted, ErrorConfig::strict()).unwrap_err();
        assert!(
            matches!(&strict, FerroError::Parse { msg, .. }
                if msg == "Accession 'ENST00000000001' is missing a version suffix"),
            "{strict}"
        );
    }

    #[test]
    fn test_versioned_refseq_genomic_names() {
        for name in [
            "NC_000001.11",
            "NT_187361.1",
            "NW_025791756.1",
            "NC_007112.7",
        ] {
            assert!(is_versioned_refseq_genomic(name), "{name}");
        }
        for name in [
            "NC_000001",
            "NC_.1",
            "NC_1.",
            "NC_1.a",
            "NG_012232.1",
            "nc_000001.11",
            "chr1",
            "NC_000001.11.1",
            // Versions the parser would not read back verbatim.
            "NC_000001.4294967296",
            "NC_000001.011",
            "NC_000001.+1",
        ] {
            assert!(!is_versioned_refseq_genomic(name), "{name}");
        }
    }
}
