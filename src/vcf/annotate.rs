//! VCF INFO field annotation
//!
//! This module provides functionality to add HGVS annotations as VCF INFO fields,
//! following conventions similar to VEP and SnpEff.

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};

use crate::effect::SpliceRegionBin;
use crate::error::FerroError;
use crate::hgvs::edit::{NaEdit, ProteinEdit};
use crate::hgvs::location::{AminoAcid, CdsPos};
use crate::hgvs::variant::HgvsVariant;
use crate::reference::loader::TranscriptDb;

use super::annotator::{AlleleFailure, MultiIsoformAnnotator};
use super::record::{encode_bare_percent, percent_encode_info_value, InfoValue, VcfRecord};
use super::to_hgvs::{variant_splice_anchor, HgvsAnnotation, SpliceAnchor};

/// The minimum `##fileformat` line `annotate-vcf` writes; newer input versions are retained.
///
/// Version 4.3 is the first that lets an INFO value carry a reserved
/// character as a `%XX` escape, and HGVS needs one: an identity such as
/// `c.2A=` contains `=`. Every INFO value this module writes is encoded with
/// [`percent_encode_info_value`].
pub const VCF_FILEFORMAT_LINE: &str = "##fileformat=VCFv4.3";

/// Encode each value and join them into one `Number=.` INFO list.
fn encoded_list(values: &[String]) -> String {
    values
        .iter()
        .map(|v| percent_encode_info_value(v))
        .collect::<Vec<_>>()
        .join(",")
}

/// Encode one `|`-separated ANN field.
///
/// Applies [`percent_encode_info_value`] and also encodes `|` as `%7C`, so a
/// value taken from an annotation file (a GFF3 `Name=A%7CB` loads as `A|B`)
/// cannot add a field and shift the ones after it. `percent_decode_info_value`
/// restores it. When an annotated file is read back, `VcfReader` keeps each
/// INFO string value as written, so the `%7C` survives a second pass.
fn encode_ann_field(value: &str) -> String {
    percent_encode_info_value(value).replace('|', "%7C")
}

/// INFO field key for coding HGVS notation
pub const INFO_HGVS_C: &str = "HGVS_C";

/// INFO field key for protein HGVS notation
pub const INFO_HGVS_P: &str = "HGVS_P";

/// INFO field key for gene symbol
pub const INFO_GENE: &str = "GENE";

/// INFO field key for consequence/effect
pub const INFO_CONSEQUENCE: &str = "CONSEQUENCE";

/// INFO field key for transcript ID
pub const INFO_TRANSCRIPT: &str = "TRANSCRIPT";

/// INFO field key for all annotations (pipe-separated)
pub const INFO_ANN: &str = "ANN";

/// Variant consequence/effect types
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Consequence {
    /// Synonymous variant (no amino acid change)
    Synonymous,
    /// Missense variant (amino acid substitution)
    Missense,
    /// Nonsense variant (introduces stop codon)
    Nonsense,
    /// Frameshift variant
    Frameshift,
    /// In-frame insertion
    InframeInsertion,
    /// In-frame deletion
    InframeDeletion,
    /// Splice site variant: changes a canonical donor or acceptor base.
    /// Written `splice_region_variant`, the same term as
    /// [`Self::SpliceRegion`]; only the `HIGH` impact separates the two, so
    /// `CONSEQUENCE` alone cannot tell them apart
    SpliceSite,
    /// Intronic variant
    Intronic,
    /// 5' UTR variant
    FivePrimeUtr,
    /// 3' UTR variant
    ThreePrimeUtr,
    /// Start codon loss
    StartLoss,
    /// Stop codon loss (read-through)
    StopLoss,
    /// Non-coding transcript variant
    NonCoding,
    /// Intergenic variant
    Intergenic,
    /// Unknown consequence
    Unknown,
    /// Splice region variant that leaves the donor and acceptor dinucleotides
    /// intact: an intronic edit inside VEP's splice region
    /// ([`crate::effect::SpliceRegionBin`]), or an insertion between an exon's
    /// last base and +1. Written `splice_region_variant` with `LOW` impact
    ///
    /// Added after v1.0.0. It is the last variant so that every variant that
    /// existed in v1.0.0 keeps its implicit discriminant.
    SpliceRegion,
}

impl Consequence {
    /// Get the SO term for this consequence
    pub fn so_term(&self) -> &'static str {
        match self {
            Consequence::Synonymous => "synonymous_variant",
            Consequence::Missense => "missense_variant",
            Consequence::Nonsense => "stop_gained",
            Consequence::Frameshift => "frameshift_variant",
            Consequence::InframeInsertion => "inframe_insertion",
            Consequence::InframeDeletion => "inframe_deletion",
            Consequence::SpliceSite => "splice_region_variant",
            Consequence::SpliceRegion => "splice_region_variant",
            Consequence::Intronic => "intron_variant",
            Consequence::FivePrimeUtr => "5_prime_UTR_variant",
            Consequence::ThreePrimeUtr => "3_prime_UTR_variant",
            Consequence::StartLoss => "start_lost",
            Consequence::StopLoss => "stop_lost",
            Consequence::NonCoding => "non_coding_transcript_variant",
            Consequence::Intergenic => "intergenic_variant",
            Consequence::Unknown => "sequence_variant",
        }
    }

    /// Get a display-friendly name
    pub fn display_name(&self) -> &'static str {
        match self {
            Consequence::Synonymous => "synonymous",
            Consequence::Missense => "missense",
            Consequence::Nonsense => "nonsense",
            Consequence::Frameshift => "frameshift",
            Consequence::InframeInsertion => "inframe_insertion",
            Consequence::InframeDeletion => "inframe_deletion",
            Consequence::SpliceSite => "splice_site",
            Consequence::SpliceRegion => "splice_region",
            Consequence::Intronic => "intronic",
            Consequence::FivePrimeUtr => "5_prime_UTR",
            Consequence::ThreePrimeUtr => "3_prime_UTR",
            Consequence::StartLoss => "start_loss",
            Consequence::StopLoss => "stop_loss",
            Consequence::NonCoding => "non_coding",
            Consequence::Intergenic => "intergenic",
            Consequence::Unknown => "unknown",
        }
    }

    /// Get the impact severity (HIGH, MODERATE, LOW, MODIFIER)
    pub fn impact(&self) -> &'static str {
        match self {
            Consequence::Nonsense
            | Consequence::Frameshift
            | Consequence::SpliceSite
            | Consequence::StartLoss
            | Consequence::StopLoss => "HIGH",
            Consequence::Missense
            | Consequence::InframeInsertion
            | Consequence::InframeDeletion => "MODERATE",
            Consequence::Synonymous | Consequence::SpliceRegion => "LOW",
            Consequence::Intronic
            | Consequence::FivePrimeUtr
            | Consequence::ThreePrimeUtr
            | Consequence::NonCoding
            | Consequence::Intergenic
            | Consequence::Unknown => "MODIFIER",
        }
    }
}

impl std::fmt::Display for Consequence {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.so_term())
    }
}

/// Extract HGVS coding notation string from annotation
fn get_hgvs_c(ann: &HgvsAnnotation) -> Option<String> {
    match &ann.variant {
        HgvsVariant::Cds(v) => Some(v.to_string()),
        _ => None,
    }
}

/// Extract HGVS genomic notation string from annotation
fn get_hgvs_g(ann: &HgvsAnnotation) -> Option<String> {
    match &ann.variant {
        HgvsVariant::Genome(v) => Some(v.to_string()),
        _ => None,
    }
}

/// The frameshift test [`determine_consequence`] applies to a coding indel: a
/// known, non-zero net length not divisible by 3.
///
/// The length is the crate-wide [`get_indel_length`](crate::python_helpers::get_indel_length),
/// which counts no `c.0` in an interval running from the 5' UTR into the CDS
/// (#2317): `c.-1_1delGT` removes two bases, so it is a frameshift, and
/// `c.-1_1delinsAC` replaces two with two, so it is not. On a minus-strand
/// transcript such an interval is what a replacement over the start codon
/// renders now that ranges run 5' to 3'.
///
/// If that length is `None`, the helper retains the pre-#2317 arithmetic
/// fallback for compatibility. This is not a correct count for spans that
/// need transcript structure. The caller rejects exact CDS-to-3'UTR crossings
/// before consulting this helper, so those edits receive no frame call.
fn annotate_is_frameshift(variant: &HgvsVariant) -> bool {
    let len = crate::python_helpers::get_indel_length(variant)
        .or_else(|| crate::python_helpers::get_indel_length_base_arithmetic(variant));
    matches!(len, Some(len) if len != 0 && len % 3 != 0)
}

/// Possible numeric regions (5' UTR, CDS, 3' UTR). Special markers need
/// reference context instead; they are not numeric unknowns.
fn possible_cds_regions(pos: &CdsPos) -> Option<(bool, bool, bool)> {
    use crate::hgvs::parser::position::{OFFSET_UNKNOWN_NEGATIVE, OFFSET_UNKNOWN_POSITIVE};

    if pos.special.is_some() {
        return None;
    }
    if pos.is_unknown() {
        return Some((true, true, true));
    }
    let utr5 = !pos.utr3 && pos.base < 0;
    let coding = !pos.utr3 && !utr5;
    // Unknown offsets are unbounded in their indicated direction, not confined
    // to an intron (recommendations/DNA/deletion.md:82).
    Some(match pos.offset {
        Some(OFFSET_UNKNOWN_POSITIVE) => (utr5, utr5 || coding, true),
        Some(OFFSET_UNKNOWN_NEGATIVE) => (true, coding || pos.utr3, pos.utr3),
        _ => (utr5, coding, pos.utr3),
    })
}

/// Whether a span-reading edit needs reference context: either it may cross
/// the stop codon, or a special marker's numeric position is unresolved.
fn span_needs_reference_context(v: &crate::hgvs::variant::CdsVariant) -> bool {
    if !matches!(
        v.loc_edit.edit.inner(),
        Some(
            NaEdit::Deletion { .. }
                | NaEdit::NPaddedDeletion { .. }
                | NaEdit::Delins { .. }
                | NaEdit::Duplication { .. }
                | NaEdit::DupIns { .. }
        )
    ) {
        return false;
    }
    use crate::hgvs::interval::UncertainBoundary;
    let (mut before_stop, mut after_stop, mut unresolved_special) = (false, false, false);
    let mut include_limit = |pos: &crate::hgvs::uncertainty::Mu<CdsPos>| {
        // Both unknown encodings can reach every numeric region. Do not drop
        // a numeric companion when another limit needs reference context.
        match pos
            .inner()
            .map_or(Some((true, true, true)), possible_cds_regions)
        {
            Some((utr5, coding, utr3)) => {
                before_stop |= utr5 || coding;
                after_stop |= utr3;
            }
            None => unresolved_special = true,
        }
    };
    let location = &v.loc_edit.location;
    for boundary in [&location.start, &location.end] {
        match boundary {
            UncertainBoundary::Single(pos) => include_limit(pos),
            UncertainBoundary::Range { start, end } => {
                include_limit(start);
                include_limit(end);
            }
        }
    }
    unresolved_special || (before_stop && after_stop)
}

/// The splice class of an annotation, or `None` when the annotation is not
/// intronic and covers no canonical splice-site base. The HGVS string is never
/// read.
///
/// - The converter's typed [`HgvsAnnotation::intronic_consequence`] decides
///   whether the edit changes a canonical donor or acceptor base, and that is
///   [`Consequence::SpliceSite`] (`HIGH`). The converter tests a range on its
///   genomic interval, so this includes a range with both ends exonic that
///   deletes a whole intron, which is not intronic.
/// - Any other intronic edit is placed on VEP's splice-region ladder,
///   [`SpliceRegionBin`], at the base that stands for it
///   (`to_hgvs::edit_splice_anchor`): a range's end nearest the exon, so the
///   same `c.` range gets the same class on both strands, or an insertion's
///   flank farther from the exon. Inside the splice region it is
///   [`Consequence::SpliceRegion`] (`LOW`), as is an insertion between an
///   exon's terminal base and the intron, which leaves the dinucleotide intact
///   (`c.51_51+1insT`). Beyond it, it is [`Consequence::Intronic`]
///   (`MODIFIER`).
/// - An intronic annotation with no typed call is [`Consequence::Intronic`]:
///   an identity, which changes nothing, or an offset written `+?` / `-?`,
///   which states no distance.
///
/// The same holds on coding and non-coding transcripts, and in a 5' or 3'
/// UTR intron.
fn splice_consequence(ann: &HgvsAnnotation) -> Option<Consequence> {
    match ann.intronic_consequence {
        Some(typed) if typed.affects_canonical_splice_site() => {
            return Some(Consequence::SpliceSite)
        }
        _ if !ann.is_intronic => return None,
        None => return Some(Consequence::Intronic),
        Some(_) => {}
    }
    Some(match variant_splice_anchor(&ann.variant) {
        Some(SpliceAnchor::ExonEdgeInsertion) => Consequence::SpliceRegion,
        Some(SpliceAnchor::Offset(offset)) => match SpliceRegionBin::from_offset(offset) {
            // The typed call above is the authority on the canonical site; an
            // anchor this close that it did not call canonical is still
            // within the splice region.
            SpliceRegionBin::Canonical | SpliceRegionBin::Region => Consequence::SpliceRegion,
            SpliceRegionBin::Intron => Consequence::Intronic,
        },
        None => Consequence::Intronic,
    })
}

/// Determine the consequence from an HGVS annotation
///
/// An intronic annotation, or one covering a canonical splice-site base, is
/// classified by [`splice_consequence`], on a coding or a non-coding
/// transcript alike.
pub fn determine_consequence(ann: &HgvsAnnotation) -> Consequence {
    if let Some(consequence) = splice_consequence(ann) {
        return consequence;
    }

    if !ann.is_coding {
        return Consequence::NonCoding;
    }

    // Classify a UTR edit from its typed endpoints, not the HGVS string. An
    // edit is in the 5' UTR only if both ends are upstream of c.1: one that
    // also covers c.1 changes a coding base (`c.-1_1delGT`, which a
    // minus-strand deletion over the start codon renders now that its
    // interval runs 5' to 3'), so it goes on to the edit classifiers below.
    // The 3' UTR likewise needs both ends past the stop codon. An insertion
    // names the two bases it falls between, so one flank in a UTR is enough:
    // `c.-1_1insT` sits before c.1 and `c.302_*1insT` after the stop codon's
    // last base, and either leaves the coding sequence intact.
    // Any other edit needs both boundaries wholly in the same UTR. A ranged
    // boundary qualifies only when both limits are known wholly in that UTR; the
    // other boundary cannot decide an unknown or mixed-zone range by itself.
    if let HgvsVariant::Cds(v) = &ann.variant {
        let location = &v.loc_edit.location;
        let (start, end) = (location.start.inner(), location.end.inner());
        let insertion = matches!(v.loc_edit.edit.inner(), Some(NaEdit::Insertion { .. }));
        let in_utr = |in_region: fn(&CdsPos) -> bool| {
            if insertion {
                [start, end].into_iter().flatten().any(in_region)
            } else {
                use crate::hgvs::interval::UncertainBoundary;
                let known_in_region = |pos: &crate::hgvs::uncertainty::Mu<CdsPos>| {
                    pos.inner().is_some_and(|p| {
                        in_region(p)
                            && matches!(
                                possible_cds_regions(p),
                                Some((true, false, false) | (false, false, true))
                            )
                    })
                };
                [&location.start, &location.end]
                    .into_iter()
                    .all(|boundary| match boundary {
                        UncertainBoundary::Single(pos) => known_in_region(pos),
                        UncertainBoundary::Range { start, end } => {
                            known_in_region(start) && known_in_region(end)
                        }
                    })
            }
        };
        if in_utr(|p| p.special.is_none() && !p.utr3 && p.base < 0) {
            return Consequence::FivePrimeUtr;
        }
        if in_utr(|p| p.special.is_none() && p.utr3) {
            return Consequence::ThreePrimeUtr;
        }
    }

    // Look at the edit type from the variant
    match &ann.variant {
        HgvsVariant::Cds(v) => {
            // Classify the coding indel by matching the parsed `NaEdit` enum
            // directly, then split each indel category into frameshift vs
            // in-frame with `annotate_is_frameshift` (net indel length known,
            // nonzero, and not divisible by 3; the crate-wide `is_frameshift`
            // rule with the span corrected for the missing `c.0`). The prior
            // implementation matched substrings on the `Debug` rendering of the
            // edit, which never emitted `Frameshift` (length was never checked)
            // and was order-dependent and brittle — the same anti-pattern that
            // caused the protein-arm bug fixed in #228.
            //
            // `annotate_is_frameshift` reads the crate-wide length and falls
            // back to the pre-#2317 span arithmetic only where that length
            // needs the transcript structure; see its doc.
            //
            // The length is `None` when the net length is non-deterministic
            // (uncertain/ranged inserted length, named/reference insertion,
            // N-padded deletion). The flag is then `false`, so the variant stays in
            // its in-frame category rather than being asserted a frameshift —
            // the conservative choice, since we never claim a frameshift we
            // cannot prove.
            //
            // The edit is wrapped in `Mu<NaEdit>` (predicted-vs-confirmed paren
            // distinction); classification is identical for both, so we unwrap
            // and dispatch on the inner edit. `Mu::Unknown` (a `c.?` shape) and
            // non-indel edits (substitution, inversion, repeat, conversion,
            // etc.) have no frame change we can classify here without protein
            // prediction, so they fall through to `Unknown`.
            //
            // A span from `c.N` to `c.*M` across the stop codon has no
            // length the annotation can read: `*M` counts from the end of the
            // CDS, whose length is not carried here, so `end - start + 1` on
            // the raw numbers is meaningless (`c.302_*1` would read as -300).
            // A deletion, delins or duplication over such a span (one that
            // reads the span for its length) is not given a frame call.
            // Special markers also need reference context before a span can
            // support a frame call.
            // An insertion's length is its inserted sequence; one between
            // the stop codon and the 3' UTR was classified above.
            if span_needs_reference_context(v) {
                return Consequence::Unknown;
            }
            match v.loc_edit.edit.inner() {
                Some(NaEdit::Insertion { .. }) | Some(NaEdit::BreakpointInsertion { .. }) => {
                    if annotate_is_frameshift(&ann.variant) {
                        Consequence::Frameshift
                    } else {
                        Consequence::InframeInsertion
                    }
                }
                Some(NaEdit::Deletion { .. }) | Some(NaEdit::NPaddedDeletion { .. }) => {
                    if annotate_is_frameshift(&ann.variant) {
                        Consequence::Frameshift
                    } else {
                        Consequence::InframeDeletion
                    }
                }
                // A delins is a replacement; its net length is
                // `inserted_len - deleted_interval_span` (the span is read from
                // the interval positions, not the edit's `deleted_length`
                // field). In-frame net lengths (0 or a
                // multiple of 3) keep the pre-existing delins→InframeDeletion
                // convention (a delins is bucketed under deletion).
                Some(NaEdit::Delins { .. }) => {
                    if annotate_is_frameshift(&ann.variant) {
                        Consequence::Frameshift
                    } else {
                        Consequence::InframeDeletion
                    }
                }
                // A duplication is an insertion of the copied span; a
                // non-standard dup-ins additionally inserts a sequence, so its
                // net length is the duplicated span plus the inserted length.
                // Both have deterministic net lengths when the span is known, so
                // the frameshift branch is live for each (a non-3n net length
                // yields `Frameshift`). Previously `dup` fell through to
                // `Unknown`; classifying it here is a strict improvement.
                Some(NaEdit::Duplication { .. }) | Some(NaEdit::DupIns { .. }) => {
                    if annotate_is_frameshift(&ann.variant) {
                        Consequence::Frameshift
                    } else {
                        Consequence::InframeInsertion
                    }
                }
                // Substitution, inversion, identity, repeat, conversion, etc.:
                // no classifiable frame change without protein prediction.
                _ => Consequence::Unknown,
            }
        }
        HgvsVariant::Genome(_) => Consequence::Unknown,
        HgvsVariant::Tx(_) => Consequence::NonCoding,
        HgvsVariant::Rna(_) => Consequence::NonCoding,
        HgvsVariant::Protein(v) => {
            // Classify by the parsed `ProteinEdit` enum variant directly.
            // The prior implementation matched substrings on the Debug
            // format of the edit and on the raw HGVS string, which
            // mis-fired on stop-loss extensions like
            // `p.Ter315TyrextTer10` whose HGVS text contains `Ter`
            // (both in the start position and, post-#225, in the
            // canonical `Ter{count}` extension suffix). Issue #228.
            //
            // The edit is wrapped in `Mu<ProteinEdit>` to carry the
            // predicted-vs-confirmed paren distinction; classification
            // is the same for both, so we unwrap and dispatch on the
            // inner edit. `Mu::Unknown` (a `p.?` shape) has no
            // classifiable structure and falls through to `Unknown`.
            match v.loc_edit.edit.inner() {
                Some(ProteinEdit::Frameshift { .. }) => Consequence::Frameshift,
                Some(ProteinEdit::Extension { .. }) => Consequence::StopLoss,
                Some(ProteinEdit::Substitution { alternative, .. })
                    if *alternative == AminoAcid::Ter =>
                {
                    Consequence::Nonsense
                }
                Some(ProteinEdit::Substitution { .. }) => Consequence::Missense,
                // An insertion that carries a translation stop (`insTer<n>` /
                // `ins*<n>`, or a literal ending in `Ter`) introduces a
                // premature stop — nonsense, not a plain in-frame insertion.
                Some(ProteinEdit::Insertion { sequence }) if sequence.introduces_stop() => {
                    Consequence::Nonsense
                }
                Some(ProteinEdit::Insertion { .. }) => Consequence::InframeInsertion,
                // A delins whose inserted sequence ends in a stop
                // (`delinsLeuTer`) truncates the protein — nonsense, mirroring
                // the stop-carrying insertion arm above.
                Some(ProteinEdit::Delins { sequence }) if sequence.ends_with_stop() => {
                    Consequence::Nonsense
                }
                Some(ProteinEdit::Deletion { .. }) | Some(ProteinEdit::Delins { .. }) => {
                    Consequence::InframeDeletion
                }
                _ => Consequence::Unknown,
            }
        }
        HgvsVariant::Mt(_) => Consequence::Unknown,
        HgvsVariant::Circular(_) => Consequence::Unknown,
        HgvsVariant::RnaFusion(_) => Consequence::Unknown, // Fusion transcripts - complex structural consequence
        HgvsVariant::GenomeRing(_) => Consequence::Unknown, // Ring chromosome - complex structural consequence
        HgvsVariant::Supernumerary(_) => Consequence::Unknown, // Supernumerary chromosome - complex structural consequence
        HgvsVariant::Allele(_) => Consequence::Unknown,
        HgvsVariant::NullAllele | HgvsVariant::UnknownAllele => Consequence::Unknown,
    }
}

/// VCF annotator that adds INFO fields
pub struct VcfAnnotator<'a> {
    /// Transcript database
    db: &'a TranscriptDb,
    /// Whether to include all transcripts
    include_all_transcripts: bool,
    /// Whether to use VEP-style ANN field
    use_ann_field: bool,
}

impl<'a> VcfAnnotator<'a> {
    /// Create a new VCF annotator
    pub fn new(db: &'a TranscriptDb) -> Self {
        Self {
            db,
            include_all_transcripts: true,
            use_ann_field: false,
        }
    }

    /// Configure whether to include all transcripts
    ///
    /// When `false`, the separate INFO fields carry only the first
    /// transcript's annotation of each ALT. The `ANN` field always carries
    /// every annotation.
    pub fn include_all_transcripts(mut self, include: bool) -> Self {
        self.include_all_transcripts = include;
        self
    }

    /// Configure whether to use VEP-style ANN field
    pub fn use_ann_field(mut self, use_ann: bool) -> Self {
        self.use_ann_field = use_ann;
        self
    }

    /// Annotate a VCF record with INFO fields
    ///
    /// A literal ALT that cannot be converted is omitted and the record's
    /// other ALTs are still annotated; reserved ALTs (`*`, `<NON_REF>`, …; see
    /// [`is_reserved_allele`](super::is_reserved_allele)) are skipped. Nothing
    /// in the returned record says which ALTs were omitted: use
    /// [`annotate_into_with_failures`](Self::annotate_into_with_failures) for
    /// that.
    pub fn annotate(&self, vcf: &VcfRecord) -> Result<VcfRecord, FerroError> {
        let mut annotated = vcf.clone();
        self.annotate_into(&mut annotated)?;
        Ok(annotated)
    }

    /// Annotate a VCF record in place, adding HGVS INFO fields.
    ///
    /// Identical in effect to [`annotate`](Self::annotate) but mutates `vcf`
    /// directly instead of cloning it, so callers that own the record (the CLI,
    /// which discards it after writing) avoid a per-record clone of the whole
    /// record — chrom/ref/alt/id strings plus the INFO map. Records with no
    /// overlapping transcript are left untouched (and pay no allocation).
    ///
    /// A literal alternate allele that cannot be converted is left out and the
    /// record's other alleles are still annotated; reserved ALTs (`*`,
    /// `<NON_REF>`, a symbolic `<DEL>`, breakends; see
    /// [`is_reserved_allele`](super::is_reserved_allele)) are skipped. Use
    /// [`annotate_into_with_failures`](Self::annotate_into_with_failures) to
    /// learn which literal alleles were left out.
    pub fn annotate_into(&self, vcf: &mut VcfRecord) -> Result<(), FerroError> {
        self.annotate_into_with_failures(vcf).map(|_| ())
    }

    /// Annotate a VCF record in place, returning the alleles that could not be
    /// annotated.
    ///
    /// Same effect on `vcf` as [`annotate_into`](Self::annotate_into). Each
    /// returned [`AlleleFailure`] names a literal (allele, transcript) pair that
    /// could not be converted; the INFO fields carry the annotations of every
    /// allele that did convert (#2292). Reserved ALTs are skipped and are not
    /// returned as failures.
    ///
    /// A failed allele is **omitted** from the INFO fields rather than written
    /// as a `.` placeholder. None of the fields is `Number=A`: each is
    /// `Number=.`, a de-duplicated list across every (transcript, allele)
    /// pair (`GENE`, `TRANSCRIPT` and `CONSEQUENCE` are sets), so a value's
    /// position does not identify an allele and a placeholder would be read as
    /// an annotation value without saying which allele it stood for. With
    /// [`use_ann_field`](Self::use_ann_field), each `ANN` entry's Allele
    /// subfield names the ALT it was computed from.
    pub fn annotate_into_with_failures(
        &self,
        vcf: &mut VcfRecord,
    ) -> Result<Vec<AlleleFailure>, FerroError> {
        let annotator = MultiIsoformAnnotator::new(self.db);
        // `result` is owned (does not borrow `vcf`), so we can mutate `vcf`
        // below without a borrow conflict.
        let detailed = annotator.annotate_detailed(vcf)?;
        let (result, failures) = (detailed.result, detailed.failures);

        if result.annotations.is_empty() {
            return Ok(failures);
        }

        if self.use_ann_field {
            // Build VEP/SnpEff-style ANN field. Now that a record can be
            // partly annotated, entries are no longer one per ALT in order, so
            // the Allele subfield names the ALT each entry came from.
            let ann_values: Vec<String> = result
                .annotations
                .iter()
                .zip(&detailed.alt_indices)
                .map(|(ann, &alt_index)| self.build_ann_value(ann, &vcf.alternate[alt_index]))
                .collect();

            vcf.info.insert(
                INFO_ANN.to_string(),
                InfoValue::String(ann_values.join(",")),
            );
        } else {
            // Use separate INFO fields
            self.add_info_fields(vcf, &result.annotations, &detailed.alt_indices);
        }

        Ok(failures)
    }

    /// Add individual INFO fields from annotations
    ///
    /// `alt_indices[i]` is the ALT that `annotations[i]` was computed from.
    /// Without [`include_all_transcripts`](Self::include_all_transcripts), each
    /// ALT contributes only its first annotation, so every converted ALT is
    /// still represented.
    fn add_info_fields(
        &self,
        vcf: &mut VcfRecord,
        annotations: &[HgvsAnnotation],
        alt_indices: &[usize],
    ) {
        // Collect values for each field
        let mut genes: Vec<String> = Vec::new();
        let mut hgvs_c: Vec<String> = Vec::new();
        let mut consequences: Vec<String> = Vec::new();
        let mut transcripts: Vec<String> = Vec::new();

        let mut seen_alts: Vec<usize> = Vec::new();
        for (ann, &alt_index) in annotations.iter().zip(alt_indices) {
            // Only the first annotation of each ALT if not including all
            if !self.include_all_transcripts {
                if seen_alts.contains(&alt_index) {
                    continue;
                }
                seen_alts.push(alt_index);
            }

            // Gene
            if let Some(ref gene) = ann.gene_symbol {
                if !genes.contains(gene) {
                    genes.push(gene.clone());
                }
            }

            // HGVS coding (or other if not coding)
            if let Some(c) = get_hgvs_c(ann) {
                if !hgvs_c.contains(&c) {
                    hgvs_c.push(c);
                }
            } else if let Some(g) = get_hgvs_g(ann) {
                if !hgvs_c.contains(&g) {
                    hgvs_c.push(g);
                }
            } else {
                let s = ann.hgvs_string();
                if !hgvs_c.contains(&s) {
                    hgvs_c.push(s);
                }
            }

            // Transcript
            if let Some(ref tx) = ann.transcript_accession {
                if !transcripts.contains(tx) {
                    transcripts.push(tx.clone());
                }
            }

            // Consequence
            let consequence = determine_consequence(ann);
            let cons_str = consequence.so_term().to_string();
            if !consequences.contains(&cons_str) {
                consequences.push(cons_str);
            }
        }

        // Add non-empty fields
        if !genes.is_empty() {
            vcf.info.insert(
                INFO_GENE.to_string(),
                InfoValue::String(encoded_list(&genes)),
            );
        }

        if !hgvs_c.is_empty() {
            vcf.info.insert(
                INFO_HGVS_C.to_string(),
                InfoValue::String(encoded_list(&hgvs_c)),
            );
        }

        if !transcripts.is_empty() {
            vcf.info.insert(
                INFO_TRANSCRIPT.to_string(),
                InfoValue::String(encoded_list(&transcripts)),
            );
        }

        if !consequences.is_empty() {
            vcf.info.insert(
                INFO_CONSEQUENCE.to_string(),
                InfoValue::String(encoded_list(&consequences)),
            );
        }
    }

    /// Build a VEP/SnpEff-style ANN value
    fn build_ann_value(&self, ann: &HgvsAnnotation, allele: &str) -> String {
        // Format: Allele|Consequence|IMPACT|Gene|Gene_ID|Feature_Type|Feature|Biotype|HGVS.c|HGVS.p|...
        let consequence = determine_consequence(ann);
        let gene = ann.gene_symbol.as_deref().unwrap_or("");
        let transcript = ann.transcript_accession.as_deref().unwrap_or("");
        let hgvs = ann.hgvs_string();
        let biotype = if ann.is_coding {
            "protein_coding"
        } else {
            "processed_transcript"
        };

        // Each `|`-separated field is encoded on its own, so the `|`
        // separators, and the `,` between entries, stay literal.
        format!(
            "{}|{}|{}|{}||transcript|{}|{}|{}|",
            encode_ann_field(allele),
            encode_ann_field(consequence.so_term()),
            encode_ann_field(consequence.impact()),
            encode_ann_field(gene),
            encode_ann_field(transcript),
            biotype,
            encode_ann_field(&hgvs),
        )
    }

    /// Annotate multiple records
    ///
    /// Each record is annotated as by [`annotate`](Self::annotate): an
    /// unconvertible ALT is omitted without being reported.
    pub fn annotate_batch(&self, records: &[VcfRecord]) -> Vec<Result<VcfRecord, FerroError>> {
        records.iter().map(|vcf| self.annotate(vcf)).collect()
    }
}

/// Whether `line` is an input `##INFO` definition for one of the fields
/// [`generate_info_header_lines`] defines.
///
/// A writer that passes the input's header through drops these, because the
/// generated definitions are written as well and a second definition of the
/// same ID makes the header invalid (noodles rejects it as
/// `DuplicateInfoId`).
pub fn is_annotation_info_header_line(line: &str) -> bool {
    structured_header_id(line, "##INFO=<").is_some_and(|id| ANNOTATION_INFO_KEYS.contains(&id))
}

/// Read the ID attribute without mistaking quoted description text for an ID.
fn structured_header_id<'a>(line: &'a str, prefix: &str) -> Option<&'a str> {
    let attributes = line.strip_prefix(prefix)?.strip_suffix('>')?;
    // A comma or an apparent ID inside a quoted description is not an attribute.
    let (mut quoted, mut escaped, mut start) = (false, false, 0);
    for (end, c) in attributes
        .char_indices()
        .chain(std::iter::once((attributes.len(), ',')))
    {
        if escaped {
            escaped = false;
        } else if quoted && c == '\\' {
            escaped = true;
        } else if c == '"' {
            quoted = !quoted;
        } else if c == ',' && !quoted {
            if let Some(id) = attributes[start..end].trim().strip_prefix("ID=") {
                return Some(id.trim_matches('"'));
            }
            start = end + 1;
        }
    }
    None
}

/// GP changed from Phred-scaled posteriors (VCF 4.2, Genotype fields) to
/// probabilities in [0, 1] (VCF 4.3, Genotype fields). Refuse rather than relabel
/// or transform those values when upgrading a declared pre-4.3 input.
const UNSUPPORTED_GP_UPGRADE: &str =
    "cannot upgrade pre-4.3 VCF with FORMAT GP to VCF 4.3+: GP changed from Phred-scaled posteriors to probabilities; convert the input explicitly first";

const FIXED_VCF_COLUMN_LABELS: [&str; 8] = [
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
];
const MIN_VCF_COLUMNS: usize = FIXED_VCF_COLUMN_LABELS.len();

fn undersized_vcf_header_error(columns: usize) -> Option<String> {
    (columns < MIN_VCF_COLUMNS).then(|| {
        format!("VCF #CHROM header declares {columns} columns; at least {MIN_VCF_COLUMNS} fixed columns are required")
    })
}

/// Prepare a data line for annotation under a VCF 4.3+ output header.
///
/// Refuses FORMAT `GP` in declared pre-4.3 input, even if its values are missing
/// or undeclared in the header. Trailing CR on an inspected FORMAT key cannot
/// bypass this refusal; the line itself is not repaired. Call before parsing or
/// applying a skip/fallback policy: an incompatible upgrade is not a failed
/// annotation to skip.
/// Pads short rows with `.` to `columns` (at least eight), without truncating
/// wider rows. Pass the input `#CHROM` width, or eight for headerless input.
/// Lines whose first five columns are malformed still need the caller's usual
/// parse-error handling; this helper does not validate those columns.
///
/// Use [`write_annotated_vcf_header`] too: it rejects old GP declarations even
/// without data records. Neither helper transforms genotype probabilities.
/// Headerless input uses [`super::input_vcf_version`]'s 4.3 default.
pub fn prepare_vcf_annotation_line(
    line: &str,
    input_version: (u32, u32),
    columns: usize,
) -> Result<Cow<'_, str>, FerroError> {
    if input_version < (4, 3)
        && line.split('\t').nth(8).is_some_and(|format| {
            format
                .split(':')
                .any(|key| key.trim_end_matches('\r') == "GP")
        })
    {
        return Err(FerroError::ConversionError {
            msg: UNSUPPORTED_GP_UPGRADE.to_string(),
        });
    }
    let missing = columns
        .max(MIN_VCF_COLUMNS)
        .saturating_sub(line.split('\t').count());
    if missing == 0 {
        Ok(Cow::Borrowed(line))
    } else {
        Ok(Cow::Owned(format!("{line}{}", "\t.".repeat(missing))))
    }
}

/// Reject an undersized explicit `#CHROM` width or a data line wider than it.
///
/// `columns` is the header's width, or `None` for headerless input, whose rows
/// may have different widths. Short rows are accepted for later padding by
/// [`prepare_vcf_annotation_line`]. A mismatch is a parse error for the caller's
/// malformed-row policy, not an incompatible-version upgrade.
pub fn validate_vcf_header_width(line: &str, columns: Option<usize>) -> Result<(), FerroError> {
    if let Some(columns) = columns {
        if let Some(msg) = undersized_vcf_header_error(columns) {
            return Err(FerroError::Parse {
                msg,
                pos: 0,
                diagnostic: None,
            });
        }
        let actual = line.split('\t').count();
        if actual > columns {
            return Err(FerroError::Parse {
                msg: format!("VCF row has {actual} columns but #CHROM declares {columns}"),
                pos: 0,
                diagnostic: None,
            });
        }
    }
    Ok(())
}

/// The INFO keys the annotator writes, which [`generate_info_header_lines`]
/// defines: a writer that adds the generated definitions treats every one of
/// these keys in its input as its own.
pub(crate) const ANNOTATION_INFO_KEYS: [&str; 6] = [
    INFO_HGVS_C,
    INFO_HGVS_P,
    INFO_GENE,
    INFO_CONSEQUENCE,
    INFO_TRANSCRIPT,
    INFO_ANN,
];

/// Whether `annotate-vcf` and
/// [`BatchProcessor::process_stream`](super::BatchProcessor::process_stream)
/// copy an input header line to their output.
///
/// The input's `##fileformat=` line is replaced by the selected output version,
/// and its definitions of the annotation INFO fields by
/// [`generate_info_header_lines`], rather than repeated.
fn is_passthrough_header_line(line: &str) -> bool {
    !line.starts_with("##fileformat=") && !is_annotation_info_header_line(line)
}

/// Write the header of an annotated VCF: its selected fileformat first, as
/// VCF requires, then the annotation INFO definitions
/// ([`generate_info_header_lines`]), then the input's `header_lines` (the
/// lines [`read_header_lines`](super::read_header_lines) returns), its
/// `#CHROM` line included, less its own `##fileformat=` line and any definition of
/// the annotation INFO fields.
///
/// The output is at least VCF 4.3 because annotation values are percent-encoded.
/// A newer declared input version is retained. Selection uses that declaration,
/// not data-line features: leading GT phase markers are passed through without
/// inferring a newer version. Headerless input defaults to 4.3; callers using
/// newer genotype syntax must supply a compatible declaration. Passthrough is
/// not validation of every genotype feature against the selected version.
/// Rejects declared pre-4.3 input defining FORMAT `GP` before writing anything,
/// because GP's scale changed in 4.3. Attribute order and quoted IDs are accepted;
/// apparent IDs inside descriptions are ignored. Also prepare each data line with
/// [`prepare_vcf_annotation_line`] to reject undeclared old GP and pad samples.
/// Each single-`#` header line must contain the eight fixed labels in order,
/// followed by `FORMAT` if a ninth column is present and unique, nonempty sample IDs
/// after that. Invalid labels, undersized headers and empty or duplicate sample IDs
/// are rejected before any output is written. Valid sample names and opaque metadata
/// remain unchanged.
/// Header-less input gets no `#CHROM` line: the number of sample columns is
/// not known until the first data line, and the header is written before it.
pub fn write_annotated_vcf_header<W: std::io::Write + ?Sized, S: AsRef<str>>(
    writer: &mut W,
    header_lines: &[S],
) -> std::io::Result<()> {
    let input_version = super::parser::input_vcf_version(header_lines);
    if input_version < (4, 3)
        && header_lines
            .iter()
            .any(|line| structured_header_id(line.as_ref(), "##FORMAT=<") == Some("GP"))
    {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            UNSUPPORTED_GP_UPGRADE,
        ));
    }
    for line in header_lines {
        let line = line.as_ref();
        if line.starts_with('#') && !line.starts_with("##") {
            let columns: Vec<_> = line.split('\t').collect();
            if let Some(message) = undersized_vcf_header_error(columns.len()) {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    message,
                ));
            }
            if columns[..MIN_VCF_COLUMNS] != FIXED_VCF_COLUMN_LABELS[..] {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    "Invalid VCF #CHROM header: fixed labels must be #CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO",
                ));
            }
            if columns
                .get(MIN_VCF_COLUMNS)
                .is_some_and(|column| *column != "FORMAT")
            {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    "Invalid VCF #CHROM header: ninth column must be FORMAT",
                ));
            }
            let mut samples = HashSet::new();
            for sample in columns.iter().skip(MIN_VCF_COLUMNS + 1) {
                if sample.is_empty() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        "Invalid VCF #CHROM header: empty sample ID",
                    ));
                }
                if !samples.insert(*sample) {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        "Invalid VCF #CHROM header: duplicate sample IDs",
                    ));
                }
            }
        }
    }
    let (major, minor) = input_version.max((4, 3));
    writeln!(writer, "##fileformat=VCFv{major}.{minor}")?;
    for line in generate_info_header_lines() {
        writeln!(writer, "{}", line)?;
    }
    for line in header_lines {
        let line = line.as_ref();
        if is_passthrough_header_line(line) {
            writeln!(writer, "{}", line)?;
        }
    }
    Ok(())
}

/// Add `annotations` to the INFO column of the VCF data line `line`, keeping
/// the rest of the line as written.
///
/// `annotations` are INFO entries such as those
/// [`VcfAnnotator::annotate_into_with_failures`] adds to a record read with
/// [`parse_vcf_line_with_build`](super::parse_vcf_line_with_build) (which
/// leaves the record's INFO empty). They are written in key order, each as
/// `KEY=value` (a [`InfoValue::Flag`] as `KEY`), after the input's INFO
/// entries.
///
/// The output is a data line of a VCF whose header
/// [`write_annotated_vcf_header`] wrote, so the line is changed only where
/// that header requires it:
///
/// - Every input INFO entry with an annotation key (one that
///   [`generate_info_header_lines`] defines, such as `GENE` or `ANN`, or one
///   of `annotations`) is removed, whether or not this run writes that key:
///   the header defines those keys as this annotator's, so a value from an
///   earlier run, or from another tool, is not kept under that definition.
///   This holds with no annotations too.
/// - An empty INFO entry (`DP=3;`) is removed, and an INFO column left with
///   no entries is `.`.
/// - A `%` in an INFO entry or a sample column that does not start a `%XX`
///   escape is written as `%25`, since the header declares VCF 4.3 (see
///   [`VCF_FILEFORMAT_LINE`]).
/// - Literal `=` characters after a retained INFO key's delimiter become `%3D`;
///   the key delimiter, flags and list delimiters remain literal.
/// - A line with fewer than eight columns gets `.` QUAL, FILTER and INFO
///   columns as needed, and an empty QUAL or FILTER column becomes `.`, so
///   every record has the eight fixed columns.
///
/// Every other byte, the FORMAT column and the order of the kept INFO
/// entries included, is written back as read. This helper assumes 4.3-style
/// escapes; use [`annotate_info_column_with_version`] when the input declares
/// an older version.
pub fn annotate_info_column(line: &str, annotations: &HashMap<String, InfoValue>) -> String {
    annotate_info_column_with_version(line, annotations, (4, 3))
}

/// Like [`annotate_info_column`], but interprets percent signs using the
/// input's `(major, minor)` VCF version. Before 4.3 every percent sign is
/// literal; in 4.3+ existing `%XX` escapes are retained. Annotation values
/// are already encoded and are never encoded again. For header-aware stream
/// output, first use [`prepare_vcf_annotation_line`] to pad to the header width
/// and refuse incompatible old GP data; this text-only helper cannot report
/// upgrade errors.
pub fn annotate_info_column_with_version(
    line: &str,
    annotations: &HashMap<String, InfoValue>,
    input_version: (u32, u32),
) -> String {
    let mut keys: Vec<&String> = annotations.keys().collect();
    keys.sort();
    let added = keys.into_iter().map(|key| match &annotations[key] {
        InfoValue::Flag => key.clone(),
        value => format!("{key}={value}"),
    });

    let mut columns: Vec<Cow<'_, str>> = line.split('\t').map(Cow::Borrowed).collect();
    while columns.len() < 8 {
        columns.push(Cow::Borrowed("."));
    }
    for column in &mut columns[5..7] {
        if column.is_empty() {
            *column = Cow::Borrowed(".");
        }
    }
    let info: Vec<String> = columns[7]
        .split(';')
        .filter(|entry| {
            let key = entry.split_once('=').map_or(*entry, |(key, _)| key);
            !matches!(*entry, "" | ".")
                && !ANNOTATION_INFO_KEYS.contains(&key)
                && !annotations.contains_key(key)
        })
        .map(|entry| match entry.split_once('=') {
            Some((key, value)) => format!(
                "{key}={}",
                super::record::encode_retained_info_value(value, input_version)
            ),
            None => encode_bare_percent(entry, input_version).into_owned(),
        })
        .chain(added)
        .collect();
    columns[7] = if info.is_empty() {
        Cow::Borrowed(".")
    } else {
        Cow::Owned(info.join(";"))
    };
    for column in columns.iter_mut().skip(9) {
        if let Cow::Owned(encoded) = encode_bare_percent(column, input_version) {
            *column = Cow::Owned(encoded);
        }
    }
    columns.join("\t")
}

/// Generate VCF header lines for HGVS INFO fields
pub fn generate_info_header_lines() -> Vec<String> {
    vec![
        format!(
            "##INFO=<ID={},Number=.,Type=String,Description=\"HGVS coding notation\">",
            INFO_HGVS_C
        ),
        format!(
            "##INFO=<ID={},Number=.,Type=String,Description=\"HGVS protein notation\">",
            INFO_HGVS_P
        ),
        format!(
            "##INFO=<ID={},Number=.,Type=String,Description=\"Gene symbol\">",
            INFO_GENE
        ),
        format!(
            "##INFO=<ID={},Number=.,Type=String,Description=\"Variant consequence (SO terms)\">",
            INFO_CONSEQUENCE
        ),
        format!(
            "##INFO=<ID={},Number=.,Type=String,Description=\"Transcript accession\">",
            INFO_TRANSCRIPT
        ),
        format!(
            "##INFO=<ID={},Number=.,Type=String,Description=\"Functional annotations (VEP format)\">",
            INFO_ANN
        ),
    ]
}

#[cfg(test)]
mod tests {
    #[test]
    fn review_round4_old_gp_cr_suffix_is_fatal_in_every_key_position() {
        let identity = "chr1\t1\t.\tA\tG\t.\t.\t.";
        let mut results = Vec::new();
        for suffix in [
            "GP\r",
            "GT:GP\r",
            "GT:GP\r\r",
            "GT:GP\r\t0/1:6.0206,3.0103,6.0206",
            "GP\r:GT\t6.0206,3.0103,6.0206:0/1",
        ] {
            let line = format!("{identity}\t{suffix}");
            let result = prepare_vcf_annotation_line(&line, (4, 2), 10)
                .map(|prepared| prepared.into_owned());
            results.push((line, result));
        }
        for (line, result) in results {
            match result {
                Err(FerroError::ConversionError { msg }) => {
                    assert_eq!(msg, UNSUPPORTED_GP_UPGRADE);
                }
                result => panic!("expected fatal old GP refusal for {line:?}, got {result:?}"),
            }
        }
    }

    #[test]
    fn review_round4_exact_old_gp_refusal_controls() {
        for suffix in ["GP", "GT:GP\t0/1:."] {
            let line = format!("chr1\t1\t.\tA\tG\t.\t.\t.\t{suffix}");
            match prepare_vcf_annotation_line(&line, (4, 2), 10) {
                Err(FerroError::ConversionError { msg }) => assert_eq!(msg, UNSUPPORTED_GP_UPGRADE),
                result => panic!("expected exact-key GP refusal, got {result:?}"),
            }
        }
    }

    #[test]
    fn review_round4_gp_classifier_keeps_new_gp_and_unrelated_cr_bytes() {
        let identity = "chr1\t1\t.\tA\tG\t.\t.\t.";
        for version in [(4, 3), (4, 4)] {
            let line = format!("{identity}\tGT:GP\t0/1:0.25,0.5,0.25");
            assert_eq!(
                prepare_vcf_annotation_line(&line, version, 10)
                    .unwrap()
                    .as_bytes(),
                line.as_bytes()
            );
        }
        for suffix in [
            "GPP\r",
            "XGP\r",
            "OTHER\r\r",
            "G\rP",
            "GT:OTHER\r\t0/1:private",
        ] {
            let line = format!("{identity}\t{suffix}");
            let columns = line.split('\t').count();
            assert_eq!(
                prepare_vcf_annotation_line(&line, (4, 2), columns)
                    .unwrap()
                    .as_bytes(),
                line.as_bytes(),
                "classifier must not repair malformed raw text: {line:?}"
            );
        }
    }

    #[test]
    fn review_round4_single_hash_headers_validate_before_any_bytes() {
        let mut results = Vec::new();
        for first in ["#CHRO", "#CHROMX", "#chrom", "#"] {
            let header = format!("{first}\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
            let mut output = Vec::new();
            let result =
                write_annotated_vcf_header(&mut output, &["##fileformat=VCFv4.3", header.as_str()]);
            results.push((header, output, result));
        }
        for (header, output, result) in results {
            let error = result.unwrap_err();
            assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
            assert!(error.to_string().contains("fixed labels"), "{error}");
            assert!(output.is_empty(), "{header}: {output:?}");
        }
    }

    #[test]
    fn review_round4_duplicate_sample_ids_fail_without_exposing_identifiers() {
        let fixed = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        let mut results = Vec::new();
        for samples in [
            "PRIVATE_DUPLICATE_2339\tPRIVATE_DUPLICATE_2339",
            "PRIVATE_DUPLICATE_2339\tS2\tPRIVATE_DUPLICATE_2339",
        ] {
            let header = format!("{fixed}\t{samples}");
            let mut output = Vec::new();
            let result =
                write_annotated_vcf_header(&mut output, &["##fileformat=VCFv4.3", header.as_str()]);
            results.push((output, result));
        }
        for (output, result) in results {
            let error = result.unwrap_err();
            assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
            assert!(error.to_string().contains("duplicate sample"), "{error}");
            assert!(
                !error.to_string().contains("PRIVATE_DUPLICATE_2339"),
                "{error}"
            );
            assert!(!error.to_string().contains("S2"), "{error}");
            assert!(output.is_empty());
        }
    }

    #[test]
    fn review_round5_empty_sample_ids_fail_before_any_bytes() {
        let fixed = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        let mut results = Vec::new();
        for samples in [
            "",
            "\tPRIVATE_DUPLICATE_2339",
            "PRIVATE_DUPLICATE_2339\t",
            "PRIVATE_DUPLICATE_2339\t\tS2",
        ] {
            let header = format!("{fixed}\t{samples}");
            let mut output = Vec::new();
            let result =
                write_annotated_vcf_header(&mut output, &["##fileformat=VCFv4.3", header.as_str()]);
            results.push((output, result));
        }
        for (output, result) in results {
            let error = result.unwrap_err();
            assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
            assert_eq!(
                error.to_string(),
                "Invalid VCF #CHROM header: empty sample ID"
            );
            assert!(output.is_empty());
        }
    }

    #[test]
    fn review_header_width_validator_rejects_undersized_declarations() {
        for columns in 1..8 {
            let line = vec!["."; columns].join("\t");
            match validate_vcf_header_width(&line, Some(columns)).unwrap_err() {
                FerroError::Parse { msg, .. } => assert_eq!(
                    msg,
                    format!("VCF #CHROM header declares {columns} columns; at least 8 fixed columns are required")
                ),
                error => panic!("unexpected error: {error}"),
            }
        }
        let line = "chr1\t1\t.\tA\tG\t.\tPASS\t.";
        assert!(validate_vcf_header_width(line, Some(8)).is_ok());
        assert!(validate_vcf_header_width(line, None).is_ok());
        let wide = format!("{line}\tGT\t0/1");
        assert!(validate_vcf_header_width(&wide, None).is_ok());
        match validate_vcf_header_width(&wide, Some(8)).unwrap_err() {
            FerroError::Parse { msg, .. } => {
                assert_eq!(msg, "VCF row has 10 columns but #CHROM declares 8");
            }
            error => panic!("unexpected error: {error}"),
        }
    }

    #[test]
    fn review_annotation_header_id_can_follow_quoted_attributes() {
        assert!(is_annotation_info_header_line(
            "##INFO=<Number=1,Description=\"old, ID=OTHER and \\\"quote\\\"\",ID=ANN,Type=String>"
        ));
        assert!(!is_annotation_info_header_line(
            "##INFO=<Number=1,Description=\"old,ID=ANN\",ID=OTHER,Type=String>"
        ));
    }
    use super::*;
    use crate::convert::noncoding::IntronicConsequence;
    use crate::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
    use crate::vcf::test_support::record_with_alts;
    use std::sync::OnceLock;

    /// Variants released in v1.0.0 keep their implicit discriminants, so a
    /// caller that casts a `Consequence` with `as` reads the same number after
    /// upgrading. A new variant goes at the end of the enum.
    #[test]
    fn v1_0_0_consequence_discriminants_are_stable() {
        let released = [
            Consequence::Synonymous,
            Consequence::Missense,
            Consequence::Nonsense,
            Consequence::Frameshift,
            Consequence::InframeInsertion,
            Consequence::InframeDeletion,
            Consequence::SpliceSite,
            Consequence::Intronic,
            Consequence::FivePrimeUtr,
            Consequence::ThreePrimeUtr,
            Consequence::StartLoss,
            Consequence::StopLoss,
            Consequence::NonCoding,
            Consequence::Intergenic,
            Consequence::Unknown,
        ];
        for (expected, consequence) in released.into_iter().enumerate() {
            assert_eq!(consequence as usize, expected, "{consequence:?}");
        }
        assert_eq!(Consequence::SpliceRegion as usize, released.len());
    }

    fn create_test_db() -> TranscriptDb {
        let mut db = TranscriptDb::with_build(GenomeBuild::GRCh38);

        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            exons: vec![
                Exon::with_genomic(1, 1, 100, 1000, 1099),
                Exon::with_genomic(2, 101, 200, 2000, 2099),
            ],
            cds_start: Some(50),
            cds_end: Some(150),
            sequence: Some("ATGC".repeat(50)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(2099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::Select,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        db.add(tx);
        db
    }

    #[test]
    fn test_consequence_so_terms() {
        assert_eq!(Consequence::Missense.so_term(), "missense_variant");
        assert_eq!(Consequence::Nonsense.so_term(), "stop_gained");
        assert_eq!(Consequence::Frameshift.so_term(), "frameshift_variant");
        assert_eq!(Consequence::Synonymous.so_term(), "synonymous_variant");
    }

    #[test]
    fn test_consequence_impact() {
        assert_eq!(Consequence::Nonsense.impact(), "HIGH");
        assert_eq!(Consequence::Frameshift.impact(), "HIGH");
        assert_eq!(Consequence::Missense.impact(), "MODERATE");
        assert_eq!(Consequence::Synonymous.impact(), "LOW");
        assert_eq!(Consequence::SpliceRegion.impact(), "LOW");
        assert_eq!(Consequence::Intronic.impact(), "MODIFIER");
    }

    #[test]
    fn test_vcf_annotator() {
        let db = create_test_db();
        let annotator = VcfAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let annotated = annotator.annotate(&vcf).unwrap();

        // Should have INFO fields populated
        assert!(annotated.info.contains_key(INFO_GENE));
        assert!(annotated.info.contains_key(INFO_TRANSCRIPT));
    }

    #[test]
    fn test_vcf_annotator_with_ann_field() {
        let db = create_test_db();
        let annotator = VcfAnnotator::new(&db).use_ann_field(true);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let annotated = annotator.annotate(&vcf).unwrap();

        // Should have ANN field
        assert!(annotated.info.contains_key(INFO_ANN));
    }

    /// #2292: a record must carry the same INFO fields as its valid ALT alone
    /// (it used to carry none) whether its other ALT is reserved (`*`,
    /// skipped silently) or a literal that fails to convert (`X`, returned as
    /// a failure). Holds for both the separate-field and the `ANN` layouts.
    #[test]
    fn unconvertible_alt_does_not_blank_the_info_fields() {
        let db = create_test_db();
        let x_failure = AlleleFailure {
            alt_index: 1,
            alt: "X".to_string(),
            transcript: "NM_000088.3".to_string(),
            error: "Coordinate conversion error: Invalid alternate base: X".to_string(),
            annotated_elsewhere: false,
        };
        for use_ann in [false, true] {
            let annotator = VcfAnnotator::new(&db).use_ann_field(use_ann);

            let mut alone = record_with_alts(&["G"]);
            assert!(annotator
                .annotate_into_with_failures(&mut alone)
                .unwrap()
                .is_empty());
            assert!(!alone.info.is_empty(), "ann={use_ann}");

            for (bad, expected) in [("*", vec![]), ("X", vec![x_failure.clone()])] {
                let mut record = record_with_alts(&["G", bad]);
                let failures = annotator.annotate_into_with_failures(&mut record).unwrap();
                assert_eq!(record.info, alone.info, "ann={use_ann} bad={bad}");
                assert_eq!(failures, expected, "ann={use_ann} bad={bad}");
            }
        }

        let annotator = VcfAnnotator::new(&db);
        let annotated = annotator.annotate(&record_with_alts(&["G", "X"])).unwrap();
        assert_eq!(
            annotated.get_info_str(INFO_HGVS_C).as_deref(),
            Some("NM_000088.3:c.2A>G")
        );
    }

    /// A record whose only ALTs are reserved is left untouched, with no
    /// failure: there is nothing to annotate and nothing went wrong.
    #[test]
    fn reserved_only_record_keeps_empty_info_and_reports_no_failure() {
        let db = create_test_db();
        for use_ann in [false, true] {
            let annotator = VcfAnnotator::new(&db).use_ann_field(use_ann);
            for alts in [&["*"][..], &["<NON_REF>"], &["*", "<NON_REF>"]] {
                let mut record = record_with_alts(alts);
                let failures = annotator.annotate_into_with_failures(&mut record).unwrap();
                assert!(record.info.is_empty(), "ann={use_ann} {alts:?}");
                assert!(failures.is_empty(), "ann={use_ann} {alts:?}");
            }
        }
    }

    /// With `ANN`, each entry's Allele subfield names the ALT it came from, so
    /// a partly annotated record still says which ALT each entry describes.
    #[test]
    fn ann_allele_subfield_names_the_source_alt() {
        let db = create_test_db();
        let annotator = VcfAnnotator::new(&db).use_ann_field(true);

        let alleles = |alts: &[&str]| -> Vec<String> {
            let annotated = annotator.annotate(&record_with_alts(alts)).unwrap();
            annotated
                .get_info_str(INFO_ANN)
                .unwrap()
                .split(',')
                .map(|entry| entry.split('|').next().unwrap().to_string())
                .collect()
        };

        assert_eq!(alleles(&["G", "C"]), vec!["G", "C"]);
        assert_eq!(alleles(&["X", "C"]), vec!["C"]);
        assert_eq!(alleles(&["*", "G"]), vec!["G"]);
    }

    #[test]
    fn test_ann_field_escapes_pipe_in_gene_and_transcript() {
        // A GFF3 `Name=A%7CB` loads as the symbol `A|B`. A literal `|` would add
        // an ANN field and shift HGVS.c and HGVS.p for `extract-hgvs`.
        let mut db = TranscriptDb::with_build(GenomeBuild::GRCh38);
        let mut tx = create_test_db().get("NM_000088.3").unwrap().clone();
        tx.gene_symbol = Some("A|B".to_string());
        tx.id = "NM_000088.3|x".to_string();
        db.add(tx);
        let annotator = VcfAnnotator::new(&db).use_ann_field(true);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let annotated = annotator.annotate(&vcf).unwrap();
        let ann = match annotated.info.get(INFO_ANN) {
            Some(InfoValue::String(s)) => s.clone(),
            other => panic!("expected an ANN string, got {other:?}"),
        };
        let fields: Vec<&str> = ann.split('|').collect();
        assert_eq!(fields.len(), 10, "ANN entry has extra fields: {ann}");
        assert_eq!(fields[3], "A%7CB");
        assert_eq!(fields[6], "NM_000088.3%7Cx");
        assert_eq!(crate::vcf::percent_decode_info_value(fields[3]), "A|B");
    }

    #[test]
    fn test_generate_info_header_lines() {
        let headers = generate_info_header_lines();
        assert!(!headers.is_empty());
        assert!(headers.iter().any(|h| h.contains("HGVS_C")));
        assert!(headers.iter().any(|h| h.contains("HGVS_P")));
        assert!(headers.iter().any(|h| h.contains("GENE")));
        assert!(headers.iter().any(|h| h.contains("CONSEQUENCE")));
    }

    #[test]
    fn test_consequence_display() {
        assert_eq!(format!("{}", Consequence::Missense), "missense_variant");
        assert_eq!(format!("{}", Consequence::Intronic), "intron_variant");
    }

    #[test]
    fn test_consequence_display_name() {
        assert_eq!(Consequence::Missense.display_name(), "missense");
        assert_eq!(Consequence::Nonsense.display_name(), "nonsense");
        assert_eq!(Consequence::Frameshift.display_name(), "frameshift");
        assert_eq!(Consequence::Synonymous.display_name(), "synonymous");
        assert_eq!(
            Consequence::InframeInsertion.display_name(),
            "inframe_insertion"
        );
        assert_eq!(
            Consequence::InframeDeletion.display_name(),
            "inframe_deletion"
        );
        assert_eq!(Consequence::SpliceSite.display_name(), "splice_site");
        assert_eq!(Consequence::SpliceRegion.display_name(), "splice_region");
        assert_eq!(Consequence::Intronic.display_name(), "intronic");
        assert_eq!(Consequence::FivePrimeUtr.display_name(), "5_prime_UTR");
        assert_eq!(Consequence::ThreePrimeUtr.display_name(), "3_prime_UTR");
        assert_eq!(Consequence::StartLoss.display_name(), "start_loss");
        assert_eq!(Consequence::StopLoss.display_name(), "stop_loss");
        assert_eq!(Consequence::NonCoding.display_name(), "non_coding");
        assert_eq!(Consequence::Intergenic.display_name(), "intergenic");
        assert_eq!(Consequence::Unknown.display_name(), "unknown");
    }

    #[test]
    fn test_consequence_all_so_terms() {
        assert_eq!(Consequence::InframeInsertion.so_term(), "inframe_insertion");
        assert_eq!(Consequence::InframeDeletion.so_term(), "inframe_deletion");
        assert_eq!(Consequence::SpliceSite.so_term(), "splice_region_variant");
        assert_eq!(Consequence::SpliceRegion.so_term(), "splice_region_variant");
        assert_eq!(Consequence::FivePrimeUtr.so_term(), "5_prime_UTR_variant");
        assert_eq!(Consequence::ThreePrimeUtr.so_term(), "3_prime_UTR_variant");
        assert_eq!(Consequence::StartLoss.so_term(), "start_lost");
        assert_eq!(Consequence::StopLoss.so_term(), "stop_lost");
        assert_eq!(
            Consequence::NonCoding.so_term(),
            "non_coding_transcript_variant"
        );
        assert_eq!(Consequence::Intergenic.so_term(), "intergenic_variant");
        assert_eq!(Consequence::Unknown.so_term(), "sequence_variant");
    }

    #[test]
    fn test_consequence_impact_all() {
        // HIGH impact
        assert_eq!(Consequence::SpliceSite.impact(), "HIGH");
        assert_eq!(Consequence::StartLoss.impact(), "HIGH");
        assert_eq!(Consequence::StopLoss.impact(), "HIGH");

        // MODERATE impact
        assert_eq!(Consequence::InframeInsertion.impact(), "MODERATE");
        assert_eq!(Consequence::InframeDeletion.impact(), "MODERATE");

        // MODIFIER impact
        assert_eq!(Consequence::FivePrimeUtr.impact(), "MODIFIER");
        assert_eq!(Consequence::ThreePrimeUtr.impact(), "MODIFIER");
        assert_eq!(Consequence::NonCoding.impact(), "MODIFIER");
        assert_eq!(Consequence::Intergenic.impact(), "MODIFIER");
        assert_eq!(Consequence::Unknown.impact(), "MODIFIER");
    }

    #[test]
    fn test_vcf_annotator_include_all_transcripts() {
        let db = create_test_db();

        // Test with include_all_transcripts = true (default)
        let annotator = VcfAnnotator::new(&db).include_all_transcripts(true);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let annotated = annotator.annotate(&vcf).unwrap();
        assert!(annotated.info.contains_key(INFO_GENE));

        // Test with include_all_transcripts = false
        let annotator = VcfAnnotator::new(&db).include_all_transcripts(false);
        let annotated = annotator.annotate(&vcf).unwrap();
        assert!(annotated.info.contains_key(INFO_GENE));
    }

    /// With `include_all_transcripts(false)` every converted ALT contributes
    /// its first transcript's annotation; the limit is per ALT, not per
    /// record, so the second ALT is not dropped (#2292).
    #[test]
    fn first_transcript_limit_applies_per_alt() {
        let mut db = create_test_db();
        let mut second = db.get("NM_000088.3").unwrap().clone();
        second.id = "NM_000089.1".to_string();
        db.add(second);

        let info = |all: bool, alts: &[&str]| -> (Vec<String>, String) {
            let annotator = VcfAnnotator::new(&db).include_all_transcripts(all);
            let annotated = annotator.annotate(&record_with_alts(alts)).unwrap();
            let hgvs_c = annotated
                .get_info_str(INFO_HGVS_C)
                .unwrap()
                .split(',')
                .map(str::to_string)
                .collect();
            (hgvs_c, annotated.get_info_str(INFO_TRANSCRIPT).unwrap())
        };

        let first_only = (
            vec![
                "NM_000088.3:c.2A>G".to_string(),
                "NM_000088.3:c.2A>C".to_string(),
            ],
            "NM_000088.3".to_string(),
        );
        assert_eq!(info(false, &["G", "C"]), first_only);
        assert_eq!(info(false, &["X", "G", "C"]), first_only);
        assert_eq!(info(false, &["*", "G", "C"]), first_only);

        let (all_c, all_tx) = info(true, &["G", "C"]);
        assert_eq!(all_c.len(), 4, "{all_c:?}");
        assert_eq!(all_tx, "NM_000088.3,NM_000089.1");
    }

    #[test]
    fn test_vcf_annotator_empty_result() {
        let db = TranscriptDb::with_build(GenomeBuild::GRCh38);
        let annotator = VcfAnnotator::new(&db);

        // Position with no overlapping transcripts
        let vcf = VcfRecord::snv("chr99", 99999, 'A', 'G');
        let annotated = annotator.annotate(&vcf).unwrap();

        // Should return original record without annotation fields
        assert!(!annotated.info.contains_key(INFO_GENE));
    }

    #[test]
    fn test_vcf_annotator_annotate_batch() {
        let db = create_test_db();
        let annotator = VcfAnnotator::new(&db);

        let records = vec![
            VcfRecord::snv("chr1", 1050, 'A', 'G'),
            VcfRecord::snv("chr1", 1051, 'T', 'C'),
        ];

        let results = annotator.annotate_batch(&records);
        assert_eq!(results.len(), 2);
        assert!(results[0].is_ok());
        assert!(results[1].is_ok());
    }

    #[test]
    fn test_is_annotation_info_header_line() {
        for header in generate_info_header_lines() {
            assert!(is_annotation_info_header_line(&header), "{header}");
        }
        assert!(is_annotation_info_header_line(
            "##INFO=<ID=ANN,Number=.,Type=String,Description=\"x\">"
        ));
        for other in [
            "##INFO=<ID=ANNOTATED,Number=1,Type=Flag,Description=\"x\">",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">",
            "##FORMAT=<ID=ANN,Number=1,Type=String,Description=\"x\">",
            "##fileformat=VCFv4.3",
        ] {
            assert!(!is_annotation_info_header_line(other), "{other}");
        }
    }

    /// The annotation goes into the INFO column and every other byte of the
    /// line is kept: a missing INFO is replaced, an existing one is appended
    /// to, every annotation key of an earlier run is removed, and a short line
    /// gets the QUAL, FILTER and INFO columns it needs.
    #[test]
    fn test_annotate_info_column() {
        let mut annotations: HashMap<String, InfoValue> =
            [(INFO_HGVS_C, "NM_1.1:c.1A>G"), (INFO_GENE, "G1")]
                .into_iter()
                .map(|(k, v)| (k.to_string(), InfoValue::String(v.to_string())))
                .collect();
        annotations.insert("FLAGK".to_string(), InfoValue::Flag);
        let added = "FLAGK;GENE=G1;HGVS_C=NM_1.1:c.1A>G";
        for (line, expected) in [
            (
                "c\t1\t.\tA\tG\t30\tq10\t.\tGT:AD\t0/1:3,4\t./.:.",
                format!("c\t1\t.\tA\tG\t30\tq10\t{added}\tGT:AD\t0/1:3,4\t./.:."),
            ),
            (
                "c\t1\t.\tA\tG\t0.50\tPASS\tAF=0.1,.;DP=.;X\tGT\t0/1",
                format!("c\t1\t.\tA\tG\t0.50\tPASS\tAF=0.1,.;DP=.;X;{added}\tGT\t0/1"),
            ),
            (
                "c\t1\t.\tA\tG\t.\t.\tHGVS_C=old;DP=3;GENE=old;HGVS_P=p;ANN=a|b\tGT\t0/1",
                format!("c\t1\t.\tA\tG\t.\t.\tDP=3;{added}\tGT\t0/1"),
            ),
            // A bare flag with an annotation key, and an empty entry.
            (
                "c\t1\t.\tA\tG\t.\t.\tHGVS_C;FLAGK;DP=1;;",
                format!("c\t1\t.\tA\tG\t.\t.\tDP=1;{added}"),
            ),
            ("c\t1\t.\tA\tG", format!("c\t1\t.\tA\tG\t.\t.\t{added}")),
            (
                "c\t1\t.\tA\tG\t30",
                format!("c\t1\t.\tA\tG\t30\t.\t{added}"),
            ),
            // An empty QUAL is a missing one.
            ("c\t1\t.\tA\tG\t", format!("c\t1\t.\tA\tG\t.\t.\t{added}")),
            // A bare `%` is encoded; an escape is kept.
            (
                "c\t1\t.\tA\tG\t.\t.\tN=5%;E=%7C\tGT:X\t0/1:a%b",
                format!("c\t1\t.\tA\tG\t.\t.\tN=5%25;E=%7C;{added}\tGT:X\t0/1:a%25b"),
            ),
        ] {
            assert_eq!(annotate_info_column(line, &annotations), expected);
            // Annotating the output again changes nothing.
            assert_eq!(annotate_info_column(&expected, &annotations), expected);
        }

        // With no annotations, a well-formed line with no annotation keys is
        // unchanged; otherwise the line is still made well-formed.
        let none = HashMap::new();
        for (line, expected) in [
            (
                "c\t1\t.\tA\tG\t30\tq10\tDP=3\tGT\t0/1",
                "c\t1\t.\tA\tG\t30\tq10\tDP=3\tGT\t0/1",
            ),
            ("c\t1\t.\tA\tG\t30\tq10\t.", "c\t1\t.\tA\tG\t30\tq10\t."),
            ("c\t1\t.\tA\tG", "c\t1\t.\tA\tG\t.\t.\t."),
            ("c\t1\t.\tA\tG\t30", "c\t1\t.\tA\tG\t30\t.\t."),
            (
                "c\t1\t.\tA\tG\t.\t.\tGENE=X;HGVS_C=y\tGT\t0/1",
                "c\t1\t.\tA\tG\t.\t.\t.\tGT\t0/1",
            ),
        ] {
            assert_eq!(annotate_info_column(line, &none), expected, "{line}");
        }
    }

    /// The header writer puts `##fileformat` first, then the annotation INFO
    /// definitions, then the input's header lines less its own
    /// `##fileformat` and annotation INFO definitions.
    #[test]
    fn test_write_annotated_vcf_header() {
        let input = [
            "##fileformat=VCFv4.2",
            "##INFO=<ID=HGVS_C,Number=1,Type=String,Description=\"old\">",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        ];
        let mut out = Vec::new();
        write_annotated_vcf_header(&mut out, &input).unwrap();
        let mut expected = vec![VCF_FILEFORMAT_LINE.to_string()];
        expected.extend(generate_info_header_lines());
        expected.extend([input[2].to_string(), input[3].to_string()]);
        assert_eq!(String::from_utf8(out).unwrap(), expected.join("\n") + "\n");
    }

    #[test]
    fn test_generate_info_header_lines_all_fields() {
        let headers = generate_info_header_lines();
        assert_eq!(headers.len(), 6);
        assert!(headers.iter().any(|h| h.contains("TRANSCRIPT")));
        assert!(headers.iter().any(|h| h.contains("ANN")));
    }

    /// An intronic annotation, or one whose edit covers a canonical
    /// splice-site base, is classified from its typed call and typed offsets on
    /// a coding and a non-coding transcript alike (#2304). The converter's call
    /// decides whether a canonical base is changed; the offset of the base that
    /// stands for the edit places the rest on VEP's splice-region ladder.
    #[test]
    fn test_determine_consequence_intronic_classes() {
        use crate::hgvs::parser::parse_hgvs;
        use Consequence::{Intronic, SpliceRegion, SpliceSite};
        use IntronicConsequence::*;

        // (HGVS, is_intronic, typed call, expected)
        let cases: &[(&str, bool, Option<IntronicConsequence>, Consequence)] = &[
            (
                "NM_000088.3:c.100+1A>G",
                true,
                Some(SpliceDonorVariant),
                SpliceSite,
            ),
            (
                "NM_000088.3:c.100+5A>G",
                true,
                Some(SpliceDonorRegionVariant),
                SpliceRegion,
            ),
            // `0+1` in the string; past VEP's splice region.
            (
                "NM_000088.3:c.100+10A>G",
                true,
                Some(SpliceRegionVariant),
                Intronic,
            ),
            (
                "NM_000088.3:c.101-12A>G",
                true,
                Some(SpliceAcceptorRegionVariant),
                Intronic,
            ),
            (
                "NM_000088.3:c.-12+5A>G",
                true,
                Some(SpliceDonorRegionVariant),
                SpliceRegion,
            ),
            (
                "NM_000088.3:c.*1-8A>G",
                true,
                Some(SpliceAcceptorRegionVariant),
                SpliceRegion,
            ),
            // The typed call, not the offset, says whether a canonical base
            // is changed.
            (
                "NM_000088.3:c.10+12A>G",
                true,
                Some(SpliceDonorVariant),
                SpliceSite,
            ),
            // Insertions: between +1 and +2, inside the dinucleotide; between
            // +2 and +3 or the exon's last base and +1, the dinucleotide is
            // intact; between +8 and +9, the flank farther from the exon is
            // past the region.
            (
                "NM_000088.3:c.100+1_100+2insT",
                true,
                Some(SpliceDonorVariant),
                SpliceSite,
            ),
            (
                "NM_000088.3:c.100+2_100+3insT",
                true,
                Some(SpliceDonorRegionVariant),
                SpliceRegion,
            ),
            (
                "NM_000088.3:c.100_100+1insT",
                true,
                Some(SpliceRegionVariant),
                SpliceRegion,
            ),
            (
                "NM_000088.3:c.100+8_100+9insT",
                true,
                Some(SpliceRegionVariant),
                Intronic,
            ),
            // An identity changes nothing, so it has no call.
            ("NM_000088.3:c.100+1A=", true, None, Intronic),
            // Ranges: one covering a canonical base, whichever end it names;
            // one with both ends exonic that deletes a whole intron; others by
            // the end nearest the exon.
            (
                "NM_000088.3:c.51_52-400del",
                true,
                Some(SpliceDonorVariant),
                SpliceSite,
            ),
            (
                "NM_000088.3:c.52-400_52delinsA",
                true,
                Some(SpliceAcceptorVariant),
                SpliceSite,
            ),
            (
                "NM_000088.3:c.51_52del",
                false,
                Some(SpliceDonorVariant),
                SpliceSite,
            ),
            (
                "NM_000088.3:c.51+5_51+30del",
                true,
                Some(SpliceDonorRegionVariant),
                SpliceRegion,
            ),
            (
                "NM_000088.3:c.52-30_52-3del",
                true,
                Some(SpliceAcceptorRegionVariant),
                SpliceRegion,
            ),
            (
                "NM_000088.3:c.51+9_51+12del",
                true,
                Some(SpliceRegionVariant),
                Intronic,
            ),
            (
                "NM_000088.3:c.51+400_51+410del",
                true,
                Some(IntronVariant),
                Intronic,
            ),
            // Non-coding transcripts have splice sites too.
            (
                "NR_000001.1:n.100+1A>G",
                true,
                Some(SpliceDonorVariant),
                SpliceSite,
            ),
            (
                "NR_000001.1:n.100+5A>G",
                true,
                Some(SpliceDonorRegionVariant),
                SpliceRegion,
            ),
            (
                "NR_000001.1:n.100+120A>G",
                true,
                Some(IntronVariant),
                Intronic,
            ),
            (
                "NR_000001.1:n.99_101del",
                false,
                Some(SpliceDonorVariant),
                SpliceSite,
            ),
        ];
        for &(hgvs, is_intronic, typed, expected) in cases {
            let ann = HgvsAnnotation {
                variant: parse_hgvs(hgvs).unwrap(),
                gene_symbol: None,
                transcript_accession: None,
                is_coding: hgvs.contains(":c."),
                is_intronic,
                mane_status: ManeStatus::None,
                intron_number: Some(1),
                intron_position: None,
                intronic_consequence: typed,
            };
            assert_eq!(
                determine_consequence(&ann),
                expected,
                "{hgvs} with {typed:?}"
            );
        }
    }

    #[test]
    fn test_determine_consequence_five_prime_utr() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NM_000088.3:c.-10A>G").unwrap();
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

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::FivePrimeUtr);
    }

    #[test]
    fn test_determine_consequence_three_prime_utr() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NM_000088.3:c.*10A>G").unwrap();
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

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::ThreePrimeUtr);
    }

    #[test]
    fn test_determine_consequence_noncoding() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NR_000001.1:n.100A>G").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("TEST".to_string()),
            transcript_accession: Some("NR_000001.1".to_string()),
            is_coding: false,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::NonCoding);
    }

    #[test]
    fn test_determine_consequence_genomic() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: None,
            transcript_accession: None,
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::Unknown);
    }

    #[test]
    fn test_determine_consequence_protein_frameshift() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NP_000079.2:p.Ala100Glyfs*5").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NP_000079.2".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::Frameshift);
    }

    #[test]
    fn test_determine_consequence_protein_nonsense() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NP_000079.2:p.Arg100Ter").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NP_000079.2".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::Nonsense);
    }

    #[test]
    fn test_determine_consequence_protein_missense() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NP_000079.2:p.Ala100Gly").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NP_000079.2".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::Missense);
    }

    #[test]
    fn test_determine_consequence_protein_deletion() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NP_000079.2:p.Ala100del").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NP_000079.2".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::InframeDeletion);
    }

    #[test]
    fn test_determine_consequence_protein_insertion() {
        use crate::hgvs::parser::parse_hgvs;

        let variant = parse_hgvs("NP_000079.2:p.Ala100_Gly101insVal").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NP_000079.2".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::InframeInsertion);
    }

    #[test]
    fn test_determine_consequence_protein_insertion_with_stop() {
        use crate::hgvs::parser::parse_hgvs;

        // An insertion that carries a translation stop (`insTer<n>` / `ins*<n>`)
        // introduces a premature stop → nonsense, not an in-frame insertion.
        for hgvs in [
            "NP_000079.2:p.Lys2_Leu3insTer12",
            "NP_000079.2:p.Lys2_Leu3ins*63",
        ] {
            let variant = parse_hgvs(hgvs).unwrap();
            let ann = HgvsAnnotation {
                variant,
                gene_symbol: Some("COL1A1".to_string()),
                transcript_accession: Some("NP_000079.2".to_string()),
                is_coding: true,
                is_intronic: false,
                mane_status: ManeStatus::None,
                intron_number: None,
                intron_position: None,
                intronic_consequence: None,
            };
            assert_eq!(determine_consequence(&ann), Consequence::Nonsense, "{hgvs}");
        }
    }

    #[test]
    fn test_determine_consequence_protein_extension() {
        use crate::hgvs::parser::parse_hgvs;

        // After #228: the classifier dispatches on the parsed
        // `ProteinEdit` enum variant directly, so an extension at the
        // stop codon (with `Ter` in both the start position and, post-
        // #225, the extension count) correctly surfaces as StopLoss
        // rather than Nonsense.
        let variant = parse_hgvs("NP_000079.2:p.Ter100GlyextTer50").unwrap();
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NP_000079.2".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };

        let consequence = determine_consequence(&ann);
        assert_eq!(consequence, Consequence::StopLoss);
    }

    /// Build a coding (`c.`) annotation for a parsed HGVS string and return its
    /// classified consequence. Centralizes the 9-field `HgvsAnnotation` literal
    /// so the coding-indel frame tests below stay focused on input → verdict.
    fn coding_consequence(hgvs: &str) -> Consequence {
        use crate::hgvs::parser::parse_hgvs;

        coding_variant_consequence(parse_hgvs(hgvs).unwrap())
    }

    /// Classify a coding annotation, including edits built programmatically.
    fn coding_variant_consequence(variant: HgvsVariant) -> Consequence {
        let ann = HgvsAnnotation {
            variant,
            gene_symbol: Some("COL1A1".to_string()),
            transcript_accession: Some("NM_000088.3".to_string()),
            is_coding: true,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };
        determine_consequence(&ann)
    }

    /// Exercise every edit family that reads the replaced interval's span.
    fn span_reading_coding_variants(location: &str) -> Vec<HgvsVariant> {
        use crate::hgvs::edit::{InsertedSequence, RepeatCount};
        use crate::hgvs::uncertainty::Mu;

        let mut variants: Vec<_> = ["del", "delinsA", "dup"]
            .into_iter()
            .map(|edit| crate::parse_hgvs(&format!("NM_000088.3:c.{location}{edit}")).unwrap())
            .collect();
        for edit in [
            NaEdit::DupIns {
                sequence: InsertedSequence::Literal("A".parse().unwrap()),
            },
            NaEdit::NPaddedDeletion {
                count: RepeatCount::Exact(2),
            },
        ] {
            let mut variant = crate::parse_hgvs(&format!("NM_000088.3:c.{location}dup")).unwrap();
            let HgvsVariant::Cds(v) = &mut variant else {
                panic!("expected coding variant");
            };
            v.loc_edit.edit = Mu::Certain(edit);
            variants.push(variant);
        }
        variants
    }

    #[test]
    fn test_directional_unknown_offsets_get_no_unsupported_utr_or_frame_call() {
        let mut failures = Vec::new();
        for location in [
            "(*1-?_*2)_(*4_*5)",
            "(*1_*2)_(*4_*5-?)",
            "*1-?_*5",
            "*1_*5-?",
            "(-5_-4)_(-2_-1+?)",
            "(-5+?_-4)_(-2_-1)",
            "-5_-1+?",
            "-5+?_-1",
            "(300+?_301)_(302_303)",
        ] {
            for variant in span_reading_coding_variants(location) {
                let actual = coding_variant_consequence(variant.clone());
                if actual != Consequence::Unknown {
                    failures.push(format!("{variant}: {actual:?}"));
                }
            }
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }

    #[test]
    fn test_outward_unknown_offsets_establish_wholly_utr_regions() {
        for (location, expected) in [
            ("(*1+?_*2)_(*4_*5)", Consequence::ThreePrimeUtr),
            ("(*1_*2)_(*4_*5+?)", Consequence::ThreePrimeUtr),
            ("*1+?_*5", Consequence::ThreePrimeUtr),
            ("*1_*5+?", Consequence::ThreePrimeUtr),
            ("(-5-?_-4)_(-2_-1)", Consequence::FivePrimeUtr),
            ("(-5_-4)_(-2_-1-?)", Consequence::FivePrimeUtr),
            ("-5-?_-1", Consequence::FivePrimeUtr),
            ("-5_-1-?", Consequence::FivePrimeUtr),
        ] {
            for variant in span_reading_coding_variants(location) {
                assert_eq!(
                    coding_variant_consequence(variant.clone()),
                    expected,
                    "{variant}"
                );
            }
        }
    }

    #[test]
    fn test_unknown_offset_priority_and_insertion_controls() {
        let mut annotation = HgvsAnnotation {
            variant: crate::parse_hgvs("NM_000088.3:c.(*1-?_*2)_(*4_*5)del").unwrap(),
            gene_symbol: None,
            transcript_accession: None,
            is_coding: false,
            is_intronic: false,
            mane_status: ManeStatus::None,
            intron_number: None,
            intron_position: None,
            intronic_consequence: None,
        };
        assert_eq!(determine_consequence(&annotation), Consequence::NonCoding);
        annotation.is_coding = true;
        annotation.is_intronic = true;
        assert_eq!(determine_consequence(&annotation), Consequence::Intronic);
        annotation.intronic_consequence = Some(IntronicConsequence::SpliceDonorVariant);
        assert_eq!(determine_consequence(&annotation), Consequence::SpliceSite);
        annotation.is_intronic = false;
        assert_eq!(determine_consequence(&annotation), Consequence::SpliceSite);

        // Keep the existing insertion-flank path, including its range limitation.
        for (location, expected) in [
            ("*1-?_*5", Consequence::ThreePrimeUtr),
            ("-5_-1+?", Consequence::FivePrimeUtr),
            ("(*1-?_*2)_(*4_*5)", Consequence::Frameshift),
            ("(-5_-4)_(-2_-1+?)", Consequence::Frameshift),
            ("pter_*2", Consequence::ThreePrimeUtr),
            ("300_qter", Consequence::Frameshift),
        ] {
            let input = format!("NM_000088.3:c.{location}insA");
            assert_eq!(coding_consequence(&input), expected, "{input}");
        }
    }

    #[test]
    fn test_coding_insertion_frameshift() {
        // Net inserted length not divisible by 3 → frameshift.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_101insA"),
            Consequence::Frameshift
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_101insAC"),
            Consequence::Frameshift
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_101insACGT"),
            Consequence::Frameshift
        );
    }

    #[test]
    fn test_coding_insertion_inframe() {
        // Net inserted length divisible by 3 → in-frame insertion.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_101insACG"),
            Consequence::InframeInsertion
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_101insACGGTA"),
            Consequence::InframeInsertion
        );
    }

    #[test]
    fn test_coding_deletion_frameshift() {
        // Deletion span not divisible by 3 → frameshift. The 1 bp case
        // (`c.100del`) is the canonical pre-fix regression: the old
        // Debug-string classifier returned `InframeDeletion` here.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100del"),
            Consequence::Frameshift
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_101del"),
            Consequence::Frameshift
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_103del"),
            Consequence::Frameshift
        );
    }

    #[test]
    fn test_coding_deletion_inframe() {
        // Deletion span divisible by 3 → in-frame deletion.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_102del"),
            Consequence::InframeDeletion
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_105del"),
            Consequence::InframeDeletion
        );
    }

    /// An interval from the 5' UTR into the CDS has no `c.0` in it, so
    /// `c.-1_1` covers two bases. The frame test counts them that way, rather
    /// than the three that `end - start + 1` gives (#2317).
    #[test]
    fn test_coding_indel_across_c1_counts_no_c0() {
        // (HGVS, real net length, consequence). The wholly coding rows are
        // controls with the same net length.
        let cases = [
            // Two-for-two replacement over the start codon: net 0.
            ("NM_000088.3:c.-1_1delinsAC", Consequence::InframeDeletion),
            ("NM_000088.3:c.1_2delinsAC", Consequence::InframeDeletion),
            // Deletion of c.-2, c.-1, c.1: net -3.
            ("NM_000088.3:c.-2_1del", Consequence::InframeDeletion),
            ("NM_000088.3:c.1_3del", Consequence::InframeDeletion),
            // Deletion of c.-1 and c.1: net -2.
            ("NM_000088.3:c.-1_1del", Consequence::Frameshift),
            ("NM_000088.3:c.1_2del", Consequence::Frameshift),
            // Duplication of c.-2, c.-1, c.1: net +3.
            ("NM_000088.3:c.-2_1dup", Consequence::InframeInsertion),
            ("NM_000088.3:c.1_3dup", Consequence::InframeInsertion),
            // Duplication of c.-1 and c.1: net +2.
            ("NM_000088.3:c.-1_1dup", Consequence::Frameshift),
            // An insertion's length is the inserted sequence, whatever its
            // flanks are.
            ("NM_000088.3:c.1_2insACG", Consequence::InframeInsertion),
        ];
        for (hgvs, expected) in cases {
            assert_eq!(coding_consequence(hgvs), expected, "{hgvs}");
        }
    }

    /// `*M` counts from the end of the CDS, which the annotation does not
    /// carry, so a span from the CDS into the 3' UTR has no length it can
    /// read and gets no frame call. Wholly coding spans and `c.-1_1` keep
    /// theirs.
    #[test]
    fn test_coding_indel_across_the_stop_codon_gets_no_frame_call() {
        let cases = [
            ("NM_000088.3:c.302_*1del", Consequence::Unknown),
            ("NM_000088.3:c.300_*2del", Consequence::Unknown),
            ("NM_000088.3:c.302_*1delinsA", Consequence::Unknown),
            ("NM_000088.3:c.302_*1dup", Consequence::Unknown),
            ("NM_000088.3:c.-2_*1del", Consequence::Unknown),
            ("NM_000088.3:c.(300_301)_*2del", Consequence::Unknown),
            ("NM_000088.3:c.300_(*1_*2)delinsA", Consequence::Unknown),
            ("NM_000088.3:c.(300_301)_(*1_*2)dup", Consequence::Unknown),
            ("NM_000088.3:c.pter_*2del", Consequence::Unknown),
            // An insertion beside the stop codon leaves the CDS intact.
            ("NM_000088.3:c.302_*1insT", Consequence::ThreePrimeUtr),
            // Controls.
            ("NM_000088.3:c.301_302del", Consequence::Frameshift),
            ("NM_000088.3:c.*1_*3del", Consequence::ThreePrimeUtr),
            ("NM_000088.3:c.-1_1del", Consequence::Frameshift),
        ];
        for (hgvs, expected) in cases {
            assert_eq!(coding_consequence(hgvs), expected, "{hgvs}");
        }
    }

    #[test]
    fn test_mixed_zone_boundaries_get_no_span_based_frame_call() {
        use crate::hgvs::edit::{InsertedSequence, RepeatCount};
        use crate::hgvs::uncertainty::Mu;

        for location in [
            "(300_*1)_*2",
            "300_(301_*2)",
            "(300_*1)_(301_*2)",
            "(300_*1)_(*2_*3)",
            "(299_300)_(301_*2)",
            "(300_*1)_?",
            "?_(300_*1)",
            "(300_?)_*2",
            "(?_300)_*2",
            "300_(?_*2)",
            "300_(*2_?)",
            "(?_*2)",
            "(*2_?)",
            "(300_?)",
            "(?_300)",
            "(?_?)",
            "(300_?)_(?_*2)",
            "(300_?)_?",
            "?_(?_*2)",
            "?_*2",
            "300_?",
            "?_301",
            "?_?",
        ] {
            for edit in ["del", "delinsA", "dup"] {
                let input = format!("NM_000088.3:c.{location}{edit}");
                assert_eq!(coding_consequence(&input), Consequence::Unknown, "{input}");
            }
            // Dupins is an internal edit, not accepted HGVS input syntax.
            for edit in [
                NaEdit::DupIns {
                    sequence: InsertedSequence::Literal("A".parse().unwrap()),
                },
                NaEdit::NPaddedDeletion {
                    count: RepeatCount::Exact(2),
                },
            ] {
                let mut variant =
                    crate::parse_hgvs(&format!("NM_000088.3:c.{location}dup")).unwrap();
                let HgvsVariant::Cds(v) = &mut variant else {
                    panic!("expected coding variant");
                };
                v.loc_edit.edit = Mu::Certain(edit);
                assert_eq!(
                    coding_variant_consequence(variant),
                    Consequence::Unknown,
                    "{location} with internal span-reading edit"
                );
            }
        }
    }

    #[test]
    fn test_unknown_single_endpoints_accept_both_encodings() {
        use crate::hgvs::interval::UncertainBoundary;
        use crate::hgvs::uncertainty::Mu;

        for (input, expected) in [
            ("NM_000088.3:c.?_*2del", Consequence::Unknown),
            ("NM_000088.3:c.300_?del", Consequence::Unknown),
            ("NM_000088.3:c.?_?del", Consequence::Unknown),
            ("NM_000088.3:c.?_*2insA", Consequence::ThreePrimeUtr),
            ("NM_000088.3:c.-2_?insA", Consequence::FivePrimeUtr),
            ("NM_000088.3:c.300_?insA", Consequence::Frameshift),
            ("NM_000088.3:c.?_300insA", Consequence::Frameshift),
            ("NM_000088.3:c.?_?insA", Consequence::Frameshift),
        ] {
            for position_unknown in [false, true] {
                let mut variant = crate::parse_hgvs(input).unwrap();
                let HgvsVariant::Cds(v) = &mut variant else {
                    panic!("coding variant expected")
                };
                let unknown = if position_unknown {
                    Mu::Certain(CdsPos::unknown(None))
                } else {
                    Mu::Unknown
                };
                let location = &mut v.loc_edit.location;
                for boundary in [&mut location.start, &mut location.end] {
                    if boundary.inner().is_none_or(CdsPos::is_unknown) {
                        *boundary = UncertainBoundary::Single(unknown.clone());
                    }
                }
                assert_eq!(
                    coding_variant_consequence(variant),
                    expected,
                    "{input}, position_unknown={position_unknown}"
                );
            }
        }
    }

    /// The unknown lower limit may lie before the CDS end even without an
    /// explicit outer interval, so the known upper limit cannot justify a frame.
    #[test]
    fn test_unknown_lower_range_limit_gets_no_frame_call() {
        assert_eq!(
            coding_consequence("NM_000088.3:c.(?_*2)del"),
            Consequence::Unknown
        );
    }

    #[test]
    fn test_special_single_positions_decline_span_based_frame_calls() {
        use crate::hgvs::interval::UncertainBoundary;

        for special in [CdsPos::pter(), CdsPos::qter(), CdsPos::cen()] {
            for replace_start in [true, false] {
                for mut variant in span_reading_coding_variants("300_*2") {
                    let HgvsVariant::Cds(v) = &mut variant else {
                        panic!("expected coding variant");
                    };
                    let boundary = UncertainBoundary::certain(special);
                    if replace_start {
                        v.loc_edit.location.start = boundary;
                    } else {
                        v.loc_edit.location.end = boundary;
                    }
                    assert_eq!(
                        coding_variant_consequence(variant),
                        Consequence::Unknown,
                        "special {special}, replace_start={replace_start}"
                    );
                }
            }
        }
    }

    /// Special markers need reference context; retain companion evidence without
    /// guessing a frame from an unresolved span.
    #[test]
    fn test_special_range_limits_decline_span_based_frame_calls() {
        use crate::hgvs::interval::UncertainBoundary;
        use crate::hgvs::uncertainty::Mu;

        for special in [CdsPos::pter(), CdsPos::qter(), CdsPos::cen()] {
            for replace_start in [true, false] {
                let known = if replace_start {
                    CdsPos::new(300)
                } else {
                    CdsPos::utr3(2)
                };
                for other in [Mu::Unknown, Mu::Certain(known)] {
                    for (start, end) in [
                        (Mu::Certain(special), other.clone()),
                        (other.clone(), Mu::Certain(special)),
                    ] {
                        for mut variant in span_reading_coding_variants("300_*2") {
                            let HgvsVariant::Cds(v) = &mut variant else {
                                panic!("expected coding variant");
                            };
                            let boundary = UncertainBoundary::range(start.clone(), end.clone());
                            if replace_start {
                                v.loc_edit.location.start = boundary;
                            } else {
                                v.loc_edit.location.end = boundary;
                            }
                            assert_eq!(
                                coding_variant_consequence(variant),
                                Consequence::Unknown,
                                "special {special}, companion {other:?}, replace_start={replace_start}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// A non-insertion is wholly in a UTR only when both of its boundaries
    /// are known to be: an uncertain coding start (`(300_301)`) with a 3' UTR
    /// end does not make the deletion a 3' UTR variant, nor is its length
    /// known well enough to make a frame call across the stop codon.
    #[test]
    fn test_utr_call_needs_both_boundaries() {
        assert_eq!(
            coding_consequence("NM_000088.3:c.(300_301)_*2del"),
            Consequence::Unknown
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.-2_(1_2)del"),
            Consequence::InframeDeletion
        );
        // Exact UTR points and ranges are still UTR variants.
        assert_eq!(
            coding_consequence("NM_000088.3:c.*2del"),
            Consequence::ThreePrimeUtr
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.-3_-2del"),
            Consequence::FivePrimeUtr
        );
    }

    #[test]
    fn test_bounded_endpoints_establish_wholly_utr_consequences() {
        for (location, expected) in [
            ("(*1_*2)_*5", Consequence::ThreePrimeUtr),
            ("*1_(*4_*5)", Consequence::ThreePrimeUtr),
            ("(*1_*2)_(*4_*5)", Consequence::ThreePrimeUtr),
            ("(*1_*5)", Consequence::ThreePrimeUtr),
            ("(-5_-4)_-1", Consequence::FivePrimeUtr),
            ("-5_(-2_-1)", Consequence::FivePrimeUtr),
            ("(-5_-4)_(-2_-1)", Consequence::FivePrimeUtr),
            ("(-5_-1)", Consequence::FivePrimeUtr),
        ] {
            for edit in ["del", "delinsA", "dup", "inv", "="] {
                let input = format!("NM_000088.3:c.{location}{edit}");
                assert_eq!(coding_consequence(&input), expected, "{input}");
            }
        }
        // A UTR bound cannot classify an unknown or mixed-zone opposite bound.
        for (location, expected) in [
            ("(*1_?)_*5", Consequence::Unknown),
            ("(?_*2)_*5", Consequence::Unknown),
            ("(-5_?)_-1", Consequence::Unknown),
            ("(?_-2)_-1", Consequence::Unknown),
            ("(-5_2)_-1", Consequence::InframeDeletion),
        ] {
            let input = format!("NM_000088.3:c.{location}del");
            assert_eq!(coding_consequence(&input), expected, "{input}");
        }
        for (input, expected) in [
            ("NM_000088.3:c.?_*2insA", Consequence::ThreePrimeUtr),
            ("NM_000088.3:c.-2_?insA", Consequence::FivePrimeUtr),
        ] {
            assert_eq!(coding_consequence(input), expected, "{input}");
        }
    }

    #[test]
    fn test_coding_delins_net_frame() {
        // delins net length = inserted_len - deleted_span; frameshift iff net % 3 != 0.
        // del 3, ins 1, net -2 → frameshift.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_102delinsA"),
            Consequence::Frameshift
        );
        // del 1, ins 3, net +2 → frameshift.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100delinsACG"),
            Consequence::Frameshift
        );
        // del 1, ins 2, net +1 → frameshift.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100delinsAC"),
            Consequence::Frameshift
        );
        // del 4, ins 3, net -1 → frameshift.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_103delinsACG"),
            Consequence::Frameshift
        );
        // del 4, ins 6, net +2 → frameshift.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_103delinsACGTAC"),
            Consequence::Frameshift
        );
        // del 3, ins 3, net 0 → in-frame (replacement, bucketed under deletion).
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_102delinsACG"),
            Consequence::InframeDeletion
        );
        // del 6, ins 3, net -3 → in-frame.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_105delinsACG"),
            Consequence::InframeDeletion
        );
    }

    #[test]
    fn test_coding_duplication() {
        // A duplication is an insertion of the copied span; frameshift iff
        // span % 3 != 0. Previously `dup` fell through to `Unknown`.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100dup"),
            Consequence::Frameshift
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_102dup"),
            Consequence::InframeInsertion
        );
    }

    #[test]
    fn test_coding_unknown_length_insertion_not_frameshift() {
        // When the inserted length is unknowable (`ins(10_20)`), we cannot
        // prove a frameshift, so the variant stays in its non-frameshift
        // category rather than being asserted as a frameshift.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_101ins(10_20)"),
            Consequence::InframeInsertion
        );
    }

    /// The legacy helper still has the pre-#2317 frame flags, but the exact
    /// stop-crossing guard must return Unknown before consulting those flags.
    #[test]
    fn test_coding_consequence_star_span_guard_precedes_legacy_arithmetic() {
        for (hgvs, legacy_frameshift) in [
            ("NM_000088.3:c.152_*1delCGT", false),
            ("NM_000088.3:c.152_*2delCGTA", true),
            ("NM_000088.3:c.152_*3delCGTAC", true),
            ("NM_000088.3:c.151_*3delCGTACG", false),
        ] {
            let variant = crate::parse_hgvs(hgvs).unwrap();
            assert_eq!(
                crate::python_helpers::get_indel_length(&variant),
                None,
                "{hgvs}"
            );
            assert_eq!(
                annotate_is_frameshift(&variant),
                legacy_frameshift,
                "{hgvs}"
            );
            assert_eq!(coding_consequence(hgvs), Consequence::Unknown, "{hgvs}");
        }
    }

    #[test]
    fn test_coding_npadded_deletion_inframe() {
        // An N-padded deletion (`delN[k]`) reports only a count of unknown
        // bases, so its net length is non-deterministic: `annotate_is_frameshift`
        // sees no length and returns `false` regardless of the
        // count. It therefore classifies as `InframeDeletion` (its in-frame
        // category) rather than being asserted a frameshift, even when the
        // count is not a multiple of 3.
        assert_eq!(
            coding_consequence("NM_000088.3:c.(100_102)delN[5]"),
            Consequence::InframeDeletion
        );
    }

    #[test]
    fn test_coding_non_indel_unknown() {
        // Substitutions and inversions carry no length change and have no
        // protein prediction in this path → Unknown.
        assert_eq!(
            coding_consequence("NM_000088.3:c.100A>G"),
            Consequence::Unknown
        );
        assert_eq!(
            coding_consequence("NM_000088.3:c.100_105inv"),
            Consequence::Unknown
        );
    }
}
