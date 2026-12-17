//! `VariantProjection` result type.

use crate::hgvs::variant::HgvsVariant;
use crate::normalize::NormalizationWarning;

/// Why each axis of a [`VariantProjection`] is `None`, when the engine
/// actually computed an explanation.
///
/// An axis is `None` for two very different reasons: it was never applicable to
/// this input (there is nothing to explain), or a derivation *was* attempted and
/// declined. Only the second case has an explanation, and it used to be logged
/// at `trace` level and dropped — so `ferro project` could report *that* an axis
/// was unavailable but never *why*, falling back to a string synthesized from
/// the axis code alone (#1198).
///
/// Each field names the like-named axis of [`VariantProjection`] and holds an
/// explanation written for a user to read. Variant-derived explanations pass
/// through the projector's `variant_decline_explanation`, which drops the
/// `FerroError` class label and excludes reference-data errors. The protein
/// metadata-identity refusal below is recorded separately: it explains why
/// writing that axis would rename a loaded reference key.
///
/// **`None` does not mean "no reason exists."** A field is `None` when that axis
/// is present, when it was never applicable to the input, *or* when its decline
/// is one this type does not record. `noncoding` is populated — for both a
/// single variant and an allele, whose members' reasons are carried up — and
/// `genomic` is populated at three sites — the withheld non-flanking genomic
/// insertion (#1264, in `project_variant_inner`), the two bare-transcript direct
/// paths where the axis declines because the *description* names no genomic
/// parent rather than because the reference lacks an alignment (#1713), and an
/// allele's carry-up of whichever member recorded one. `protein` records a
/// refused PAR-Y metadata identifier whose canonical spelling would name a
/// different raw reference key, including an allele member's carried-up refusal.
///
/// **Populated is not the same as complete.** The projector still has
/// articulated-but-unrecorded declines: on `genomic`, the re-anchor failure in
/// `frame_projection_owned`; elsewhere, the `cds_start_incomplete` gate that
/// drops `coding`/`protein`/`rna` together, and the non-initiator protein
/// decline. Wiring each of those is a judgement call about what is meaningful to
/// a user, not a mechanical extension, so callers must keep their own fallback
/// wording and must not read an absent reason as evidence that none was
/// computed.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct AxisDeclineReasons {
    pub genomic: Option<String>,
    pub coding: Option<String>,
    pub noncoding: Option<String>,
    pub protein: Option<String>,
    pub rna: Option<String>,
}

/// A variant resolved across coordinate systems.
///
/// Each coordinate axis is independently optional: a projection carries
/// whatever representations are derivable from the input and the available
/// reference data, and `None` means "this representation is not available"
/// (not an error). In particular `genomic` is `None` for a bare transcript
/// (e.g. bare-`NM_`) coding input, because the *description* names no genomic
/// parent for the axis to be written against (#327) — **not** because the
/// reference lacks an alignment, which it usually has. That misdescription is
/// what made a specified decline read as a capability gap (#1713); the recorded
/// reason on [`AxisDeclineReasons::genomic`] says which it is. Protein is still
/// predicted directly from the transcript's CDS (#498). For a genome-anchored
/// input `genomic` is the canonical g. representation.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct VariantProjection {
    pub genomic: Option<HgvsVariant>,
    pub coding: Option<HgvsVariant>,
    /// The `n.` (transcript-relative) representation on this transcript, when
    /// derivable. Populated for both coding transcripts (derived genome-free
    /// from the `c.` form via CDS-offset arithmetic, then normalized on the
    /// transcript's own reference (#1712), so a merge the `c.` reading frame
    /// made can come back as a cis allele of its members) and non-coding transcripts
    /// (the same `Tx` form also carried in `coding`). `None` when no transcript
    /// coordinate is available (e.g. an empty allele).
    ///
    /// Note: for a non-coding (`NR_`) transcript `coding` *also* holds this
    /// `Tx` form — a pre-existing quirk of the `coding` field's name. This axis
    /// gives callers a single field that always means "the `n.` form".
    pub noncoding: Option<HgvsVariant>,
    pub protein: Option<HgvsVariant>,
    /// The predicted RNA consequence `r.(…)` on this transcript, when derivable.
    /// CDS-relative numbering (matches `c.`); `None` when not representable
    /// (no transcript sequence, non-c./n. input, or an unresolved payload).
    pub rna: Option<HgvsVariant>,
    pub transcript_id: String,
    pub gene_symbol: Option<String>,
    /// Whether the variant is a frameshift.
    ///
    /// For a single variant with a predicted protein consequence, this is
    /// `true` iff that consequence is a frameshift form (`p.…fs…`). With no
    /// protein, it is `true` iff the net nucleotide length is known, non-zero
    /// and not a multiple of three, read from the `c.`/`n.` form, or from the
    /// variant's `g.` form whenever the `c.` length is unknown (in practice an
    /// offset across two bases such as `c.9_10+3del`, or a `c.16_*1` range;
    /// #2317). The `g.` length is read even when the projection exposes no `g.`
    /// axis (a bare `NM_` input). That fallback counts nucleotides and does not
    /// model splicing or the CDS reading frame. Exceptions: direct `n.`/`r.`
    /// projection on a non-coding transcript, poly-A fallback projections and
    /// whole-arm terminus projections always return `false` without evaluating
    /// the length.
    ///
    /// For an allele: a cis allele reads the flag off its combined protein
    /// consequence where one is built, else uses the members' net CDS-frame
    /// length, else the OR of the members' own flags (so a `p.?` allele can be
    /// `true` or `false`); a trans allele is the OR of its members' flags.
    pub is_frameshift: bool,
    pub is_intronic: bool,
    pub is_utr: bool,
    /// Whether this projection's edit reaches the translation initiation codon
    /// (CDS 1–3, exonic and non-offset). Set on the single-variant coding path
    /// via `edit_reaches_initiation_codon`; the allele-protein path reads it
    /// to collapse a cis allele's whole-protein consequence to the
    /// initiation-codon-unknown form (`p.(Met1?)` / `p.?`) when a member
    /// disrupts the start codon (#771 follow-on). On an aggregate (allele)
    /// projection this is the OR of its members — `true` when any member's edit
    /// reaches the initiation codon — and that value propagates outward so an
    /// enclosing nested allele's cis-collapse check can read it. `false` for
    /// non-coding and empty-allele projections, and for any aggregate whose
    /// members all leave the start codon untouched.
    pub affects_init: bool,
    /// Warnings emitted while normalizing the input for this projection (e.g.
    /// an auto-corrected reference-sequence mismatch, or — once the reduced-
    /// capability warning lands on the normalize path — a no-genome degrade).
    /// Empty when the input normalized cleanly. Populated at the projector's
    /// normalize entry points; deep projection-building helpers default it to
    /// empty and the entry point attaches the captured set.
    pub normalization_warnings: Vec<NormalizationWarning>,
    /// Why an axis above is `None`, for the axes whose derivation declined with
    /// an explanation. See [`AxisDeclineReasons`]; empty (all-`None`) on a
    /// projection where nothing was attempted and refused.
    pub axis_decline_reasons: AxisDeclineReasons,
}
