//! `VariantProjector` orchestrator.

use crate::data::cdot::CdotTranscript;
use crate::data::mapping::MappingInfo;
use crate::data::projection::Projector;
use crate::error::FerroError;
use crate::hgvs::accession_identity::{ensembl_par_y_base_version, AccessionIdentity};
use crate::hgvs::edit::{NaEdit, ProteinEdit};
use crate::hgvs::interval::{CdsInterval, TxInterval};
use crate::hgvs::location::{CdsPos, GenomePos, TxPos};
use crate::hgvs::variant::{
    is_frameshift, Accession, AllelePhase, AlleleVariant, CdsVariant, HgvsVariant, LocEdit,
    TxVariant,
};
use crate::normalize::{NormalizeConfig, Normalizer, RepartitionMode};
use crate::project::accession::{
    par_y_identity_decline, parse_accession, PAR_Y_IDENTITY_DECLINE_PREFIX,
};
use crate::project::edit::transform_edit_for_strand;
use crate::project::protein::{
    build_initiator_unknown, build_whole_protein_unknown, cds_has_recognized_start,
    cds_has_valid_start, codon_residues, combined_cis_residue_changes,
    edit_reaches_initiation_codon, edit_spans_cds_into_3utr, group_consecutive_by,
    predict_indel_protein, predict_stop_region_extension, predict_substitution_protein,
    read_cds_start_codon, render_silent_identity, try_project_cis_combined,
    whole_exon_deletion_span, CisCombined, CisResidueOutcome, RefProteinBundle,
};
use crate::project::result::{AxisDeclineReasons, VariantProjection};
use crate::reference::transcript::{GenomeBuild, Transcript};
use crate::reference::{GenomicPlacement, ReferenceProvider};
use std::collections::HashMap;
use std::sync::{Arc, RwLock};

/// Cache key for [`VariantProjector`]'s transcript cache:
/// `(transcript_id, parent_accession)`. The parent component is `None` for
/// non-variant-aware lookups and for inputs without a `genomic_context`; it
/// is `Some` only when the variant-aware path observes an NG/NC parent that
/// could steer the lookup to a non-primary cdot build (issue #332).
type TranscriptCacheKey = (String, Option<String>);

/// Shared transcript cache: the map [`VariantProjector`] and the
/// [`SharedTranscriptCacheProvider`] it hands its normalizer both read and
/// write, so one fetched transcript is served on both sides (issue #1860).
type SharedTranscriptCache = Arc<RwLock<HashMap<TranscriptCacheKey, Arc<Transcript>>>>;

/// Cache mechanics only: callers retain identity, build and error policy.
fn transcript_cache_get_or_fetch(
    cache: &SharedTranscriptCache,
    key: TranscriptCacheKey,
    fetch: impl FnOnce() -> Result<Arc<Transcript>, FerroError>,
) -> Result<Arc<Transcript>, FerroError> {
    if let Some(tx) = cache.read().expect("transcript cache poisoned").get(&key) {
        return Ok(Arc::clone(tx));
    }
    let tx = fetch()?;
    let mut guard = cache.write().expect("transcript cache poisoned");
    Ok(Arc::clone(guard.entry(key).or_insert(tx)))
}

/// Leaf metadata needs at preflight; optional aggregate consumption is deferred.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ProjectionMetadataUse {
    InputDerivedLeaves,
    PrimaryCdotOnly,
    Normal,
}

enum ArmTerminus {
    Pter,
    Qter,
    Whole,
}

fn cds_arm_terminus(variant: &CdsVariant) -> Option<ArmTerminus> {
    use crate::hgvs::location::SpecialPosition;
    let start = resolve_uncertain_boundary(&variant.loc_edit.location.start, "c.", "start").ok()?;
    let end = resolve_uncertain_boundary(&variant.loc_edit.location.end, "c.", "end").ok()?;
    match (start.special?, end.special?) {
        (SpecialPosition::Pter, SpecialPosition::Pter) => Some(ArmTerminus::Pter),
        (SpecialPosition::Qter, SpecialPosition::Qter) => Some(ArmTerminus::Qter),
        (SpecialPosition::Pter, SpecialPosition::Qter) => Some(ArmTerminus::Whole),
        _ => None,
    }
}

/// Derive the parent component of a [`TranscriptCacheKey`] from an accession —
/// its `genomic_context` (NG/NC parent) rendered to a string, or `None`. Kept
/// as one function so [`VariantProjector::parent_key_for`] and
/// [`SharedTranscriptCacheProvider`] key by byte-identical values (issue #332).
fn parent_key_for_accession(accession: &Accession) -> Option<String> {
    accession
        .genomic_context
        .as_deref()
        .map(|gc| gc.to_string())
}

/// A [`ReferenceProvider`] decorator that serves transcript lookups from a
/// transcript cache shared with a [`VariantProjector`].
///
/// The projector caches transcript fetches on its projection-side derivations
/// (`cached_get_transcript_for_variant`). The normalizer it holds, however,
/// fetches transcripts straight from the provider, so any axis the projector
/// re-derives by handing a variant to that normalizer re-paid the transcript
/// fetch — once per variant, however warm the projector's own cache was (issue
/// #1860). `reanchor_and_normalize_genomic` and `project_to_genomic_normalized`
/// have routed a normalization per projected variant since #737/#867.
///
/// Wrapping the projector's provider in this decorator and handing *that* to
/// the normalizer puts one shared transcript cache below both sides: a
/// transcript fetched on the projection side is served from the same map when
/// the normalizer asks for it, and vice versa. The cache is keyed by the same
/// parent-aware `(transcript_id, parent_accession)` identity the projector uses
/// (issue #332), so an NG/NC-parented input never reuses a different cdot
/// build's record.
///
/// Only the three transcript-fetch methods consult the cache; every other
/// method delegates straight to the wrapped provider so build-aware placement,
/// sequence and protein reads, and the version/gene-selector probes keep the
/// inner provider's behaviour verbatim.
///
/// A view made by [`Self::pinned_to`] additionally serves one transcript id
/// from a record the projector already resolved, bypassing the cache — see
/// that method for why.
#[derive(Clone)]
pub(crate) struct SharedTranscriptCacheProvider<P: ReferenceProvider> {
    inner: Arc<P>,
    cache: SharedTranscriptCache,
    pinned: Vec<(String, PinnedSource)>,
}

/// What a pinned view serves for its one transcript id.
#[derive(Clone)]
enum PinnedSource {
    /// The record the coordinates were derived from.
    Record(Arc<Transcript>),
    /// The selected build has no usable record: every read of the id refuses
    /// with this reason rather than falling back to another build's record.
    Missing(String),
}

/// The numeric version of a versioned transcript identifier (`2` for
/// `ENST00000000001.02_PAR_Y` and `NM_000001.2`); `None` without one.
fn numeric_version(id: &str) -> Option<u64> {
    let (_, rest) = id.split_once('.')?;
    let digits: &str = &rest[..rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len())];
    digits.parse().ok()
}

/// Whether a record read for the versioned `requested` transcript is another
/// version of it (same accession before the version, different identifier).
fn record_is_another_version(record_id: &str, requested: &str) -> bool {
    let base = |id: &str| id.split_once('.').map(|(base, _)| base.to_string());
    match (base(record_id), base(requested)) {
        (Some(record), Some(wanted)) => record == wanted && record_id != requested,
        _ => false,
    }
}

/// The non-allele variants of `variant`, depth first: `variant` itself when it
/// is not an allele.
fn collect_variant_leaves<'a>(variant: &'a HgvsVariant, leaves: &mut Vec<&'a HgvsVariant>) {
    match variant {
        HgvsVariant::Allele(allele) => {
            for member in &allele.variants {
                collect_variant_leaves(member, leaves);
            }
        }
        other => leaves.push(other),
    }
}

impl<P: ReferenceProvider> SharedTranscriptCacheProvider<P> {
    fn new(inner: P, cache: SharedTranscriptCache) -> Self {
        Self {
            inner: Arc::new(inner),
            cache,
            pinned: Vec::new(),
        }
    }

    /// A view of this provider that answers every fetch of `transcript_id` with
    /// `transcript` — the record and its bases, refusing sequence reads when the
    /// record carries none — and everything else as before.
    ///
    /// For normalizing a form whose accession cannot say which record it was
    /// derived from. The re-derived `n.` axis is reframed from a build-scoped
    /// transcript onto the bare accession, so the normalizer's own
    /// lookup would key it `(id, None)` and read the primary build's record
    /// even for a GRCh37 input. Pinning hands it the record the coordinates
    /// came from. The pinned record is not written to the shared cache, so the
    /// `(id, None)` entry other callers rely on is untouched.
    fn pinned_to(&self, transcript_id: &str, transcript: Arc<Transcript>) -> Self {
        self.with_pin(transcript_id, PinnedSource::Record(transcript))
    }

    /// This view with `transcript_id` also pinned to `source`; an earlier pin of
    /// the same id is replaced.
    fn with_pin(&self, transcript_id: &str, source: PinnedSource) -> Self {
        let mut pinned: Vec<(String, PinnedSource)> = self
            .pinned
            .iter()
            .filter(|(id, _)| id != transcript_id)
            .cloned()
            .collect();
        pinned.push((transcript_id.to_string(), source));
        Self {
            inner: Arc::clone(&self.inner),
            cache: Arc::clone(&self.cache),
            pinned,
        }
    }

    /// A view of this provider whose every read of `transcript_id` refuses with
    /// `reason`, and everything else as before.
    ///
    /// For normalizing an input whose selected build has no usable record of
    /// `transcript_id`: the wrapped provider would key the read by bare
    /// accession and answer from the primary build, so the input would be
    /// shifted along another build's bases.
    fn pinned_missing(&self, transcript_id: &str, reason: String) -> Self {
        self.with_pin(transcript_id, PinnedSource::Missing(reason))
    }

    /// The pinned transcript, or the pinned refusal, when `transcript_id` is the
    /// pinned id.
    fn pinned_for(&self, transcript_id: &str) -> Option<Result<Arc<Transcript>, FerroError>> {
        self.pinned
            .iter()
            .find(|(id, _)| id == transcript_id)
            .map(|(_, source)| match source {
                PinnedSource::Record(tx) => Ok(Arc::clone(tx)),
                PinnedSource::Missing(reason) => {
                    Err(FerroError::ReferenceNotFound { id: reason.clone() })
                }
            })
    }

    /// The pinned record's presence answer for `transcript_id`, when it is
    /// pinned: a record is present, and exact when it carries the requested
    /// version and the wrapped provider either reports it exact or answers
    /// for another build's record; a missing pin is neither. `None`
    /// when `transcript_id` is not pinned.
    fn pinned_presence(&self, transcript_id: &str) -> Option<(bool, bool)> {
        self.pinned
            .iter()
            .find(|(id, _)| id == transcript_id)
            .map(|(_, source)| match source {
                PinnedSource::Record(tx) => {
                    let version_matches = !transcript_id.contains('.') || tx.id == transcript_id;
                    // The wrapped provider's probe answers for its own record.
                    // Where that record is the pinned build's, its answer
                    // stands (a record can keep the requested identifier over
                    // a differently spelled stored key); only a probe that
                    // answers for another build's record defers to the pin.
                    let probe_answers_another_build = || {
                        tx.genome_build != GenomeBuild::Unknown
                            && self.inner.get_transcript(transcript_id).is_ok_and(|own| {
                                own.genome_build != GenomeBuild::Unknown
                                    && own.genome_build != tx.genome_build
                            })
                    };
                    (
                        true,
                        version_matches
                            && (self.inner.has_transcript_version_exact(transcript_id)
                                || probe_answers_another_build()),
                    )
                }
                PinnedSource::Missing(_) => (false, false),
            })
    }

    /// The pinned record's bases, when `id` is the pinned id — the sequence
    /// reads the normalizer makes by accession must agree with the record its
    /// coordinates came from.
    ///
    /// `None` means `id` is not pinned. A pinned record that carries no bases
    /// is an error rather than a fall-through: the wrapped provider keys the
    /// read by bare accession and can answer from another build's transcript,
    /// which would pair the pinned coordinates with foreign bases.
    fn pinned_bases(&self, id: &str) -> Option<Result<Arc<Transcript>, FerroError>> {
        self.pinned_for(id).map(|tx| {
            let tx = tx?;
            if tx.sequence.is_some() {
                Ok(tx)
            } else {
                Err(FerroError::ReferenceNotFound {
                    id: format!("{id} (pinned record carries no sequence)"),
                })
            }
        })
    }

    /// Serve `key` from the shared cache, or run `fetch`, insert its result and
    /// return it. Mirrors `VariantProjector::cached_get_transcript_for_variant`
    /// so both sides use the same read-then-`entry(..).or_insert_with` shape.
    fn get_or_fetch(
        &self,
        key: TranscriptCacheKey,
        fetch: impl FnOnce() -> Result<Arc<Transcript>, FerroError>,
    ) -> Result<Arc<Transcript>, FerroError> {
        transcript_cache_get_or_fetch(&self.cache, key, fetch)
    }
}

impl<P: ReferenceProvider> ReferenceProvider for SharedTranscriptCacheProvider<P> {
    fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
        if let Some(tx) = self.pinned_for(id) {
            return tx;
        }
        self.get_or_fetch((id.to_string(), None), || self.inner.get_transcript(id))
    }

    fn get_transcript_for_variant(
        &self,
        variant: &HgvsVariant,
    ) -> Result<Arc<Transcript>, FerroError> {
        if let Some(tx) = variant
            .accession()
            .and_then(|acc| self.pinned_for(&acc.transcript_accession()))
        {
            return tx;
        }
        // Only cache when the variant names a transcript accession; otherwise
        // there is no stable key to share, so fall through to the inner probe.
        match variant.accession() {
            Some(acc) => self.get_or_fetch(
                (acc.transcript_accession(), parent_key_for_accession(acc)),
                || self.inner.get_transcript_for_variant(variant),
            ),
            None => self.inner.get_transcript_for_variant(variant),
        }
    }

    fn get_transcript_for_accession(
        &self,
        accession: &Accession,
    ) -> Result<Arc<Transcript>, FerroError> {
        if let Some(tx) = self.pinned_for(&accession.transcript_accession()) {
            return tx;
        }
        self.get_or_fetch(
            (
                accession.transcript_accession(),
                parent_key_for_accession(accession),
            ),
            || self.inner.get_transcript_for_accession(accession),
        )
    }

    fn genomic_placement(&self, parent: &Accession) -> Option<GenomicPlacement> {
        self.inner.genomic_placement(parent)
    }

    fn genomic_placement_on_build(
        &self,
        parent: &Accession,
        build: Option<&str>,
    ) -> Option<GenomicPlacement> {
        self.inner.genomic_placement_on_build(parent, build)
    }

    fn infer_genome_build(&self, accession: &Accession) -> Option<&'static str> {
        self.inner.infer_genome_build(accession)
    }

    fn resolve_legacy_gene_selector(
        &self,
        selector: &str,
        ng_parent: Option<&Accession>,
    ) -> Option<String> {
        self.inner.resolve_legacy_gene_selector(selector, ng_parent)
    }

    fn sole_hosted_transcript(&self, ng_parent: &Accession) -> Option<String> {
        self.inner.sole_hosted_transcript(ng_parent)
    }

    fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
        if let Some(tx) = self.pinned_bases(id) {
            return tx?
                .get_sequence(start, end)
                .map(str::to_string)
                .ok_or_else(|| FerroError::InvalidCoordinates {
                    msg: format!("Position {start}-{end} out of range for {id}"),
                });
        }
        self.inner.get_sequence(id, start, end)
    }

    fn has_transcript(&self, id: &str) -> bool {
        match self.pinned_presence(id) {
            Some((present, _)) => present,
            None => self.inner.has_transcript(id),
        }
    }

    fn has_transcript_version_exact(&self, id: &str) -> bool {
        match self.pinned_presence(id) {
            Some((_, exact)) => exact,
            None => self.inner.has_transcript_version_exact(id),
        }
    }

    fn get_genomic_sequence(
        &self,
        contig: &str,
        start: u64,
        end: u64,
    ) -> Result<String, FerroError> {
        self.inner.get_genomic_sequence(contig, start, end)
    }

    fn has_genomic_data(&self) -> bool {
        self.inner.has_genomic_data()
    }

    fn get_protein_sequence(
        &self,
        accession: &str,
        start: u64,
        end: u64,
    ) -> Result<String, FerroError> {
        self.inner.get_protein_sequence(accession, start, end)
    }

    fn get_protein_length(&self, accession: &str) -> Result<u64, FerroError> {
        self.inner.get_protein_length(accession)
    }

    fn has_protein_data(&self) -> bool {
        self.inner.has_protein_data()
    }

    fn get_sequence_length(&self, id: &str) -> Result<u64, FerroError> {
        if let Some(tx) = self.pinned_bases(id) {
            return Ok(tx?.sequence_length());
        }
        self.inner.get_sequence_length(id)
    }
}

/// [`VariantProjector::normalize_or_fallback`] against an explicit normalizer,
/// for the axis that normalizes through a pinned provider view
/// ([`SharedTranscriptCacheProvider::pinned_to`]) rather than the projector's own.
fn normalize_or_fallback_with<Q: ReferenceProvider>(
    normalizer: &Normalizer<Q>,
    frame: &str,
    v: HgvsVariant,
) -> HgvsVariant {
    normalizer.normalize(&v).unwrap_or_else(|e| {
        log::warn!(
            "{frame}-frame renormalization failed for {v}; \
             emitting un-normalized form: {e}"
        );
        v
    })
}

/// Settle the members of an assembled `n.` allele that came back as alleles of
/// their own — a `c.` edit the `n.` axis re-derives into several (#1712) —
/// against the `phase` of the allele being built.
///
/// - **cis**: the member's edits are on the same molecule as every other
///   member's, so they become members of the outer allele
///   (`n.[4C>A;6C>A;8A>G]`, the shape a `g.` input's own genomic axis takes)
///   rather than a bracket inside a bracket, which renders as
///   `[NM_…:n.[4C>A;6C>A];NM_…:n.8A>G]`.
/// - **trans**: each member is one haplotype, and a haplotype of several edits
///   is exactly what a cis allele inside a trans allele denotes
///   (`c.[296T>G;476T>C;1083A>C];[296T>G;1083A>C]`, `DNA/alleles.md:56`), so
///   the member is kept whole: `n.[4C>A;6C>A];[8A>G]`.
/// - **any other phase**: the flat spelling `n.[4C>A;6C>A](;)8A>G` does not
///   parse, and the form that does read back keeps a bracket inside a bracket
///   (`[NM_…:n.[4C>A;6C>A](;)NM_…:n.8A>G]`). Which of those the axis should
///   emit is not settled, so the axis is refused with the reason instead.
///
/// The edits are not re-normalized across members, as the `c.` and `g.` allele
/// axes are not: each member is already normalized on its own reference.
fn fold_split_allele_members(
    variants: Vec<HgvsVariant>,
    phase: AllelePhase,
) -> Result<Vec<HgvsVariant>, String> {
    // What the `n.` derivation returns for one edit it re-derives into several.
    let is_split = |a: &AlleleVariant| a.phase == AllelePhase::Cis && !a.uncertain;
    match phase {
        AllelePhase::Cis => Ok(variants
            .into_iter()
            .flat_map(|v| match v {
                HgvsVariant::Allele(a) if is_split(&a) => a.variants,
                other => vec![other],
            })
            .collect()),
        AllelePhase::Trans => Ok(variants),
        other
            if variants
                .iter()
                .any(|v| matches!(v, HgvsVariant::Allele(a) if is_split(a))) =>
        {
            Err(format!(
                "an allele member's n. form is several edits, which has no flat \
                 form inside an allele of {other} phase"
            ))
        }
        _ => Ok(variants),
    }
}

/// Build a bare whole-protein-unknown `p.?` variant for an in-cis frameshift
/// allele (#855), reusing the protein accession and gene symbol of an existing
/// member protein consequence so no transcript fetch is needed. `member` is
/// expected to be an `HgvsVariant::Protein`; any other shape is returned as-is.
fn build_cis_whole_protein_unknown(member: &HgvsVariant) -> HgvsVariant {
    use crate::hgvs::edit::ProteinEdit;
    use crate::hgvs::interval::ProtInterval;
    use crate::hgvs::location::{AminoAcid, ProtPos};
    use crate::hgvs::variant::{LocEdit, ProteinVariant};
    match member {
        HgvsVariant::Protein(pv) => HgvsVariant::Protein(ProteinVariant {
            accession: pv.accession.clone(),
            gene_symbol: pv.gene_symbol.clone(),
            // The location is ignored for a whole-protein unknown; a placeholder
            // `Met1` point is fine. `LocEdit::new` (not `new_predicted`) renders
            // the bare `p.?`, not `p.(?)`.
            loc_edit: LocEdit::new(
                ProtInterval::point(ProtPos::new(AminoAcid::Met, 1)),
                ProteinEdit::whole_protein_unknown(),
            ),
        }),
        other => other.clone(),
    }
}

/// Classification of a cis-allele member for phase-aware frameshift aggregation
/// and combined-protein prediction (#1070). See [`classify_cis_member`].
enum CisMemberClass<'a> {
    /// An exonic in-CDS edit whose CDS-frame effect and combined-CDS splice are
    /// trustworthy. Carries the (1-based) CDS span, the edit, its net indel
    /// length, and whether it individually frameshifts. `hi == lo` for an
    /// insertion (span collapsed to the anchor).
    SimpleExonic {
        lo: i64,
        hi: i64,
        edit: &'a NaEdit,
        indel_len: i64,
        is_fs: bool,
    },
    /// Removes zero CDS bases (pure intron, pure 5'UTR, or pure 3'UTR): no
    /// CDS-frame / protein effect. Contributes 0 to the net and is ignored in
    /// the combined build.
    ProteinIrrelevant,
    /// Anything whose CDS-frame effect or combined-CDS splice is untrustworthy
    /// (whole-exon deletion, init- or stop-codon-touching, CDS↔UTR-spanning,
    /// one-offset exon boundary, non-literal insert, uncertain/range boundary,
    /// non-`Cds` coding). Makes the net indeterminate and blocks the combined
    /// path — the allele takes the conservative fallback.
    Opaque,
}

/// Classify a cis-allele member from its `.coding` projection (#1070).
///
/// Rules are evaluated top-to-bottom, first match wins; the trailing rule makes
/// the classification total. Reuses the exact CDS-position predicates the
/// single-variant protein path uses (`whole_exon_deletion_span`,
/// `edit_reaches_initiation_codon`, `edit_spans_cds_into_3utr`) rather than the
/// coarse any-endpoint `is_intronic`/`is_utr` booleans, which cannot tell a
/// CDS↔UTR-spanning member from a pure-UTR one. `ref_cds_len` is the reference
/// CDS length (including the stop codon), used for the terminal-stop-codon test.
fn classify_cis_member(proj: &VariantProjection, ref_cds_len: i64) -> CisMemberClass<'_> {
    // Rule 1: must be a c. coding variant with resolved point endpoints and a
    // determinate (non-uncertain) edit; else Opaque.
    let cds = match proj.coding.as_ref() {
        Some(HgvsVariant::Cds(cds)) => cds,
        _ => return CisMemberClass::Opaque,
    };
    let (start, end, edit) = match (
        cds.loc_edit.location.start.inner(),
        cds.loc_edit.location.end.inner(),
        cds.loc_edit.edit.inner(),
    ) {
        (Some(start), Some(end), Some(edit)) => (start, end, edit),
        _ => return CisMemberClass::Opaque,
    };
    // A non-literal inserted sequence can't be spliced into the combined CDS
    // (`build_mutated_cds_with_ref` requires a literal). Only Insertion/Delins
    // carry one in the supported set.
    match edit {
        NaEdit::Insertion { sequence } | NaEdit::Delins { sequence, .. }
            if !sequence.is_literal() =>
        {
            return CisMemberClass::Opaque;
        }
        _ => {}
    }
    let member_is_intronic = start.offset.is_some() || end.offset.is_some();

    // Rule 2: canonical whole-exon deletion — real frame effect but its
    // offset-coordinate length is untrustworthy.
    if whole_exon_deletion_span(edit, start, end).is_some() {
        return CisMemberClass::Opaque;
    }
    // Rule 3: touches the initiation codon (handled by `cis_init_unknown`). The
    // `!utr3` pre-guard is required because a `*N` 3'UTR position stores the
    // small `*N` number in `base`, which `edit_reaches_initiation_codon` (no
    // utr3 guard) would otherwise mistake for CDS 1-3.
    if !start.utr3
        && !end.utr3
        && edit_reaches_initiation_codon(edit, start, end, member_is_intronic)
    {
        return CisMemberClass::Opaque;
    }
    // Rule 4: CDS→3'UTR stop-spanning (stop-loss / extension the CDS-only build
    // can't model).
    if edit_spans_cds_into_3utr(start, end, member_is_intronic) {
        return CisMemberClass::Opaque;
    }
    // Rule 5: an in-CDS edit reaching the terminal stop codon
    // `[ref_cds_len-2, ref_cds_len]` (not caught by rule 4 — both endpoints
    // in-CDS). Guarded to true CDS coordinates so the base range test is
    // meaningful.
    if !start.utr3
        && !end.utr3
        && start.offset.is_none()
        && end.offset.is_none()
        && start.base.min(end.base) <= ref_cds_len
        && end.base.max(start.base) >= ref_cds_len - 2
    {
        return CisMemberClass::Opaque;
    }
    // Rule 6: removes zero CDS bases — provably a single intron / pure 5'UTR /
    // pure 3'UTR. A both-intronic span is intron-only ONLY when it cannot cross
    // an exonic base: both endpoints anchored to the same CDS base (one intron),
    // or the single intron strictly between consecutive CDS bases `N` and `N+1`
    // (5' end `N+k`, 3' end `(N+1)-k`). A multi-exon-spanning intronic deletion
    // (e.g. `c.5+10_20-10del`, which removes whole exons between bases 5 and 20)
    // has a real frame effect, so it must NOT be treated as irrelevant — it falls
    // through to rule 8 (Opaque) → conservative fallback.
    let pure_intron = start.offset.is_some()
        && end.offset.is_some()
        && (start.base == end.base
            || (end.base == start.base + 1
                && start.offset.unwrap_or(0) > 0
                && end.offset.unwrap_or(0) < 0));
    let pure_5utr = start.offset.is_none()
        && end.offset.is_none()
        && start.base <= 0
        && end.base <= 0
        && !start.utr3
        && !end.utr3;
    let pure_3utr = start.utr3 && end.utr3;
    if pure_intron || pure_5utr || pure_3utr {
        return CisMemberClass::ProteinIrrelevant;
    }
    // Rule 7: both endpoints exonic in-CDS with a supported literal edit.
    let both_exonic_in_cds = start.offset.is_none()
        && end.offset.is_none()
        && start.base > 0
        && end.base > 0
        && !start.utr3
        && !end.utr3;
    let supported = matches!(
        edit,
        NaEdit::Deletion { .. }
            | NaEdit::Insertion { .. }
            | NaEdit::Duplication { .. }
            | NaEdit::Delins { .. }
            | NaEdit::Inversion { .. }
            | NaEdit::Substitution { .. }
    );
    if both_exonic_in_cds && supported {
        let indel_len = proj
            .coding
            .as_ref()
            .and_then(crate::python_helpers::get_indel_length);
        if let Some(indel_len) = indel_len {
            // Collapse an insertion's `[A, A+1]` span to the anchor `A` (mirrors
            // `predict_indel_protein`; the combined splicer inserts after `lo`).
            let (lo, hi) = if matches!(edit, NaEdit::Insertion { .. }) {
                (start.base, start.base)
            } else {
                (start.base, end.base)
            };
            return CisMemberClass::SimpleExonic {
                lo,
                hi,
                edit,
                indel_len,
                is_fs: proj.is_frameshift,
            };
        }
    }
    // Rule 8: terminal catch-all — most importantly a one-offset exon-boundary
    // member (e.g. `c.5_5+2del`), which removes intronic bases the combined CDS
    // splice cannot place. Its own length counts the offsets (#2317), but that
    // is a nucleotide count, not a CDS-frame one.
    CisMemberClass::Opaque
}

/// The protein accession to stamp on a combined cis consequence (#1070): taken
/// from a member's own `.protein` (byte-consistent with how each member and
/// [`build_cis_whole_protein_unknown`] name it), falling back to the transcript
/// id — the single-variant `prot_acc` resolution uses locals not in scope here.
fn cis_member_protein_accession(
    inner_projections: &[VariantProjection],
    transcript_id: &str,
) -> String {
    inner_projections
        .iter()
        .find_map(|p| match p.protein.as_ref() {
            Some(HgvsVariant::Protein(pv)) => Some(pv.accession.to_string()),
            _ => None,
        })
        .unwrap_or_else(|| transcript_id.to_string())
}

/// Whether a predicted protein consequence is a frameshift form (`p.…fs…`).
///
/// The frameshift protein forms are exactly [`ProteinEdit::Frameshift`] and
/// [`ProteinEdit::FrameshiftAlternatives`]. An [`ProteinEdit::Extension`]
/// (stop-loss), an in-frame delins/deletion/insertion/duplication, a
/// substitution, and the whole-protein-unknown/identity forms are **not**
/// frameshifts — even when the underlying nucleotide length change is not
/// divisible by three (a stop-codon duplication is an extension, not a
/// frameshift; extension.md:18,57-59).
fn protein_consequence_is_frameshift(protein: &HgvsVariant) -> bool {
    matches!(
        protein,
        HgvsVariant::Protein(pv)
            if matches!(
                pv.loc_edit.edit.inner(),
                Some(ProteinEdit::Frameshift { .. })
                    | Some(ProteinEdit::FrameshiftAlternatives { .. })
            )
    )
}

/// The `is_frameshift` flag for a projected single coding variant, derived from
/// the predicted protein **consequence** rather than a bare `net % 3` heuristic.
///
/// When a protein consequence was predicted, the flag is `true` iff that
/// consequence is a frameshift form ([`protein_consequence_is_frameshift`]),
/// keeping the flag consistent with `.protein`: an extension or an in-frame
/// stop-delins is not reported as a frameshift even though its nucleotide length
/// is not a multiple of three.
///
/// When no protein was predicted (intronic / UTR / non-coding / a prediction the
/// projector declined), the flag falls back to the net nucleotide length: `true`
/// iff it is known, non-zero and not a multiple of three. That is a count of
/// nucleotides gained or lost, not a statement about the CDS reading frame —
/// for an intronic deletion it says nothing about splicing. The length is read
/// from the transcript-axis form (`fallback`) first. Whenever that length is
/// unknown — in practice because the span needs the transcript's structure
/// (#2317: an offset across two bases such as `c.9_10+3del`, or a `c.16_*1`
/// range) — `genomic_len` supplies the net length in the genome frame, which
/// numbers every nucleotide (`c.9_10+3del` is `g.1008_1012del`, -5). It is
/// called only when needed: the projection's own `g.` form where there is one,
/// else the span of the variant's endpoints mapped onto the genome through the
/// transcript's exons ([`VariantProjector::bare_transcript_genome_span`]), so a
/// bare `NM_` input, which exposes no `g.` axis (#327), gets the same flag as
/// its `g.` spelling. With neither length known the flag is `false`.
fn frameshift_flag_from_consequence(
    protein: &Option<HgvsVariant>,
    fallback: &HgvsVariant,
    genomic_len: impl FnOnce() -> Option<i64>,
) -> bool {
    if let Some(p) = protein {
        return protein_consequence_is_frameshift(p);
    }
    if crate::python_helpers::get_indel_length(fallback).is_some() {
        is_frameshift(fallback)
    } else {
        matches!(genomic_len(), Some(n) if n != 0 && n % 3 != 0)
    }
}

/// Sort projected genomic allele members into ascending genomic order
/// (recommendations/DNA/alleles.md:118 "Variants should be listed in genomic
/// order"). A minus-strand transcript projects members in descending genomic
/// order, so this re-canonicalizes. Stable (`sort_by_key`); a non-Genome or
/// unresolved-start member sorts to the end without reordering among such
/// members. Scoped to the projection allele path — not the global normalizer —
/// to bound blast radius, and applied by the caller to cis alleles only (#851).
fn sort_genomic_allele_members(members: &mut [HgvsVariant]) {
    members.sort_by_key(|m| match m {
        HgvsVariant::Genome(g) => g
            .loc_edit
            .location
            .start
            .inner()
            .map(|p| p.base)
            .unwrap_or(u64::MAX),
        _ => u64::MAX,
    });
}

/// A single changed residue in an in-cis substitution combination: its 1-based
/// protein position and the reference/alternative amino acids.
struct SubSpan {
    pos: u64,
    ref_aa: crate::hgvs::location::AminoAcid,
    alt_aa: crate::hgvs::location::AminoAcid,
}

/// Render already-grouped runs of changed residues into a protein consequence.
///
/// Shared by the description-level [`combine_cis_substitution_proteins`] and the
/// codon-level [`combine_cis_substitutions_by_codon`]. Each run of a single
/// residue renders as a substitution; a run of consecutive residues renders as
/// one delins; multiple runs are bracketed into a cis allele so residues
/// separated by an unchanged residue stay individual (delins.md). `groups` must
/// be non-empty with each inner run sorted ascending and non-empty.
fn render_cis_substitution_groups(
    groups: &[Vec<SubSpan>],
    accession: &crate::hgvs::variant::Accession,
    gene_symbol: &Option<String>,
) -> HgvsVariant {
    use crate::hgvs::edit::{AminoAcidSeq, ProteinEdit};
    use crate::hgvs::interval::ProtInterval;
    use crate::hgvs::location::{AminoAcid, ProtPos};
    use crate::hgvs::variant::{LocEdit, ProteinVariant};

    let render_group = |g: &[SubSpan]| -> ProteinVariant {
        if g.len() == 1 {
            let s = &g[0];
            ProteinVariant {
                accession: accession.clone(),
                gene_symbol: gene_symbol.clone(),
                loc_edit: LocEdit::new_predicted(
                    ProtInterval::point(ProtPos::new(s.ref_aa, s.pos)),
                    ProteinEdit::Substitution {
                        reference: s.ref_aa,
                        alternative: s.alt_aa,
                    },
                ),
            }
        } else {
            let first = &g[0];
            let last = &g[g.len() - 1];
            let inserted: Vec<AminoAcid> = g.iter().map(|s| s.alt_aa).collect();
            ProteinVariant {
                accession: accession.clone(),
                gene_symbol: gene_symbol.clone(),
                loc_edit: LocEdit::new_predicted(
                    ProtInterval::new(
                        ProtPos::new(first.ref_aa, first.pos),
                        ProtPos::new(last.ref_aa, last.pos),
                    ),
                    ProteinEdit::Delins {
                        sequence: AminoAcidSeq::new(inserted),
                    },
                ),
            }
        }
    };

    if groups.len() == 1 {
        HgvsVariant::Protein(render_group(&groups[0]))
    } else {
        let variants: Vec<HgvsVariant> = groups
            .iter()
            .map(|g| HgvsVariant::Protein(render_group(g)))
            .collect();
        HgvsVariant::Allele(AlleleVariant::new(variants, AllelePhase::Cis))
    }
}

/// Group changed residues (distinct, ascending) into runs of consecutive
/// positions. Residues separated by an unchanged residue land in different runs.
///
/// Shares [`group_consecutive_by`] with the identity renderer so changed and
/// unchanged residues are grouped by one rule (#1099).
fn group_consecutive_residues(spans: Vec<SubSpan>) -> Vec<Vec<SubSpan>> {
    group_consecutive_by(spans, |s| s.pos)
}

/// Combine the per-member protein consequences of an **in-cis** allele into a
/// single description when the members are adjacent single substitutions (#855).
///
/// Per HGVS `delins.md`, adjacent in-cis residue changes are described as one
/// combined delins (`p.(Asp92_Tyr93delinsTyrCys)`), not a bracketed list
/// (`p.[(Asp92Tyr);(Tyr93Cys)]`, explicitly "not correct"); variants separated
/// by one or more unchanged residues are described individually.
///
/// Returns:
/// - `Some(single delins/substitution)` when all members are single
///   substitutions that collapse to one contiguous run;
/// - `Some(allele)` when they form multiple contiguous runs (each rendered, then
///   bracketed) — separated runs stay individual;
/// - `None` (caller keeps the existing bracketed allele) when any member is not a
///   single point substitution, two members hit the *same* residue (ambiguous —
///   needs codon-level combination via [`combine_cis_substitutions_by_codon`],
///   not description merging), or there is nothing to merge (every run is a
///   single residue, i.e. the existing bracket is already the correct
///   individual-variant rendering).
fn combine_cis_substitution_proteins(members: &[HgvsVariant]) -> Option<HgvsVariant> {
    use crate::hgvs::edit::ProteinEdit;
    use crate::hgvs::variant::Accession;

    let mut spans: Vec<SubSpan> = Vec::with_capacity(members.len());
    let mut accession: Option<Accession> = None;
    let mut gene_symbol: Option<String> = None;
    for m in members {
        let HgvsVariant::Protein(pv) = m else {
            return None;
        };
        let edit = pv.loc_edit.edit.inner()?;
        let ProteinEdit::Substitution {
            reference,
            alternative,
        } = edit
        else {
            return None;
        };
        let start = pv.loc_edit.location.start.inner()?;
        let end = pv.loc_edit.location.end.inner()?;
        if start.number != end.number {
            return None; // not a point substitution
        }
        if accession.is_none() {
            accession = Some(pv.accession.clone());
            gene_symbol = pv.gene_symbol.clone();
        }
        spans.push(SubSpan {
            pos: start.number,
            ref_aa: *reference,
            alt_aa: *alternative,
        });
    }
    if spans.len() < 2 {
        return None;
    }
    spans.sort_by_key(|s| s.pos);

    // Two substitutions on the same residue: this needs codon-level combination,
    // which per-member description merging cannot do. Bail so the caller routes
    // through `combine_cis_substitutions_by_codon` (#1076) or keeps the bracket.
    if spans.windows(2).any(|w| w[0].pos == w[1].pos) {
        return None;
    }

    let groups = group_consecutive_residues(spans);
    // Nothing merged → the existing bracket of individual substitutions is already
    // the spec-correct rendering for separated variants.
    if groups.iter().all(|g| g.len() == 1) {
        return None;
    }

    let accession = accession?;
    Some(render_cis_substitution_groups(
        &groups,
        &accession,
        &gene_symbol,
    ))
}

/// If every cis member is a single-base exonic substitution, return their
/// `(1-based CDS position, alternative base)` pairs (#1076); otherwise `None`.
///
/// Used to gate [`combine_cis_substitutions_by_codon`], which needs the raw base
/// changes — not the per-member protein predictions — to translate a shared
/// codon once. Any non-substitution or multi-base member disqualifies the whole
/// allele, so mixed alleles fall back to the existing paths.
fn cis_substitution_members(
    classes: &[CisMemberClass],
) -> Option<Vec<(i64, crate::hgvs::edit::Base)>> {
    let mut subs = Vec::with_capacity(classes.len());
    for class in classes {
        match class {
            CisMemberClass::SimpleExonic {
                lo,
                hi,
                edit: NaEdit::Substitution { alternative, .. },
                ..
            } if lo == hi => subs.push((*lo, *alternative)),
            _ => return None,
        }
    }
    Some(subs)
}

/// Combine in-cis single-base substitution members into per-residue protein
/// consequences, computing each residue's amino acid on the **combined codon**
/// (all member base changes applied to the one reference codon) before
/// translating (#1076).
///
/// Unlike description-level merging ([`combine_cis_substitution_proteins`]), this
/// recovers the correct amino acid when two or three members hit the **same**
/// codon — e.g. `GAT` with `c.4G>C` + `c.6T>A` → `CAA` = Gln, a single
/// `p.(Asp2Gln)`, not the spec-forbidden `p.[(Asp2His);(Asp2Glu)]`. It groups by
/// CDS codon index (`(cds_pos-1)/3`), so it is axis-independent and also handles
/// a codon split across an intron (members arbitrarily far apart on the genome
/// still share a codon).
///
/// Returns `None` — the caller keeps its existing (bracketed / per-member)
/// behavior — when the combined codon cannot faithfully describe the change:
///
/// - fewer than two members;
/// - a codon's reference bases cannot be read;
/// - two members hit the **same CDS base** (contradictory in cis: two alts on one
///   molecule), mirroring the overlap rejection in
///   [`try_project_cis_combined`];
/// - a combined codon turns a reference **stop** into a sense codon (stop-loss),
///   which the spec describes as a C-terminal extension built by reading through
///   the 3'UTR — plumbing this codon-local function does not have.
fn combine_cis_substitutions_by_codon(
    transcript: &Transcript,
    members: &[(i64, crate::hgvs::edit::Base)],
    protein_accession: &str,
) -> Option<HgvsVariant> {
    use crate::hgvs::location::AminoAcid;
    use crate::project::protein::{apply_substitution, read_ref_codon, translate};
    use std::collections::BTreeMap;

    if members.len() < 2 {
        return None;
    }

    // Group each member's (frame, alt base) by CDS codon index; BTreeMap keeps
    // codons in ascending residue order.
    let mut by_codon: BTreeMap<i64, Vec<(u8, crate::hgvs::edit::Base)>> = BTreeMap::new();
    for (cds_pos, alt) in members {
        if *cds_pos < 1 {
            return None;
        }
        let codon_index = (cds_pos - 1) / 3;
        let frame = ((cds_pos - 1) % 3) as u8;
        let codon = by_codon.entry(codon_index).or_default();
        // Two members at the same CDS base are contradictory in cis (two alts on
        // one molecule) — an overlap the combined codon cannot represent. Bail so
        // the caller keeps the bracketed all-or-nothing form rather than silently
        // apply one alt (last-write-wins), matching the overlap rejection in
        // `try_project_cis_combined`.
        if codon.iter().any(|(f, _)| *f == frame) {
            return None;
        }
        codon.push((frame, *alt));
    }

    let accession = parse_accession(protein_accession);
    let gene_symbol = transcript.gene_symbol.clone();

    // Per codon: apply all member base changes to the reference codon, translate
    // once, and keep the residues whose amino acid actually changes. Also record
    // the codons whose reference triplet the members actually rewrote, which is
    // what an all-synonymous result is described by (#1099). That set is derived
    // by comparing triplets — the same rule `rewritten_codons` applies to a whole
    // mutated CDS, applied one codon at a time here because this path never
    // builds one — and NOT from `by_codon` membership, which is member-derived:
    // a member whose alternative base equals the reference rewrites nothing.
    let mut changed: Vec<SubSpan> = Vec::new();
    let mut rewritten: Vec<(u64, AminoAcid)> = Vec::new();
    for (codon_index, subs) in &by_codon {
        let codon_first_cds_pos = codon_index * 3 + 1;
        let (ref_codon, _frame) = read_ref_codon(transcript, codon_first_cds_pos).ok()?;
        let mut alt_codon = ref_codon.clone();
        for (frame, alt) in subs {
            alt_codon = apply_substitution(&alt_codon, *frame, *alt);
        }
        let ref_aa = translate(&ref_codon).unwrap_or(AminoAcid::Xaa);
        let alt_aa = translate(&alt_codon).unwrap_or(AminoAcid::Xaa);
        let pos = (*codon_index + 1) as u64;
        // A combined codon that turns a reference STOP into a sense codon is
        // stop-loss: the spec requires a C-terminal extension
        // (`p.(TerNNNXxxextTer<k>)`, substitution.md "a no-stop variant ... is
        // described as an extension"), which needs read-through into the 3'UTR —
        // plumbing this codon-local function does not have. Decline so the caller
        // falls back to the per-member path, whose `predict_substitution_protein`
        // builds the extension correctly.
        //
        // A member in the *terminal* stop codon never reaches here (it classifies
        // Opaque via `classify_cis_member` rule 5, so `cis_substitution_members`
        // already bails). This guards the remaining case: a stop codon *interior*
        // to the annotated CDS (e.g. a selenoprotein `TGA`, which `translate`
        // reports as `Ter`), which rule 5's terminal-range test does not cover.
        if ref_aa == AminoAcid::Ter && alt_aa != AminoAcid::Ter {
            return None;
        }
        if alt_codon != ref_codon {
            rewritten.push((pos, ref_aa));
        }
        if ref_aa != alt_aa {
            changed.push(SubSpan {
                pos,
                ref_aa,
                alt_aa,
            });
        }
    }

    // A combined codon that becomes a terminator ends translation: no residue
    // downstream of it is expressed, so none may appear in the consequence.
    // `frameshift.md:22` — an immediate stop is the nonsense substitution
    // `p.(<aa><pos>Ter)`, never a delins or bracket naming a residue past the
    // stop the same change introduces (`p.[(Val2Ter);(Lys3=)]`, #1905). `changed`
    // is in ascending residue order (built from the ascending `by_codon`
    // BTreeMap), so truncating after the first introduced `Ter` drops exactly the
    // downstream residues while keeping any changed residue 5' of it. A reference
    // stop that stays a stop is synonymous and never enters `changed`; a
    // stop-loss already returned `None` above, so the only `Ter` here is a
    // premature one this combination introduced.
    if let Some(stop_index) = changed.iter().position(|s| s.alt_aa == AminoAcid::Ter) {
        changed.truncate(stop_index + 1);
    }

    // No residue changed: the combined product is synonymous, so name every codon
    // the members rewrote — `p.(Leu2=)`, the range `p.(Leu2_Arg3=)`, or the
    // bracket `p.[(Leu2=);(Ala5=)]` when an untouched codon separates them
    // (#1099). The shared renderer keeps this in step with the residue-level
    // combiner, which reaches the same shapes from a whole mutated CDS.
    if changed.is_empty() {
        // No translated protein is in scope on this path: it reads one
        // reference codon at a time. The whole-molecule anchor is unreachable
        // here anyway — an empty set needs every member to leave its triplet
        // byte-identical, which `cis_substitution_members` does not produce.
        return Some(render_silent_identity(
            rewritten,
            None,
            &accession,
            &gene_symbol,
        ));
    }

    let groups = group_consecutive_residues(changed);
    Some(render_cis_substitution_groups(
        &groups,
        &accession,
        &gene_symbol,
    ))
}

/// Describe an **in-cis** allele of arbitrary length-preserving members as a
/// single protein consequence over the residues its *combined* product changes
/// (#1079).
///
/// This is the general form of [`combine_cis_substitutions_by_codon`]: it does
/// not require the members to be single-base substitutions, so it also covers a
/// `delins` that normalization decomposed into a cis allele of mixed sub-edits
/// (e.g. `c.415_419delinsATATG` → `c.[415T>A;417_419inv]`). Describing such an
/// allele member-by-member predicts each member against the *reference* codon,
/// which yields a spec-forbidden bracketed protein allele
/// (`protein/substitution.md`: `p.[Arg76Ser;Cys77Trp]` "is not correct") and can
/// even name the wrong amino acid — exactly the "conflicting and incorrect
/// predictions" `DNA/delins.md` introduces the coalescing rule to prevent.
///
/// The changed residues come from [`combined_cis_residue_changes`] (a
/// residue-wise diff of the combined product against the reference protein) and
/// are rendered by the shared [`render_cis_substitution_groups`]: one changed
/// residue → a substitution, a contiguous run → one delins. When nothing
/// changed, the same diff's rewritten codons are rendered by
/// [`render_silent_identity`] — `p.(Leu2=)`, `p.(Leu2_Arg3=)` or
/// `p.[(Leu2=);(Ala5=)]` (#1099).
///
/// Returns `None` — the caller keeps its existing (bracketed / per-member)
/// behavior — when the combined product is not a length-preserving residue-wise
/// change (see [`combined_cis_residue_changes`]), or when the changed residues
/// form **more than one run**: residues separated by an unchanged residue are
/// described individually (`DNA/delins.md`), which is what the existing bracket
/// already does (#855).
fn combine_cis_members_by_residue(
    transcript: &Transcript,
    bundle: &RefProteinBundle,
    members: &[(i64, i64, &NaEdit)],
    protein_accession: &str,
) -> CisResidueRendering {
    let diff = match combined_cis_residue_changes(transcript, bundle, members) {
        CisResidueOutcome::Diff(diff) => diff,
        // Passed straight through: the caller must BUILD this one, because its
        // decline path names members individually and past a terminator the
        // combination introduces there is no residue to be a consequence of.
        CisResidueOutcome::TerminatorMoved => return CisResidueRendering::TerminatorMoved,
        CisResidueOutcome::NotResidueWise => return CisResidueRendering::Declined,
    };
    let accession = parse_accession(protein_accession);
    let gene_symbol = transcript.gene_symbol.clone();

    // Nothing changed: the combined product is silent, so describe the codons the
    // members rewrote — grouped into runs, never the 5'-most member's residue
    // alone, and never `p.(=)` while a codon can be named (#1099).
    if diff.changed.is_empty() {
        let Some(residues) = codon_residues(&diff.rewritten_codons, &bundle.ref_protein_with_stop)
        else {
            return CisResidueRendering::Declined;
        };
        let initiator = bundle.ref_protein_with_stop.first().copied();
        return CisResidueRendering::Rendered(Box::new(render_silent_identity(
            residues,
            initiator,
            &accession,
            &gene_symbol,
        )));
    }

    let spans: Vec<SubSpan> = diff
        .changed
        .into_iter()
        .map(|(pos, ref_aa, alt_aa)| SubSpan {
            pos,
            ref_aa,
            alt_aa,
        })
        .collect();
    let groups = group_consecutive_residues(spans);
    if groups.len() != 1 {
        // Separated residues are described individually — the caller's existing
        // bracketed allele is already the spec-correct rendering (#855). This is
        // a description choice made on a product that WAS built, which is what
        // separates it from `TerminatorMoved` above.
        return CisResidueRendering::Declined;
    }
    CisResidueRendering::Rendered(Box::new(render_cis_substitution_groups(
        &groups,
        &accession,
        &gene_symbol,
    )))
}

/// What [`combine_cis_members_by_residue`] concluded.
///
/// Three outcomes rather than an `Option`, because the caller's fallback for a
/// decline is to describe the members **separately** and that is the wrong
/// answer for exactly one of the two things an `Option::None` used to carry.
enum CisResidueRendering {
    /// One protein consequence over the combined product's changed residues.
    ///
    /// Boxed because `HgvsVariant` is ~560 bytes while the other two variants
    /// carry nothing, and every caller moves the value straight out.
    Rendered(Box<HgvsVariant>),
    /// The combined product moves the terminator (premature stop or stop-loss).
    /// It has its own spec form; the caller must build it rather than fall back.
    TerminatorMoved,
    /// Nothing this path can say. The caller keeps its existing behaviour.
    Declined,
}

/// Map an LRG transcript accession (`LRG_<gnum>t<tnum>`) to its protein
/// accession (`LRG_<gnum>p<tnum>`). LRG defines `p<k>` as the translation of
/// `t<k>`, so the index is shared — a structural fact of the accession, not a
/// cdot inference (the LRG mapping table carries no protein column). Returns
/// `None` for any accession that is not an `LRG_<digits>t<digits>` (#860).
fn lrg_protein_accession(lrg_transcript: &str) -> Option<String> {
    let rest = lrg_transcript.strip_prefix("LRG_")?;
    let (gnum, tnum) = rest.split_once('t')?;
    if gnum.is_empty()
        || tnum.is_empty()
        || !gnum.bytes().all(|b| b.is_ascii_digit())
        || !tnum.bytes().all(|b| b.is_ascii_digit())
    {
        return None;
    }
    Some(format!("LRG_{gnum}p{tnum}"))
}

pub struct VariantProjector<P: ReferenceProvider + Clone> {
    projector: Projector,
    provider: P,
    normalizer: Normalizer<SharedTranscriptCacheProvider<P>>,
    /// Cache of fetched transcripts keyed by `(transcript_id, parent_accession)`.
    ///
    /// `project_single_inner` looks up each overlapping transcript via the
    /// provider once per variant; for `project_all` workloads (hundreds of
    /// overlapping transcripts per variant on dense chromosomes) the same
    /// transcript ID is fetched repeatedly. Caching collapses N→1 fetches
    /// per unique key over the projector's lifetime.
    ///
    /// The parent-accession component is non-`None` only on the variant-aware
    /// lookup path (`cached_get_transcript_for_variant`), where the variant's
    /// `genomic_context` (NG/NC parent) can steer
    /// `ReferenceProvider::get_transcript_for_variant` to a different cdot
    /// build for the same `transcript_id` (issue #332). Inputs without a
    /// `genomic_context` and the legacy `cached_get_transcript` entry point
    /// both cache under `(transcript_id, None)`, so they share entries.
    ///
    /// Held behind an [`Arc`] so the same map is shared with the
    /// [`SharedTranscriptCacheProvider`] the normalizer runs on: a transcript
    /// fetched on either side is served from this one map on the other, rather
    /// than each re-paying the fetch (issue #1860).
    transcript_cache: SharedTranscriptCache,
    /// Cache of the translated reference protein (ref CDS + ref protein +
    /// ref-with-stop) keyed by the same `(transcript_id, parent_accession)`
    /// identity used by `transcript_cache`. Each entry is stable for the life
    /// of the projector and is consumed by `predict_indel_protein` to avoid
    /// retranslating the full CDS on every indel.
    ///
    /// The parent-aware key matters because one `transcript_id` can resolve to
    /// different transcript records (and therefore different reference CDS
    /// bases) under different NG/NC parents (issue #332). Keying by
    /// `transcript_id` alone would let the first resolved build poison indel
    /// protein predictions for projections on the other build.
    ref_protein_cache: RwLock<HashMap<TranscriptCacheKey, Arc<RefProteinBundle>>>,
    /// Explicit genome-build override for build-agnostic inputs (#715).
    ///
    /// A bare `NG_`/`LRG_` input carries no build, so by default it resolves to
    /// the GRCh38-preferred placement. When set (via [`Self::with_assembly`]),
    /// this build (`"GRCh37"` / `"GRCh38"`) *fills in* for such inputs — it does
    /// **not** override a build the input accession already encodes
    /// (`NC_*.10`/`.11`, `GRCh37(...)`); the accession's build stays
    /// authoritative (see [`Self::build_hint_for_variant`]).
    assembly_override: Option<&'static str>,
}

impl<P: ReferenceProvider + Clone> VariantProjector<P> {
    pub fn new(projector: Projector, provider: P) -> Self {
        // Deliberately the lenient library default, not an entry-point config:
        // this is a library constructor with no external error mode to carry, so
        // it is out of scope for #1197's `for_entry_point` rule. Entry points
        // override it — the `project` CLI does so via `with_normalize_config`
        // (#1193) — and `tests/it/issue_1197_required_error_config.rs` scans only
        // the CLI / PyO3 / service seams for that reason.
        let transcript_cache: SharedTranscriptCache = Arc::new(RwLock::new(HashMap::new()));
        // Hand the normalizer a provider view that shares this projector's
        // transcript cache, so an axis re-derived through the normalizer serves
        // its `get_transcript` from the same map (issue #1860).
        let caching =
            SharedTranscriptCacheProvider::new(provider.clone(), Arc::clone(&transcript_cache));
        let normalizer = Normalizer::with_config(caching, NormalizeConfig::default());
        Self {
            projector,
            provider,
            normalizer,
            transcript_cache,
            ref_protein_cache: RwLock::new(HashMap::new()),
            assembly_override: None,
        }
    }

    /// Non-variant-aware transcript fetch with caching. Used by inline tests
    /// that need to populate a `Transcript` for `cached_ref_translation`
    /// without constructing an `HgvsVariant`, and by
    /// [`Self::codon_pair_is_within_one_exon`], which wants the transcript's own
    /// exon table by id irrespective of the projected input's accession.
    /// Coordinate-mapping hot-path callers go through
    /// [`Self::cached_get_transcript_for_variant`] instead, so an NG/NC-parented
    /// input resolves to the correct cdot build (issue #332); the exon-membership
    /// check does not need that, because a versioned `transcript_id` fixes the
    /// transcript-coordinate exon offsets regardless of genome build.
    fn cached_get_transcript(&self, transcript_id: &str) -> Result<Arc<Transcript>, FerroError> {
        let key = (transcript_id.to_string(), None);
        if let Some(tx) = self
            .transcript_cache
            .read()
            .expect("transcript cache poisoned")
            .get(&key)
        {
            Self::validate_par_y_transcript_identity(&tx.id)?;
            return Ok(Arc::clone(tx));
        }
        let tx = self.provider.get_transcript(transcript_id)?;
        let mut guard = self
            .transcript_cache
            .write()
            .expect("transcript cache poisoned");
        // `tx` is already an `Arc<Transcript>` from the provider; insert directly.
        let entry = guard.entry(key).or_insert_with(|| tx);
        Self::validate_par_y_transcript_identity(&entry.id)?;
        Ok(Arc::clone(entry))
    }

    /// Variant-aware transcript lookup with caching.
    ///
    /// Routes through [`ReferenceProvider::get_transcript_for_variant`] so an
    /// NG/NC-parented input picks the build-correct cdot transcript (issue
    /// #332). The cache key is `(transcript_id, parent_accession)` because
    /// the same `transcript_id` can resolve to different transcripts under
    /// different parents.
    ///
    /// On `ReferenceNotFound` from the variant-aware call, falls back to the
    /// bare provider lookup (matches the prior `tx_for_codon_with_fallback`
    /// contract). Other provider errors propagate.
    /// Build the parent-aware cache key component for a variant.
    ///
    /// Returns `Some(parent.to_string())` when the variant's accession carries
    /// a `genomic_context` (NG/NC parent), `None` otherwise. Shared by
    /// [`Self::cached_get_transcript_for_variant`] and
    /// [`Self::cached_ref_translation`] so both caches use byte-identical keys
    /// for the same variant.
    fn parent_key_for(variant: &HgvsVariant) -> Option<String> {
        variant.accession().and_then(parent_key_for_accession)
    }

    /// The build-bearing genomic accession to stamp as `genomic_context` when
    /// fetching a transcript for [`crate::project::rna::predict_rna`], so the
    /// fetch partitions by genome build the same way the single genome-pivot
    /// path does via its parallel `cache_variant` (#843).
    ///
    /// `predict_rna` reads the transcript *sequence* (e.g. to 3'-shift a
    /// deletion or resolve a range insert), so the served bases must come from
    /// the build the `input` is addressed on — a `g.` allele on `NC_*.10`
    /// (GRCh37) must read the GRCh37 transcript, not the GRCh38 primary. The
    /// raw `cached_get_transcript_for_variant(input, …)` keys on
    /// [`Self::parent_key_for`], which is `None` for a bare `g.` input (its
    /// build-bearing `NC_*` accession lives in `accession`, not
    /// `genomic_context`), collapsing both builds onto the primary transcript.
    ///
    /// Resolution order, mirroring the genome-pivot path's build selection:
    /// 1. If `input`'s accession already carries a `genomic_context` (an
    ///    NG/NC-parented c./n./r. input), reuse that parent. The carrier scopes
    ///    build-agnostic parents to their selected chromosome before fetching.
    /// 2. Else, if `input`'s own accession is a build-bearing genomic
    ///    accession (a `g.` on `NC_*.10`/`.11`), use the accession itself as
    ///    the context — the new build-scoping for bare `g.` inputs.
    /// 3. Else `None`. The carrier can still place a genomic NG/LRG input when
    ///    its placement supplies a build; parentless transcripts stay primary.
    ///
    /// This identifies the input context without selecting a build.
    /// [`Self::transcript_axis_build`] selects the explicit or placement-derived
    /// build, and [`Self::transcript_cache_carrier`] scopes an NG/LRG context to
    /// that placement's chromosome. Sequence consumers then check the returned
    /// record against the selected build rather than the provider's default.
    fn rna_build_context(&self, input: &HgvsVariant) -> Option<Accession> {
        let accession = input.accession()?;
        if let Some(parent) = accession.genomic_context.as_deref() {
            return Some(parent.clone());
        }
        // Reached only when `accession.genomic_context` is None (step 1 returned
        // early otherwise), so the accession is already bare — a build-bearing
        // genomic accession (a `g.` on `NC_*.10`/`.11`) is used directly as the
        // context to stamp.
        if self.provider.infer_genome_build(accession).is_some() {
            return Some(accession.clone());
        }
        None
    }

    /// The build whose transcript bases an axis consumes: an explicit input
    /// build, else the assembly override or default placement for a placed input.
    /// Bare transcripts retain primary-build lookup, ignoring the override.
    fn transcript_axis_build(&self, input: &HgvsVariant) -> Option<&'static str> {
        self.infer_input_build(input).or_else(|| {
            let accession = input.accession()?;
            let parent = accession.genomic_context.as_deref().or_else(|| {
                (input.coordinate_axis() == Some(crate::hgvs::variant::CoordinateAxis::Genomic))
                    .then_some(accession)
            })?;
            self.build_hint_for_genomic_parent(input, parent)
        })
    }

    /// `context`, or — when it is a build-agnostic genomic parent (`NG_`/`LRG_`)
    /// and `build` is known — that parent's chromosome on `build`, so that a
    /// transcript fetch keyed on the result resolves on `build`.
    ///
    /// A provider resolves a transcript keyed on an `NG_` parent on its own
    /// default build (GRCh38 first), whatever `--assembly` selected; keying the
    /// fetch on the parent's placed chromosome asks for the build the projection
    /// ran on instead. When no placement on `build` is known the context is
    /// returned unchanged, and the caller's build check
    /// ([`Self::require_transcript_on_build`]) declines whatever comes back from
    /// another build.
    fn scope_context_to_build(&self, context: Accession, build: Option<&'static str>) -> Accession {
        match build {
            Some(b) if self.provider.infer_genome_build(&context).is_none() => self
                .provider
                .genomic_placement_on_build(&context, Some(b))
                .map(|placement| placement.nc)
                .unwrap_or(context),
            _ => context,
        }
    }

    /// Build a transcript/translation cache carrier for the selected `build`.
    /// It stamps the build-bearing genomic accession from
    /// [`Self::rna_build_context`] as `genomic_context` on `transcript_id`
    /// for resolution through the parent-aware
    /// [`Self::cached_get_transcript_for_variant`] so the transcript/ref caches
    /// partition by build — exactly the mechanism the single genome-pivot path
    /// uses (`cache_variant` at the `predict_rna` site). When no build-bearing
    /// context is derivable the cache_variant is bare and the fetch is the
    /// (unchanged) primary-build lookup.
    ///
    /// `predict_rna` walks the transcript *bases*, so unlike the coding/protein
    /// axes (which read build-identical CDS coordinates) it must not run against
    /// another build's sequence. The build-stamped fetch above resolves the
    /// correct build when the provider has it, but the parent-aware cache it
    /// shares with the g.→c./n. fetch can hold a build-agnostic *primary*
    /// transcript that the provider degraded to on a build-keyed miss (the
    /// `ReferenceNotFound` fallback in `cached_get_transcript_for_variant`).
    /// Serving that for a non-primary input would emit a wrong-build `r.` (#843),
    /// so when the input encodes a build, require the resolved transcript's build
    /// to match it; a *definite* mismatch (a known, different build) declines
    /// rather than predicting against the wrong bases. A build-agnostic
    /// transcript (`GenomeBuild::Unknown`, e.g. FASTA-served bases that are
    /// build-independent) is accepted — there is no divergence to get wrong.
    fn transcript_cache_carrier(
        &self,
        input: &HgvsVariant,
        transcript_id: &str,
        build: Option<&'static str>,
    ) -> HgvsVariant {
        let mut accession = parse_accession(transcript_id);
        // A `g.` input whose own accession names no build (`NG_:g.`, or a contig
        // the accession does not place) gets no context above; it is placed on
        // a genomic reference all the same, so scope it like a parent.
        let context = self.rna_build_context(input).or_else(|| {
            build
                .and(input.accession())
                .filter(|_| {
                    input.coordinate_axis() == Some(crate::hgvs::variant::CoordinateAxis::Genomic)
                })
                .cloned()
        });
        if let Some(context) = context {
            accession = accession.with_genomic_context(self.scope_context_to_build(context, build));
        }
        // A minimal Cds carrier: `cached_get_transcript_for_variant` only reads
        // `accession()` (for the parent key and the build-aware provider probe),
        // so the location/edit are immaterial.
        HgvsVariant::Cds(CdsVariant {
            accession,
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(1)),
                NaEdit::Substitution {
                    reference: crate::hgvs::edit::Base::A,
                    alternative: crate::hgvs::edit::Base::G,
                },
            ),
        })
    }

    fn predict_rna_transcript(
        &self,
        input: &HgvsVariant,
        transcript_id: &str,
    ) -> Result<Arc<Transcript>, FerroError> {
        let build = self.transcript_axis_build(input);
        let cache_variant = self.transcript_cache_carrier(input, transcript_id, build);
        let tx = self.cached_get_transcript_for_variant(&cache_variant, transcript_id)?;
        Self::require_transcript_on_build(build, &tx, transcript_id, "predict r.")?;
        Ok(tx)
    }

    /// Refuse a transcript record from another build than `build`, the build
    /// the axis is being derived on.
    ///
    /// The record handed back for a build-scoped lookup is not guaranteed to be
    /// on that build: `cached_get_transcript_for_variant` falls back to the
    /// build-agnostic primary record when the build-keyed lookup misses, and a
    /// provider keyed on an `NG_` parent, or on a chromosome whose build it
    /// cannot read from the accession, resolves on its own default build. An
    /// axis that reads the record's bases must not be derived from another
    /// build's. Only a *definite* mismatch refuses: no expected build, or a
    /// record whose build is `Unknown`, passes. `purpose` names what is being
    /// refused, for the error.
    ///
    /// `build` is the build the projection actually ran on — from
    /// [`Self::transcript_axis_build`], or on the genome-pivot path the build it
    /// already resolved for its cdot lookup — not merely the one the input's
    /// accessions encode. The latter is `None` for a build-agnostic `NG_` input
    /// projected under `--assembly` and for a pivot onto a contig whose build
    /// the accession does not encode, and would wave through exactly the records
    /// this exists to refuse.
    fn require_transcript_on_build(
        build: Option<&'static str>,
        tx: &Transcript,
        transcript_id: &str,
        purpose: &str,
    ) -> Result<(), FerroError> {
        let Some(build) = build else {
            return Ok(());
        };
        let tx_build = tx.genome_build;
        if tx_build != crate::reference::transcript::GenomeBuild::Unknown
            && tx_build.to_string() != build
        {
            return Err(FerroError::ReferenceNotFound {
                id: format!(
                    "{transcript_id} on build {build}: resolved transcript is \
                     build {tx_build} (refusing to {purpose} against wrong-build bases)"
                ),
            });
        }
        Ok(())
    }

    /// Reject parentless c./n./r. fan-out inputs up front.
    ///
    /// `project_normalized_all` seeds a stab query against the contig
    /// derived from cdot's exon table, then projects through every
    /// overlapping transcript via `project_single_inner`. For c./n./r.
    /// inputs `project_single_inner` calls `project_to_genomic`, which
    /// requires an explicit NG/NC parent on `accession.genomic_context`
    /// (see #327). Without the parent every per-transcript projection
    /// fails with `UnsupportedProjection { "no parent reference..." }`,
    /// and the fan-out loop's `log::trace!`-and-drop converts the user
    /// error into `Ok([])` — silently turning a missing-context error
    /// into "no overlaps." Surface the error here, before we touch the
    /// stab-query path (#389 follow-up).
    fn require_parent_for_fanout(
        accession: &crate::hgvs::variant::Accession,
        axis: &str,
    ) -> Result<(), FerroError> {
        if accession.genomic_context.is_none() {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "project_all requires a parent reference (genomic_context) on {} \
                     inputs to resolve back to g.; accession {} has none",
                    axis,
                    accession.full()
                ),
            });
        }
        Ok(())
    }

    /// Infer the genome build the *input variant itself* encodes.
    ///
    /// Examines the variant's own accession first: a g. variant on
    /// `NC_*.10` carries GRCh37, on `NC_*.11` carries GRCh38, and an
    /// assembly-style `GRCh37(chr1):g.…` carries GRCh37 directly. If the
    /// variant has no inherent build (e.g. a c. variant on a bare NM)
    /// but does have a `genomic_context` (NG/NC parent), the parent is
    /// consulted. Anything else returns `None` (e.g. a bare `NG_`/`LRG_`,
    /// which carries no build), so the caller falls back to the
    /// build-agnostic primary-cdot path (issue #389).
    fn infer_input_build(&self, variant: &HgvsVariant) -> Option<&'static str> {
        let acc = variant.accession()?;
        if let Some(b) = self.provider.infer_genome_build(acc) {
            return Some(b);
        }
        if let Some(parent) = acc.genomic_context.as_deref() {
            return self.provider.infer_genome_build(parent);
        }
        None
    }

    /// The genome build to project `variant` under, honoring the
    /// [`Self::with_assembly`] override (#715).
    ///
    /// The build the input *encodes* is authoritative; the `--assembly` override
    /// only *fills in* when the input is build-agnostic (a bare `NG_`/`LRG_`).
    /// A contradictory override is warned and ignored at the public entry points
    /// (see [`Self::warn_assembly_conflict`]) — it never reinterprets an explicit
    /// `NC_*.10`/`.11` accession, which would emit wrong coordinates under a
    /// right-looking accession (the #655/#702 failure class).
    fn build_hint_for_variant(&self, variant: &HgvsVariant) -> Option<&'static str> {
        self.infer_input_build(variant).or(self.assembly_override)
    }

    /// Select the build consumed by a genomic pivot and its metadata lookups.
    /// Explicit input/assembly signals win; a build-agnostic parent inherits its
    /// default placement's build. Bare transcript lookups do not use this fallback.
    fn build_hint_for_genomic_parent(
        &self,
        variant: &HgvsVariant,
        parent: &Accession,
    ) -> Option<&'static str> {
        self.build_hint_for_variant(variant)
            .or_else(|| {
                self.provider
                    .genomic_placement(parent)
                    .and_then(|p| self.provider.infer_genome_build(&p.nc))
            })
            .or_else(|| self.provider.infer_genome_build(parent))
    }

    /// Emit a warning when an explicit `--assembly` override contradicts the
    /// build the input accession already encodes (#715). The input wins; this
    /// only flags the ignored override. Called once per public projection entry.
    fn warn_assembly_conflict(&self, variant: &HgvsVariant) {
        if let (Some(override_build), Some(input_build)) =
            (self.assembly_override, self.infer_input_build(variant))
        {
            if override_build != input_build {
                log::warn!(
                    "ignoring --assembly {override_build}: input accession already \
                     specifies {input_build}"
                );
            }
        }
    }

    /// Build-aware cdot transcript lookup shared by every projection
    /// entry point: routes through
    /// [`CdotMapper::get_transcript_on_build`] when `build_hint` is
    /// `Some`, falling back to the primary-build
    /// [`CdotMapper::get_transcript`] otherwise. Returns
    /// [`FerroError::ReferenceNotFound`] if the requested build's view
    /// is absent from cdot (#389).
    fn cdot_tx_with_build_hint(
        &self,
        transcript_id: &str,
        build_hint: Option<&'static str>,
    ) -> Result<&CdotTranscript, FerroError> {
        self.cdot_tx_with_build_hint_and_key(transcript_id, build_hint)
            .map(|(_, tx)| tx)
    }

    /// Resolve the same build-specific record while retaining its raw identity key.
    fn cdot_tx_with_build_hint_and_key(
        &self,
        transcript_id: &str,
        build_hint: Option<&'static str>,
    ) -> Result<(&str, &CdotTranscript), FerroError> {
        match build_hint {
            Some(b) => self
                .projector
                .mapper()
                .cdot()
                .get_transcript_on_build_with_key(transcript_id, b),
            None => self
                .projector
                .mapper()
                .cdot()
                .get_transcript_with_key(transcript_id),
        }
        .ok_or_else(|| FerroError::ReferenceNotFound {
            id: transcript_id.to_string(),
        })
    }

    /// Extract the contig name and a representative 1-based genomic
    /// position from an already-normalized [`HgvsVariant`], for use as
    /// the input to `Projector::project`'s stab query.
    ///
    /// For [`HgvsVariant::Allele`] the first inner variant is used.
    ///
    /// # Per-axis behavior
    ///
    /// - **Genome**: contig is taken from the variant's accession
    ///   (`chromosome` for assembly-style refs, `full()` otherwise);
    ///   position is the start of the genomic interval.
    /// - **Cds / Tx / Rna**: cdot is consulted to resolve the
    ///   transcript's contig and to project the start position to
    ///   genome — `cds_to_genome_on_build` for c. (handles
    ///   intronic offsets, 5'UTR negative bases, and 3'UTR `utr3`
    ///   natively); `tx_to_genome` for n./r. simple exonic positions.
    ///   For n./r. positions that `tx_to_genome` cannot resolve
    ///   precisely (intronic offsets, downstream/utr3 markers,
    ///   non-positive bases) the function falls back to the
    ///   transcript's first-exon genomic start — the stab query still
    ///   lands inside the transcript, and the per-transcript
    ///   projection downstream re-derives the accurate coordinate. The
    ///   contig is taken from `cdot_tx.contig` (production cdot
    ///   typically keys this by the RefSeq genomic accession, with
    ///   `chr*` aliases handled by `resolve_contig` inside the stab
    ///   query).
    ///
    /// Removes the g.-only gate that pre-#389 defeated PR #379's
    /// fan-out widening. Build hints are inferred from the input's
    /// `genomic_context` parent (or assembly tag) the same way as the
    /// rest of the projector.
    fn extract_contig_and_pos(&self, variant: &HgvsVariant) -> Result<(String, u64), FerroError> {
        let effective = match variant {
            HgvsVariant::Allele(allele) => {
                allele
                    .variants
                    .first()
                    .ok_or_else(|| FerroError::UnsupportedProjection {
                        reason: "cannot project an empty allele to all transcripts".to_string(),
                    })?
            }
            other => other,
        };

        match effective {
            HgvsVariant::Genome(gv) => {
                let contig = if let Some(chr) = &gv.accession.chromosome {
                    chr.to_string()
                } else {
                    gv.accession.full()
                };
                let pos = gv
                    .loc_edit
                    .location
                    .start
                    .inner()
                    .cloned()
                    .ok_or_else(|| FerroError::InvalidCoordinates {
                        msg: "genomic interval start is unknown".to_string(),
                    })?
                    .base;
                Ok((contig, pos))
            }
            HgvsVariant::Cds(c) => {
                Self::require_parent_for_fanout(&c.accession, "c.")?;
                let transcript_id = c.accession.transcript_accession();
                let build_hint = self.build_hint_for_variant(effective);
                let cdot_tx = self.cdot_tx_with_build_hint(&transcript_id, build_hint)?;
                let start_cds = c.loc_edit.location.start.inner().cloned().ok_or_else(|| {
                    FerroError::InvalidCoordinates {
                        msg: "CDS interval start is unknown".to_string(),
                    }
                })?;
                let pos = match self.projector.mapper().cds_to_genome_on_build(
                    &transcript_id,
                    &start_cds,
                    build_hint,
                ) {
                    Ok(r) => r.variant.base,
                    Err(e) => {
                        // Poly-A 3'UTR fallback (#797): a `c.*` position in the
                        // post-transcriptional poly-A tail has no exon, so
                        // `cds_to_genome` declines and `project_variant_all` would
                        // otherwise fail to seed fan-out and miss the transcript.
                        // `try_extend_polya_to_genome` self-gates on a genuine
                        // `c.*` poly-A endpoint; when it confirms one, seed the
                        // stab query from an *in-transcript* anchor — the
                        // 3'-terminal exon's genomic start, which is inside the
                        // exon span on either strand — rather than the walked
                        // downstream coordinate (which is past the exon end by
                        // construction and would land the stab off the transcript).
                        // The per-transcript projection then takes the multi-axis
                        // short-circuit. Propagate the original decline when the
                        // position is not a poly-A endpoint.
                        if self
                            .try_extend_polya_to_genome(cdot_tx, &transcript_id, &start_cds)
                            .is_some()
                        {
                            let last = cdot_tx.exons.last().ok_or(e)?;
                            last[0]
                        } else {
                            return Err(e);
                        }
                    }
                };
                Ok((cdot_tx.contig.clone(), pos))
            }
            HgvsVariant::Tx(t) => {
                Self::require_parent_for_fanout(&t.accession, "n.")?;
                let transcript_id = t.accession.transcript_accession();
                let build_hint = self.build_hint_for_variant(effective);
                let cdot_tx = self.cdot_tx_with_build_hint(&transcript_id, build_hint)?;
                let start_tx = *t.loc_edit.location.start.inner().ok_or_else(|| {
                    FerroError::InvalidCoordinates {
                        msg: "Tx interval start is unknown".to_string(),
                    }
                })?;
                // `start_tx.downstream` is the `n.` axis's `*` marker and must be
                // passed, exactly as the `Rna` arm below passes `start_rna.utr3`.
                // Hard-coding `false` here seeded `n.*5` at the genomic coordinate
                // of *in-transcript* base 5, contradicting this function's own doc
                // comment, which lists "downstream/utr3 markers" among the cases
                // that fall back to the first-exon start.
                let pos = nr_representative_genome_pos(
                    cdot_tx,
                    start_tx.base,
                    start_tx.offset,
                    start_tx.downstream,
                )?;
                Ok((cdot_tx.contig.clone(), pos))
            }
            HgvsVariant::Rna(r) => {
                Self::require_parent_for_fanout(&r.accession, "r.")?;
                let transcript_id = r.accession.transcript_accession();
                let build_hint = self.build_hint_for_variant(effective);
                let cdot_tx = self.cdot_tx_with_build_hint(&transcript_id, build_hint)?;
                let start_rna = *r.loc_edit.location.start.inner().ok_or_else(|| {
                    FerroError::InvalidCoordinates {
                        msg: "RNA interval start is unknown".to_string(),
                    }
                })?;
                let pos = nr_representative_genome_pos(
                    cdot_tx,
                    start_rna.base,
                    start_rna.offset,
                    start_rna.utr3,
                )?;
                Ok((cdot_tx.contig.clone(), pos))
            }
            HgvsVariant::Protein(_) => Err(FerroError::UnsupportedProjection {
                reason: "project_all does not accept protein (p.) inputs".to_string(),
            }),
            HgvsVariant::Mt(_) => Err(FerroError::UnsupportedProjection {
                reason: "project_all does not accept mitochondrial (m.) inputs".to_string(),
            }),
            HgvsVariant::Circular(_) => Err(FerroError::UnsupportedProjection {
                reason: "project_all does not accept circular (o.) inputs".to_string(),
            }),
            HgvsVariant::RnaFusion(_) => Err(FerroError::UnsupportedProjection {
                reason: "project_all does not accept RNA fusion inputs".to_string(),
            }),
            HgvsVariant::GenomeRing(_) => Err(FerroError::UnsupportedProjection {
                reason: "project_all does not accept genome ring inputs".to_string(),
            }),
            HgvsVariant::Supernumerary(_) => Err(FerroError::UnsupportedProjection {
                reason: "project_all does not accept supernumerary (sup) inputs".to_string(),
            }),
            HgvsVariant::NullAllele | HgvsVariant::UnknownAllele => {
                Err(FerroError::UnsupportedProjection {
                    reason: "project_all does not accept null/unknown allele inputs".to_string(),
                })
            }
            // Allele was already unwrapped to its first inner variant above;
            // if we reach this arm with one it's because the inner variant
            // didn't match any of the supported axes (e.g. p./m./o.).
            HgvsVariant::Allele(_) => Err(FerroError::UnsupportedProjection {
                reason:
                    "project_all does not accept alleles whose first inner variant is not g./c./n./r."
                        .to_string(),
            }),
        }
    }

    fn cached_get_transcript_for_variant(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Result<Arc<Transcript>, FerroError> {
        let tx =
            self.cached_get_transcript_for_variant_unchecked_identity(variant, transcript_id)?;
        Self::validate_par_y_transcript_identity(&tx.id)?;
        Ok(tx)
    }

    /// Fetch without identity validation so an optional consumer can reject a
    /// wrong-build record before deciding whether its identity is consumed.
    fn cached_get_transcript_for_variant_unchecked_identity(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Result<Arc<Transcript>, FerroError> {
        let key = (transcript_id.to_string(), Self::parent_key_for(variant));
        transcript_cache_get_or_fetch(&self.transcript_cache, key, || {
            match self.provider.get_transcript_for_variant(variant) {
                Ok(tx) => Ok(tx),
                Err(FerroError::ReferenceNotFound { .. }) => {
                    self.provider.get_transcript(transcript_id)
                }
                Err(error) => Err(error),
            }
        })
    }

    /// Build (or retrieve) the cached `RefProteinBundle` for a transcript.
    ///
    /// The reference CDS and its translation are stable for a given
    /// `(transcript_id, parent_accession)` pair — `predict_indel_protein`
    /// would otherwise recompute them on every variant. Caching collapses
    /// that to one translation per (id, parent) over the projector's
    /// lifetime.
    ///
    /// The cache is keyed by the same parent-aware identity as
    /// [`Self::cached_get_transcript_for_variant`] so that an NG/NC-parented
    /// input does not reuse the bundle built for a different cdot build of
    /// the same `transcript_id` (issue #332).
    pub(crate) fn cached_ref_translation(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
        transcript: &Transcript,
    ) -> Result<Arc<RefProteinBundle>, FerroError> {
        let parent_key = Self::parent_key_for(variant);
        let key = (transcript_id.to_string(), parent_key);
        if let Some(b) = self
            .ref_protein_cache
            .read()
            .expect("ref-protein cache poisoned")
            .get(&key)
        {
            return Ok(Arc::clone(b));
        }
        let bundle = RefProteinBundle::from_transcript(transcript)?;
        let mut guard = self
            .ref_protein_cache
            .write()
            .expect("ref-protein cache poisoned");
        let entry = guard.entry(key).or_insert_with(|| Arc::new(bundle));
        Ok(Arc::clone(entry))
    }

    pub fn with_normalize_config(mut self, config: NormalizeConfig) -> Self {
        // Rebuild the normalizer over a provider that still shares this
        // projector's transcript cache (issue #1860), not the bare provider.
        let caching = SharedTranscriptCacheProvider::new(
            self.provider.clone(),
            Arc::clone(&self.transcript_cache),
        );
        self.normalizer = Normalizer::with_config(caching, config);
        self
    }

    /// Set an explicit genome-build override for build-agnostic inputs (#715).
    ///
    /// `build` must be a canonical ferro build string (`"GRCh37"` / `"GRCh38"`);
    /// validate/normalize user-supplied names at the boundary with
    /// [`crate::liftover::aliases::normalize_assembly_name`]. The override only
    /// *fills in* a build for inputs that don't encode one (a bare `NG_`/`LRG_`);
    /// an input whose accession already specifies a build keeps it, and a
    /// contradictory override is warned and ignored (see
    /// [`Self::build_hint_for_variant`]). `None` clears the override.
    pub fn with_assembly(mut self, build: Option<&'static str>) -> Self {
        self.assembly_override = build;
        self
    }

    /// Parse, normalize, and project an HGVS string onto a transcript.
    pub fn project(
        &self,
        hgvs_string: &str,
        transcript_id: &str,
    ) -> Result<VariantProjection, FerroError> {
        let variant = crate::parse_hgvs(hgvs_string)?;
        self.project_variant(&variant, transcript_id)
    }

    /// #879: project a bare `NG_`/`LRG_` genomic input onto a single requested
    /// transcript by de-anchoring it into the `NC_` chromosome frame — so the
    /// overlap guard and cdot see matching coordinates — then re-framing the
    /// result under the parent. This mirrors the fan-out parent path
    /// (`project_variant_all:946-989`), which the single-transcript entry points
    /// otherwise skip; without it a parent-frame `g.` coordinate is compared
    /// against `NC_`-frame cdot exon spans and the projection wrongly declines
    /// with `TranscriptNotOverlapping`.
    ///
    /// Returns `None` for any input that is not a placement-backed bare-genomic
    /// parent input, so the caller falls back to its normal path (which handles
    /// the genuine non-overlap decline unchanged).
    fn project_bare_genomic_parent(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Option<Result<VariantProjection, FerroError>> {
        // Gate on a bare genomic input (review M1). A transcript-coordinate
        // (c./n./r.) input carrying an `NG_`/`LRG_` `genomic_context` also has a
        // `deanchor_genomic_parent_input` parent branch, but it must keep its
        // existing pivot path here — so restrict this to `Genome` inputs.
        if !matches!(variant, HgvsVariant::Genome(_)) {
            return None;
        }
        // Capture the build the input carries BEFORE de-anchor shadows it: the
        // de-anchored form is on an `NC_` accession whose build would be circular
        // to read back, and the parent placement must be selected by the input's
        // build, matching what `deanchor` itself used (#653/#713).
        let input_build = self.build_hint_for_variant(variant);
        let (deanchored, parent) = match self.deanchor_genomic_parent_input(variant) {
            Ok(deanchored) => deanchored,
            Err(error) => return Some(Err(error)),
        };
        // No placement-backed parent → not our case; let the caller's normal path
        // run (it emits the genuine non-overlap decline where appropriate).
        let parent = parent?;
        Some((|| {
            // Re-normalize in the `NC_` frame: `deanchor` is a frame/strand
            // transform that leaves the variant non-canonical, and even the
            // `project_normalized` caller cannot pre-normalize it in the `NC_`
            // frame because it does not know the placement (review M2).
            let (normalized, warnings) = self
                .normalizer
                .normalize_core_checked(&deanchored, RepartitionMode::Full)?;
            let target = Self::reconcile_self_projection_target(&normalized, transcript_id);
            let mut result = self.project_variant_inner(&normalized, &target)?;
            result.normalization_warnings = warnings;
            let placement = self
                .provider
                .genomic_placement_on_build(&parent, input_build);
            Ok(self.frame_projection_owned(result, &parent, placement.as_ref()))
        })())
    }

    /// Normalize and project an already-parsed g. variant onto a transcript.
    ///
    /// The variant is normalized first; for pre-normalized variants use
    /// [`project_normalized`] to skip the redundant normalization step.
    pub fn project_variant(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Result<VariantProjection, FerroError> {
        self.warn_assembly_conflict(variant);
        // 0. A bare `NG_`/`LRG_` genomic input carries parent-relative coordinates
        //    that the overlap guard (NC_-frame) cannot compare against; de-anchor,
        //    re-normalize, project, and re-frame under the parent (#879). Only a
        //    placement-backed bare-genomic parent input takes this branch; every
        //    other input falls through to the normal path below.
        if let Some(r) = self.project_bare_genomic_parent(variant, transcript_id) {
            return r;
        }
        // 1. Normalize the genomic variant. The normalizer is built once at
        // construction time so we don't clone the (potentially heavy) provider
        // on every call. Use `normalize_core_checked` (not `normalize`) to keep
        // the warnings it emits so they can ride out on the projection (#1018 C2)
        // while still honoring the same strict-mode rejections `normalize` applies.
        let (normalized, warnings) = self.normalize_input(variant)?;
        // 2. Reconcile the requested target against any selector resolution that
        // normalization performed (#783). A legacy LOVD gene-model selector
        // `NG_(GENE_v001):c.` keeps the genomic ref as its accession, so a
        // self-projection caller (the CLI, the conformance harness) derives the
        // target from `transcript_accession()` and gets the genomic ref, not a
        // transcript. Normalization resolves the selector to `NG_(NM_):c.` (#637),
        // so the requested target now names the variant's genomic-context wrapper
        // rather than its transcript — re-point it at the resolved transcript.
        let target = Self::reconcile_self_projection_target(&normalized, transcript_id);
        let mut projection = self.project_variant_inner(&normalized, &target)?;
        projection.normalization_warnings = warnings;
        Ok(projection)
    }

    /// Reconcile a self-projection target with a selector/context that
    /// normalization may have rewritten (#783).
    ///
    /// Returns the variant's own (resolved) transcript accession when the
    /// requested target names this variant's genomic-context wrapper rather than
    /// its transcript — i.e. the caller asked to project a transcript-coordinate
    /// variant "against itself" but derived the target from an accession whose
    /// transcript slot was a genomic ref (an unresolved legacy gene-model
    /// selector, now resolved). Otherwise returns the requested target unchanged,
    /// so a genuine transcript_id mismatch (an unrelated target) still errors.
    fn reconcile_self_projection_target(normalized: &HgvsVariant, requested: &str) -> String {
        if let Some(acc) = normalized.accession() {
            let resolved_tx = acc.transcript_accession();
            if resolved_tx != requested {
                if let Some(ctx) = &acc.genomic_context {
                    if ctx.full() == requested {
                        return resolved_tx;
                    }
                }
            }
        }
        requested.to_string()
    }

    /// Project an already-normalized g. variant onto a transcript, skipping the
    /// normalization step.
    ///
    /// Callers that pre-normalize once and then project against many transcripts
    /// should use this method to avoid the cost of re-normalization.
    ///
    /// **Warning**: passing a non-normalized variant will produce coordinates
    /// that are technically valid but may not match other tools' canonical form.
    pub fn project_normalized(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Result<VariantProjection, FerroError> {
        self.warn_assembly_conflict(variant);
        // A bare `NG_`/`LRG_` genomic input must still be de-anchored into the
        // `NC_` frame before the overlap guard (#879). Its parent branch
        // re-normalizes in the `NC_` frame — a documented exception to this
        // method's skip-normalize contract, since a parent input is inherently
        // non-canonical in the `NC_` frame and the caller cannot pre-normalize it
        // there without knowing the placement (review M2). Non-parent inputs skip
        // this and take the unchanged skip-normalize path below.
        if let Some(r) = self.project_bare_genomic_parent(variant, transcript_id) {
            return r;
        }
        // Reconcile the requested target against any selector resolution carried
        // by the (already-normalized) variant, mirroring `project_variant` (#783).
        // A caller that pre-normalizes a legacy `NG_(GENE_v001):c.` once and then
        // projects against the raw-derived `NG_900.1` target would otherwise name
        // the genomic-context wrapper rather than the resolved transcript and trip
        // the mismatch guard. Reconciliation is a no-op for a genuine transcript
        // target, so this keeps the two public entry points behaving identically.
        let target = Self::reconcile_self_projection_target(variant, transcript_id);
        self.project_variant_inner(variant, &target)
    }

    /// Parse, normalize, and project an HGVS string onto the *curated* set of
    /// overlapping transcripts (#656), returning results in clinical priority
    /// order (MANE Select first, then Plus Clinical, then canonical, then
    /// longest CDS).
    ///
    /// The result is the curated enumerated set rather than every
    /// cdot-overlapping record: superseded transcript versions are collapsed
    /// (only the highest version per base accession is kept) and predicted
    /// `XM_`/`XR_` models are dropped when a curated `NM_`/`NR_` transcript
    /// covers the same locus; predicted models are kept only when they are the
    /// sole coverage. See [`select_enumerated_transcript_ids`] for the policy.
    ///
    /// Returns an empty `Vec` when the variant overlaps no known transcripts.
    /// Individual transcript errors are logged at trace level and skipped, except
    /// when every retained candidate refuses an unsafe raw PAR-Y identity: that
    /// case returns the first identity-specific `UnsupportedProjection`. Mixed
    /// failures of different kinds remain suppressed, even without a success.
    pub fn project_all(&self, hgvs_string: &str) -> Result<Vec<VariantProjection>, FerroError> {
        let variant = crate::parse_hgvs(hgvs_string)?;
        self.project_variant_all(&variant)
    }

    /// Normalize and project an already-parsed g. variant onto the *curated*
    /// set of overlapping transcripts (#656).
    ///
    /// See [`project_all`] for the curated enumeration policy, ordering, and
    /// error-handling semantics.
    pub fn project_variant_all(
        &self,
        variant: &HgvsVariant,
    ) -> Result<Vec<VariantProjection>, FerroError> {
        self.warn_assembly_conflict(variant);
        // 0. An NG_/LRG_ genomic *input* carries parent-relative coordinates that
        //    cdot cannot map; rewrite it into the chromosome (NC_) frame so the
        //    fan-out below can enumerate and project onto the overlapping
        //    transcripts (#480 inverse). Capture the build the *original* input
        //    carries before `deanchor` shadows `variant` — the de-anchored form is
        //    on an `NC_` accession whose build would be circular to read back
        //    (#653/#713); the parent placement must be selected by the input's
        //    build, matching what `deanchor` itself used.
        let input_build = self.build_hint_for_variant(variant);
        // A bare `NG_`/`LRG_` genomic *input* carries parent-relative coordinates
        // that only a chromosomal placement can map into the fan-out (`NC_`) frame.
        // With no placement on the requested build, `deanchor_genomic_parent_input`
        // leaves the input in its unmappable parent frame and the fan-out below
        // enumerates nothing — degrading a genuine decline into an empty
        // `Ok(vec![])` a caller cannot distinguish from "this locus overlaps no
        // transcripts" (#2102). Surface the parent's decline instead, mirroring
        // `project_to_genomic`'s no-placement decline (`reanchor_genome_output`,
        // #480/#655). A bare `NC_` chromosome input is already in the fan-out frame
        // and must NOT be caught here — it legitimately has no placement and fans
        // out (or returns an empty `Vec` for a locus with no transcripts) as before.
        if let HgvsVariant::Genome(gv) = variant {
            if (&*gv.accession.prefix == "NG" || gv.accession.is_lrg())
                && self
                    .provider
                    .genomic_placement_on_build(&gv.accession, input_build)
                    .is_none()
            {
                return Err(FerroError::UnsupportedProjection {
                    reason: format!(
                        "cannot enumerate transcripts overlapping {}{}: no chromosomal \
                         placement is known for this NG_/LRG_ reference, so its \
                         parent-relative coordinates cannot be mapped into cdot's \
                         chromosome (NC_) frame (#480/#2102)",
                        gv.accession.transcript_accession(),
                        match input_build {
                            Some(build) => format!(" on {build}"),
                            None => String::new(),
                        },
                    ),
                });
            }
        }
        let (variant, parent) = self.deanchor_genomic_parent_input(variant)?;
        // 1. Normalize once in the genome frame, then fan out across the
        //    overlapping transcripts. Use `normalize_core_checked` to keep the
        //    input's normalization warnings (while still honoring strict-mode
        //    rejections); they are hung on every final result below —
        //    on BOTH paths — so a caller sees the same signal it would on a
        //    single projection (#1018 C2). The warning describes normalizing the
        //    caller's input, so it is attached uniformly even on the parent path
        //    (whose per-transcript re-projection re-normalizes a different, coding
        //    form) rather than being replaced by that re-normalize's warnings.
        let (normalized, warnings) = self.normalize_input(&variant)?;
        let results = self.project_normalized_all_inner(&normalized)?;
        // 2. The plain (non-parent) path returns the genome-frame results directly.
        let Some(parent) = parent else {
            let mut results = results;
            for projection in &mut results {
                projection.normalization_warnings = warnings.clone();
            }
            return Ok(results);
        };
        // 3. Parent path: the fan-out 3'-shifts the variant in the *genome*
        //    frame, so a repeat-region edit can land at a transcript coordinate
        //    two bases off from the HGVS-correct, transcript-frame-normalized
        //    position. Re-project each transcript from its own coding form (which
        //    normalizes in the transcript frame), then re-frame under the parent.
        let placement = self
            .provider
            .genomic_placement_on_build(&parent, input_build);
        let mut framed = Vec::with_capacity(results.len());
        for r in results {
            let r = match r.coding.as_ref() {
                // Re-project from the coding form to pick up transcript-frame
                // normalization. Tolerate a failure the same way the fan-out in
                // `project_normalized_all` tolerates a failing transcript — but
                // log it rather than swallow it silently. The genome-frame `r` we
                // fall back to is itself a valid projection (only a repeat-region
                // edit can be off — by up to the repeat-unit length — from the
                // transcript-frame-optimal position); emitting it is preferable to
                // dropping the transcript outright.
                Some(coding) => match self.project_variant(coding, &r.transcript_id) {
                    Ok(reframed) => reframed,
                    Err(e) => {
                        log::trace!(
                            "project_variant_all: transcript-frame re-projection failed for {}: \
                             {}; keeping genome-frame projection",
                            r.transcript_id,
                            e
                        );
                        r
                    }
                },
                None => r,
            };
            let mut framed_projection = self.frame_projection_owned(r, &parent, placement.as_ref());
            framed_projection.normalization_warnings = warnings.clone();
            framed.push(framed_projection);
        }
        Ok(framed)
    }

    /// Re-frame a [`VariantProjection`] produced from a de-anchored `NC_` variant
    /// back under the original `NG_`/`LRG_` parent (#480): the transcript-relative
    /// descriptions (`coding`/`noncoding`/`protein`) gain the parent as their
    /// `genomic_context` (rendering `NG_(NM_)` / `NG_(NP_)`), and the genomic
    /// description is re-anchored into the parent's own coordinate frame.
    ///
    /// The synthesized gene-symbol selector is dropped: per #121 ferro does not
    /// emit a selector that was not in the input, and the mutalyzer `NG_(NM_)`
    /// form carries none.
    fn frame_projection_owned(
        &self,
        mut result: VariantProjection,
        parent: &Accession,
        placement: Option<&crate::reference::GenomicPlacement>,
    ) -> VariantProjection {
        for field in [
            &mut result.coding,
            &mut result.noncoding,
            &mut result.protein,
        ] {
            if let Some(v) = field.as_ref() {
                *field = Some(Self::relabel_under_parent(v, parent));
            }
        }
        // #860: under a bare LRG genomic parent, echo the input's LRG namespace
        // instead of the resolved NM_/NP_. The transcript index (LRG_<n>t<k>)
        // comes from the resolved NM_ of the coding/noncoding axis via the
        // parent-scoped reverse lookup; the protein is the structural t->p of the
        // same index. Render bare — clear the genomic_context the loop above
        // attached, since the corpus expects `LRG_24t1:c.`, not `LRG_24(LRG_24t1):c.`.
        if parent.is_lrg() {
            let cdot = self.projector.mapper().cdot();
            let base = parent.base();
            let lrg_tx = result
                .coding
                .as_ref()
                .or(result.noncoding.as_ref())
                .and_then(|v| v.accession())
                .map(|a| a.transcript_accession())
                .and_then(|nm| cdot.lrg_transcript_for_parent(&base, &nm));
            if let Some(lrg_tx) = lrg_tx {
                let lrg_tx_acc = parse_accession(&lrg_tx);
                // The rna axis can be an allele needing apply_rna_framing-style
                // recursion; no #860 corpus row exercises rna under an LRG parent,
                // so it is intentionally out of scope here.
                if let Some(v) = result.coding.as_mut() {
                    Self::set_bare_accession(v, lrg_tx_acc.clone());
                }
                // The `n.` axis is the only one whose numbers are stated in the
                // transcript's *own* frame, so it is the only one this rename can
                // misplace (#1712). `c.` is CDS-relative and `p.` is
                // residue-relative, and both survive a differing 5'UTR length; a
                // transcript coordinate does not.
                //
                // Measured: `LRG_24t1` is 1191 bases with `cds_start = 127` while
                // the `NM_001114101.3` it resolves to is 1181 with
                // `cds_start = 119` — an eight-base 5' extension. Renaming the
                // accession while keeping the number turned
                // `NM_001114101.3:n.245_252del` (which deletes `GGGGCACC`) into
                // `LRG_24t1:n.245_252del`, which on the LRG transcript's own bases
                // deletes `GCCTGCCC`. That is a wrong denotation, not a spelling
                // choice, and the non-idempotency #1712 measured
                // (`n.245_252del` -> `n.246_253del`) was only its symptom.
                //
                // So rename only when the two sequences are byte-identical, which
                // is the precondition under which a transcript coordinate carries
                // over unchanged. Otherwise leave the axis on its resolved
                // transcript accession — still framed under the LRG parent by
                // `relabel_under_parent` above, rendering
                // `LRG_24(NM_001114101.3):n.245_252del`, which is the shape the
                // other LRG-parented `n.` rows already take.
                //
                // Declining is deliberate rather than re-deriving the coordinate:
                // `LRG_24t2` has no `cds_start` at all in the prepared reference
                // (and is 1139 bases against `NM_172369.5`'s 1158), so there is no
                // CDS anchor to reframe through and any offset would be invented.
                if let Some(v) = result.noncoding.as_mut() {
                    if self.shares_transcript_frame(&lrg_tx, v) {
                        Self::set_bare_accession(v, lrg_tx_acc.clone());
                    } else {
                        log::trace!(
                            "frame_projection_owned: {lrg_tx} does not share a transcript \
                             coordinate frame with the resolved transcript; keeping the \
                             resolved accession on the n. axis rather than renaming it (#1712)"
                        );
                    }
                }
                if let (Some(protein), Some(lrg_p)) =
                    (result.protein.as_mut(), lrg_protein_accession(&lrg_tx))
                {
                    Self::set_bare_accession(protein, parse_accession(&lrg_p));
                }
            }
        }
        // The RNA axis can be a predicted allele (`r.[...]`), so frame it through
        // `apply_rna_framing` — which recurses into allele members — rather than
        // the single-variant `relabel_under_parent` used above. Drop any
        // synthesized gene symbol (`None`), matching the parent-framing policy the
        // other axes follow here (#121/#693).
        if let Some(rna) = result.rna.as_mut() {
            Self::apply_rna_framing(rna, Some(parent), None);
        }
        if let (Some(HgvsVariant::Genome(gv)), Some(placement)) =
            (result.genomic.as_ref(), placement)
        {
            match Self::reanchor_genome_to_parent(gv.clone(), placement) {
                Ok(mut reanchored) => {
                    reanchored.accession = parent.clone();
                    reanchored.gene_symbol = None;
                    result.genomic = Some(HgvsVariant::Genome(reanchored));
                }
                Err(e) => {
                    // The genomic axis cannot be re-anchored into the parent
                    // frame (endpoint outside the placed span or an uncertain
                    // position). Drop the unframable genomic axis rather than
                    // stamp the parent accession on a chromosome coordinate,
                    // which would be invalid HGVS (#655). The transcript-relative
                    // coding/noncoding/protein forms re-labeled above remain
                    // valid and are preferable to dropping the whole projection
                    // (mirrors the tolerate-and-log fallback in
                    // `project_variant_all`).
                    log::trace!(
                        "frame_projection_owned: cannot re-anchor the genomic axis into the {} \
                         parent frame: {}; reporting genomic = None",
                        parent,
                        e
                    );
                    result.genomic = None;
                }
            }
        }
        result
    }

    /// Whether `candidate` serves byte-identical bases to the transcript `axis`
    /// currently names — i.e. whether an `n.` coordinate carries from one
    /// accession to the other unchanged (#1712).
    ///
    /// Used to gate the #860 LRG namespace echo on the `n.` axis. Sequence
    /// equality is the honest predicate: a transcript coordinate is an offset
    /// into the served bases, so two records share a frame exactly when those
    /// bases agree. Comparing `(cds_start, len)` instead would be a proxy that
    /// two same-length records with different bases would pass.
    ///
    /// Returns `false` when either sequence is unavailable — an unverifiable
    /// frame must not be treated as a matching one, since the cost of the wrong
    /// answer is a description that denotes different bases.
    ///
    /// The two fetches deliberately do **not** go through
    /// [`Self::cached_get_transcript_for_variant`]: that cache resolves a record
    /// *for a variant* (`get_transcript_for_variant`, with a parent-scoped key),
    /// which is a different question from "what does this accession serve", and
    /// there is no variant at all for the LRG candidate. They therefore do not
    /// collapse the way `projection::transcript_cache_collapses_repeat_lookups`
    /// pins for the protein-prediction path. That is affordable because the call
    /// is reached only under a bare `LRG_` parent, and `str` equality compares
    /// lengths first, so a differing record costs no byte scan.
    fn shares_transcript_frame(&self, candidate: &str, axis: &HgvsVariant) -> bool {
        let Some(resolved) = axis.accession().map(|a| a.transcript_accession()) else {
            return false;
        };
        // Defensive on today's routes — `lrg_transcript_for_parent` maps an
        // `NM_`/`NR_` to an `LRG_`, so the two never match here. Kept so a caller
        // that hands over an already-LRG-named axis is a no-op rather than two
        // provider fetches that compare a record against itself.
        if resolved == candidate {
            return true;
        }
        let (Ok(a), Ok(b)) = (
            self.provider.get_transcript(candidate),
            self.provider.get_transcript(&resolved),
        ) else {
            return false;
        };
        match (a.sequence.as_deref(), b.sequence.as_deref()) {
            (Some(x), Some(y)) => x == y,
            _ => false,
        }
    }

    /// Return a clone of `variant` whose top-level accession carries `parent` as
    /// its `genomic_context` and whose synthesized gene-symbol selector is
    /// cleared. Used to frame a transcript-relative description under its
    /// `NG_`/`LRG_` parent (#480).
    ///
    /// An allele is framed member by member: it renders its accession prefix
    /// from its first member, and the re-derived `n.` axis can be a split
    /// allele (#1712), so every member must carry the parent.
    fn relabel_under_parent(variant: &HgvsVariant, parent: &Accession) -> HgvsVariant {
        let mut v = variant.clone();
        match &mut v {
            HgvsVariant::Allele(a) => {
                for member in &mut a.variants {
                    *member = Self::relabel_under_parent(member, parent);
                }
            }
            HgvsVariant::Cds(c) => {
                c.accession = c.accession.clone().with_genomic_context(parent.clone());
                c.gene_symbol = None;
            }
            HgvsVariant::Tx(t) => {
                t.accession = t.accession.clone().with_genomic_context(parent.clone());
                t.gene_symbol = None;
            }
            HgvsVariant::Rna(r) => {
                r.accession = r.accession.clone().with_genomic_context(parent.clone());
                r.gene_symbol = None;
            }
            HgvsVariant::Protein(p) => {
                p.accession = p.accession.clone().with_genomic_context(parent.clone());
                p.gene_symbol = None;
            }
            _ => {}
        }
        v
    }

    /// Set `variant`'s top-level accession to `acc` with no `genomic_context`
    /// (bare rendering), clearing any synthesized gene symbol. Used by #860 to
    /// echo the input's LRG namespace (`LRG_<n>t<k>`/`LRG_<n>p<k>`) on a fan-out
    /// projection without the `LRG_<n>(inner)` genomic-context wrapper. An
    /// allele (the split `n.` axis, #1712) is renamed member by member.
    fn set_bare_accession(variant: &mut HgvsVariant, acc: Accession) {
        let acc = acc.without_genomic_context();
        match variant {
            HgvsVariant::Allele(a) => {
                for member in &mut a.variants {
                    Self::set_bare_accession(member, acc.clone());
                }
            }
            HgvsVariant::Cds(c) => {
                c.accession = acc;
                c.gene_symbol = None;
            }
            HgvsVariant::Tx(t) => {
                t.accession = acc;
                t.gene_symbol = None;
            }
            HgvsVariant::Rna(r) => {
                r.accession = acc;
                r.gene_symbol = None;
            }
            HgvsVariant::Protein(p) => {
                p.accession = acc;
                p.gene_symbol = None;
            }
            _ => {}
        }
    }

    /// Re-frame a predicted RNA (`r.`) consequence so its accession matches the
    /// *input* variant's reference framing (#693).
    ///
    /// [`crate::project::rna::predict_rna`] copies the accession and gene symbol
    /// from the synthesized `coding` form it is handed, which on the
    /// genome-pivot / direct-`n.` paths is the bare transcript accession with a
    /// cdot-looked-up gene symbol (e.g. `NM_058195.3(CDKN2A)`). The single
    /// projection path (`project_single_inner`) — unlike `project_variant_all`'s
    /// `frame_projection_owned` — never re-labels its output under the input's
    /// parent, so the predicted `r.` dropped the input's `NG_(NM_)` genomic
    /// context and substituted a synthesized gene symbol.
    ///
    /// Carry the input's framing onto the `r.` axis: set the input's
    /// `genomic_context` (if any) on the RNA accession, and adopt the input's
    /// gene symbol (`None` when the input carried none) so a symbol that was not
    /// in the input is not fabricated (#121). Only the `r.` axis is touched;
    /// `coding`/`protein` keep their existing (bare) single-path rendering.
    /// A `None` prediction (axis unavailable) passes through unchanged.
    fn reframe_rna_from_input(
        rna: Option<HgvsVariant>,
        input: &HgvsVariant,
    ) -> Option<HgvsVariant> {
        let mut rna = rna?;
        let context = input
            .accession()
            .and_then(|a| a.genomic_context.as_deref().cloned());
        // `gene_symbol()` returns `None` for an `Allele`, so an allele input that
        // carries a user-provided selector on its members (e.g.
        // `NM_x(GENE):c.[...]`) would otherwise lose it. Derive the symbol from
        // the members when they unanimously agree, so the predicted `r.` allele
        // keeps the input's selector instead of stripping it (#693).
        let gene_symbol = match input {
            HgvsVariant::Allele(a) => a.variants.first().and_then(|first| {
                let symbol = first.gene_symbol()?;
                a.variants
                    .iter()
                    .all(|member| member.gene_symbol() == Some(symbol))
                    .then_some(symbol)
            }),
            _ => input.gene_symbol(),
        }
        .map(str::to_string);
        Self::apply_rna_framing(&mut rna, context.as_ref(), gene_symbol.as_deref());
        Some(rna)
    }

    /// Re-frame a derived transcript-coordinate axis (`c.` / `n.`) so its
    /// accession carries the *input's* genomic context (#1086).
    ///
    /// The `coding`/`noncoding` axes are built on the bare transcript accession
    /// (`NM_004006.2`), which silently discarded an `NC_`/`NG_` parent the input
    /// supplied. For an **intronic** position that bare form is not merely a
    /// stylistic loss — it is spec-invalid. `background/refseq.md:47-49`:
    ///
    /// > intronic sequences are considered to be **within the boundaries** of a
    /// > transcript reference sequence and may only be used to describe a
    /// > variant when a genomic reference sequence identifier is provided …
    /// > **not correct:** `NM_004006.2:c.357+1G>A` … **correct:**
    /// > `NC_000023.10(NM_004006.2):c.357+1G>A`,
    /// > `NG_012232.1(NM_004006.2):c.357+1G>A`.
    ///
    /// (Restated for coding transcripts at `refseq.md:136` and for non-coding
    /// transcripts — the `n.` axis — at `refseq.md:157`; the parenthesised
    /// rendering is specified at `refseq.md:138-140`.)
    ///
    /// The rule applied is **preserve (or, for a genomic input, supply) the
    /// reference framing**: a transcript input keeps whatever parent it
    /// supplied and renders bare when it supplied none; a **genomic** (`g.`)
    /// input, which carries no explicit parent, contributes its OWN accession
    /// as the parent (#1086 D3) — a `g.` accession *is* a reference context.
    /// This is a superset of the spec's mandatory (intronic / flanking) case,
    /// so the "not correct" bare-intronic form can never be produced; and it is
    /// what `refseq.md:138-140` prescribes for *any* `c.` description "based on
    /// a genomic reference sequence", with no exonic carve-out. It also matches
    /// the framing `ferro normalize` and the `r.` axis
    /// ([`Self::reframe_rna_from_input`]) already preserve, so the axes of one
    /// projection agree on their reference.
    ///
    /// A parent is never fabricated for a bare *transcript* input — it stays
    /// bare (#121); only a genomic input's own accession is stamped. A genomic
    /// **allele** is handled member-by-member: [`Self::project_allele_inner`]
    /// projects each member through this path, so each genomic member is
    /// stamped individually. Unlike the `r.` path this deliberately leaves
    /// `gene_symbol` alone — the `c.`/`n.` symbol is already the input's own on
    /// every site that calls this.
    fn reframe_transcript_axis_from_input(
        axis: Option<HgvsVariant>,
        input: &HgvsVariant,
    ) -> Option<HgvsVariant> {
        let mut axis = axis?;
        let context = match input {
            // A genomic (`g.`) input IS its own reference context. Stamp its
            // accession so a c./n. projection reads `NC_(NM_):c.…` rather than
            // the spec's "not correct" bare intronic form — `refseq.md:47-49`
            // forbids a bare intronic `c.`, and `refseq.md:138-140` endorses
            // the parenthesised form whenever a `c.` is based on a genomic
            // reference sequence (#1086 D3, genomic-input half).
            //
            // Caveat (LRG): for an `LRG_` genomic input the spec-preferred form
            // is the `t`-suffixed `LRG_Nt1:c.…`, not this parenthesised form,
            // and a bare `LRG_N:c.…` is likewise "not correct" — so no bare
            // fallback would be more correct. This is expected to be unreachable
            // here (build inference declines a bare `LRG_` accession upstream of
            // projection); the exact `LRG_Nt1` rendering is left as a follow-up.
            HgvsVariant::Genome(g) => Some(g.accession.clone()),
            _ => input
                .accession()
                .and_then(|a| a.genomic_context.as_deref().cloned()),
        };
        Self::apply_transcript_axis_framing(&mut axis, context.as_ref());
        Some(axis)
    }

    /// Stamp `context` onto every `c.`/`n.` leaf of `axis` (descending into an
    /// allele so its first-member-derived prefix is re-framed), or strip any
    /// context when `context` is `None`. See
    /// [`Self::reframe_transcript_axis_from_input`] for the rule and citation.
    fn apply_transcript_axis_framing(axis: &mut HgvsVariant, context: Option<&Accession>) {
        let reframe = |acc: &Accession| match context {
            Some(parent) => acc.clone().with_genomic_context(parent.clone()),
            None => acc.clone().without_genomic_context(),
        };
        match axis {
            HgvsVariant::Cds(c) => c.accession = reframe(&c.accession),
            HgvsVariant::Tx(t) => t.accession = reframe(&t.accession),
            // An allele renders its prefix from the first member, so every
            // member must carry the input frame (mirrors `apply_rna_framing`).
            HgvsVariant::Allele(a) => {
                for member in &mut a.variants {
                    Self::apply_transcript_axis_framing(member, context);
                }
            }
            _ => {}
        }
    }

    /// Stamp `context`/`gene_symbol` onto every `r.` leaf of `rna` (descending
    /// into a predicted allele so its first-member-derived prefix is re-framed).
    fn apply_rna_framing(
        rna: &mut HgvsVariant,
        context: Option<&Accession>,
        gene_symbol: Option<&str>,
    ) {
        match rna {
            HgvsVariant::Rna(r) => {
                r.accession = match context {
                    Some(parent) => r.accession.clone().with_genomic_context(parent.clone()),
                    // Strip any genomic context the predicted form may carry when
                    // the input had none, mirroring the input's bare framing.
                    None => r.accession.clone().without_genomic_context(),
                };
                r.gene_symbol = gene_symbol.map(str::to_string);
            }
            // A predicted RNA allele renders its accession prefix from the first
            // member (compact form), so every member must carry the input frame.
            HgvsVariant::Allele(a) => {
                for member in &mut a.variants {
                    Self::apply_rna_framing(member, context, gene_symbol);
                }
            }
            _ => {}
        }
    }

    /// Derive the genomic LRG parent (`LRG_<n>`) of an LRG transcript or protein
    /// accession (`LRG_<n>t<m>` / `LRG_<n>p<m>`).
    ///
    /// LRG accessions embed the genomic number plus a `t`/`p` suffix, so the
    /// genomic reference is the leading digits — a structural fact of the
    /// accession, not a cdot inference. Returns `None` for non-LRG accessions
    /// and for a bare genomic LRG (all digits, no suffix), which is already its
    /// own genome reference.
    fn lrg_genomic_parent(accession: &Accession) -> Option<Accession> {
        if !accession.is_lrg() {
            return None;
        }
        let number = &*accession.number;
        let genomic_digits: String = number.chars().take_while(|c| c.is_ascii_digit()).collect();
        if genomic_digits.is_empty() || genomic_digits.len() == number.len() {
            return None;
        }
        Some(Accession::new("LRG", genomic_digits, None))
    }

    /// Project a transcript-coordinate variant (`c.`/`n.`/`r.`) onto its parent
    /// genomic reference and return an [`HgvsVariant::Genome`].
    ///
    /// The output uses the parent accession stored in the input's
    /// `Accession.genomic_context`:
    /// - an `NC_` chromosome parent is already in the genome frame and passes
    ///   through unchanged;
    /// - an `NG_` RefSeqGene or `LRG_` parent whose chromosomal placement is
    ///   known (see [`ReferenceProvider::genomic_placement`]) is re-anchored
    ///   into the parent's own frame (#480);
    /// - an `NG_`/`LRG_` parent with **no** known placement, or whose endpoint
    ///   cannot be re-anchored, is declined (see `# Errors`) rather than
    ///   emitting chromosome (`NC_`) coordinates under the parent accession,
    ///   which would be invalid HGVS (#655).
    ///
    /// Idempotent on `Genome` input.
    ///
    /// This is the genomic-axis *output*. The internal pivot used to derive
    /// coding/protein keeps the chromosome frame — see
    /// [`Self::project_to_genomic_nc`].
    ///
    /// # Errors
    ///
    /// Returns [`FerroError::UnsupportedProjection`] when an `NG_`/`LRG_` parent
    /// has no known chromosomal placement or an endpoint falls outside the placed
    /// span, and [`FerroError::InvalidCoordinates`] when an endpoint has no single
    /// resolved position (uncertain/compound boundary) (#655). See
    /// [`Self::project_to_genomic_nc`] for the rest of the error contract
    /// (`UnsupportedProjection` / `InvalidCoordinates` / `ReferenceNotFound`).
    ///
    /// Most callers should prefer [`Self::project_to_genomic_normalized`], which
    /// returns the spec-canonical 3'-shifted form; this raw pivot intentionally
    /// does **not** normalize its input (#785).
    pub fn project_to_genomic(&self, variant: &HgvsVariant) -> Result<HgvsVariant, FerroError> {
        self.warn_assembly_conflict(variant);
        // A `Genome` input is already in its parent frame: an `NC_` chromosome
        // variant or an `NG_`/`LRG_` genomic variant in its own coordinates.
        // `reanchor_genome_output` assumes an `NC_`-frame pivot produced by
        // `project_to_genomic_nc`, so feeding an already-parent-framed `NG_`/`LRG_`
        // variant through it would either double-transform (mistaking the parent
        // coordinate for an `NC_` coordinate) or decline outright. Pass `Genome`
        // inputs through unchanged to preserve idempotence (#702).
        if matches!(variant, HgvsVariant::Genome(_)) {
            return Ok(variant.clone());
        }

        // #851: project a compound allele by projecting each member into the
        // parent genomic frame and reassembling. Each member carries its own
        // accession + genomic_context, so per-member `project_to_genomic`
        // re-anchors and re-normalizes it (the `project_to_genomic` layer, not
        // `project_to_genomic_nc`). All-or-nothing: a declining member errors the
        // whole allele (mirrors `project_allele_inner`'s `all_have_genomic`).
        if let HgvsVariant::Allele(allele) = variant {
            let mut members = Vec::with_capacity(allele.variants.len());
            for member in &allele.variants {
                members.push(self.project_to_genomic(member)?);
            }
            // Genomic-order sort applies only to a CIS allele — a trans allele
            // `[m1];[m2]` encodes haplotype assignment by member order, so
            // reordering would swap haplotypes (alleles.md:118 is about variants
            // within one bracket/chromosome).
            if allele.phase == AllelePhase::Cis {
                sort_genomic_allele_members(&mut members);
            }
            // `checked`, not `new`: this is exactly the boundary its doc comment
            // names — a member list assembled from data rather than fixed by the
            // grammar. An empty input allele is unreachable through the parser
            // (it refuses empty brackets everywhere they can appear) but is
            // constructible by hand, and `new` would hand back an allele that
            // renders `[]`, which is not HGVS and which any caller chaining a
            // second parse fails on. Declining with the projector's own error
            // type reports the problem where it can still be acted on (#1264).
            let mut projected = AlleleVariant::checked(members, allele.phase).ok_or_else(|| {
                FerroError::UnsupportedProjection {
                    reason: "cannot project an allele with no members: an empty allele renders \
                             `[]`, which is not a description ferro can read back"
                        .to_string(),
                }
            })?;
            projected.uncertain = allele.uncertain;
            return Ok(HgvsVariant::Allele(projected));
        }

        // #537: a `c.pter`/`c.qter` telomere-flank input resolves to the parent
        // reference's own genomic terminus, not a transcript-mapped coordinate.
        // Handle it before the cdot pivot below, which cannot (and per #534
        // must not) number a transcript-flank marker.
        if let Some(result) = self.project_cds_terminus_to_parent(variant) {
            return result;
        }

        let pivot = self.project_to_genomic_nc(variant)?;
        // The pivot's coordinates are sound even when its *spelling* is not, so
        // the adjacency check belongs here — where a genomic form is handed to a
        // caller — rather than inside `project_to_genomic_nc`, which also feeds
        // the downstream cdot derivation of the c./n./p. axes. Guarding the pivot
        // itself would have thrown those away too (#1264).
        if let Some(reason) = non_flanking_insertion_reason(&pivot) {
            return Err(FerroError::UnsupportedProjection { reason });
        }
        match pivot {
            // Raw pivot: re-anchor into the parent frame but do NOT normalize
            // (#785/#867). The pivot was 3'-normalized in *transcript* space,
            // which is the genome's 5' end on a minus-strand transcript, so the
            // genomic image can still be non-3'-most; `project_to_genomic_normalized`
            // owns the genomic-frame 3'-shift. Normalizing here would make the
            // raw (`normalize=False`) contract indistinguishable from the
            // normalized one for c./n./r. inputs.
            HgvsVariant::Genome(gv) => {
                self.reanchor_genome_output(gv, self.build_hint_for_variant(variant))
            }
            other => Ok(other),
        }
    }

    /// Normalize `v` in its own frame, falling back to the un-normalized form on a
    /// normalize error (the dropped error is `warn!`-logged so a regression is
    /// discoverable without enabling `trace` logs — this now backs the default
    /// `normalize=True` surface, so a silent non-canonical fallback would
    /// otherwise be invisible in production). Shared by
    /// [`Self::reanchor_and_normalize_genomic`],
    /// [`Self::project_to_genomic_normalized`] and
    /// [`Self::noncoding_axis_with_reason`] so the fallback/log semantics stay
    /// identical across every axis the projector re-derives on its own
    /// reference.
    ///
    /// `frame` names the axis for the log line only. It is passed rather than
    /// derived from `v` because the interesting thing on a failure is *which
    /// derivation* produced the variant, and a re-anchored genomic pivot and a
    /// reframed `n.` axis can both print as forms whose prefix does not say
    /// which projector step wrote them.
    /// Normalize a caller's input against its selected build's transcript.
    ///
    /// A `c.`/`n.`/`r.` input that selects a build (an explicit `NC_` parent, or
    /// a placed `NG_`/`LRG_` parent) is normalized on that build's record of its
    /// transcript, taken up front, before any metadata, CDS, bounds or base read.
    /// The shared normalizer would key the read by bare accession and shift the
    /// edit along the primary build's bases, which can differ. When the selected
    /// build has no usable record, every read of the transcript refuses rather
    /// than falling back to another build. Other inputs use the shared normalizer.
    fn normalize_input(
        &self,
        variant: &HgvsVariant,
    ) -> Result<(HgvsVariant, Vec<crate::normalize::NormalizationWarning>), FerroError> {
        // Every leaf that selects a build (a lone input, or each member of an
        // allele) reads its transcript's bases from that build's record.
        let mut leaves = Vec::new();
        collect_variant_leaves(variant, &mut leaves);
        let mut selected: Vec<(String, &'static str, &HgvsVariant)> = Vec::new();
        // Transcript leaves that select no build read the primary build.
        let mut unselected: Vec<String> = Vec::new();
        for leaf in leaves {
            let Some((transcript_id, build)) = self.input_source_build(leaf) else {
                if matches!(
                    leaf,
                    HgvsVariant::Cds(_) | HgvsVariant::Tx(_) | HgvsVariant::Rna(_)
                ) {
                    if let Some(accession) = leaf.accession() {
                        unselected.push(accession.transcript_accession());
                    }
                }
                continue;
            };
            match selected.iter().find(|(id, _, _)| *id == transcript_id) {
                Some((_, other, _)) if *other != build => {
                    return Err(FerroError::ConversionError {
                        msg: format!(
                            "{transcript_id} is read on both {other} and {build} in one input; \
                             its members must select one build"
                        ),
                    });
                }
                Some(_) => {}
                None => selected.push((transcript_id, build, leaf)),
            }
        }
        // The pin below is keyed by transcript ID, so it would also serve a
        // member that selects no build; that member must keep the primary
        // build, which one pin cannot express.
        if let Some((transcript_id, build, _)) =
            selected.iter().find(|(id, _, _)| unselected.contains(id))
        {
            return Err(FerroError::ConversionError {
                msg: format!(
                    "{transcript_id} is read on {build} by one member and without a build by \
                     another in one input; its members must select one build"
                ),
            });
        }
        if selected.is_empty() {
            return self
                .normalizer
                .normalize_core_checked(variant, RepartitionMode::Full);
        }
        let mut view = self.normalizer.provider().clone();
        for (transcript_id, build, leaf) in selected {
            let carrier = self.transcript_cache_carrier(leaf, &transcript_id, Some(build));
            view = match self
                .cached_get_transcript_for_variant(&carrier, &transcript_id)
                .and_then(|tx| {
                    Self::require_transcript_on_build(Some(build), &tx, &transcript_id, "normalize")
                        .map(|()| tx)
                }) {
                Ok(tx) => view.pinned_to(&transcript_id, tx),
                Err(error) => {
                    // The normalizer's version-substitution gate only fires on
                    // a readable record, and a missing pin is unreadable; keep
                    // the strict refusal the unpinned provider would give when
                    // it serves only another version, so an edit that reads no
                    // transcript bases (a whole-arm `pter`/`qter`) cannot skip it.
                    let provider = self.normalizer.provider();
                    if transcript_id.contains('.')
                        && is_transcript_accession(&transcript_id)
                        && !provider.has_transcript_version_exact(&transcript_id)
                        && provider.get_transcript(&transcript_id).is_ok()
                    {
                        return Err(FerroError::TranscriptVersionNotExact {
                            requested: transcript_id,
                        });
                    }
                    view.pinned_missing(
                        &transcript_id,
                        format!("{transcript_id} on build {build} (normalization source: {error})"),
                    )
                }
            };
        }
        Normalizer::with_config(view, self.normalizer.config().clone())
            .normalize_core_checked(variant, RepartitionMode::Full)
    }

    /// The transcript and build a `c.`/`n.`/`r.` leaf's normalization reads,
    /// when the input selects a build; `None` keeps primary-build lookup.
    fn input_source_build(&self, variant: &HgvsVariant) -> Option<(String, &'static str)> {
        if !matches!(
            variant,
            HgvsVariant::Cds(_) | HgvsVariant::Tx(_) | HgvsVariant::Rna(_)
        ) {
            return None;
        }
        let accession = variant.accession()?;
        accession.genomic_context.as_ref()?;
        let build = self.transcript_axis_build(variant)?;
        Some((accession.transcript_accession(), build))
    }

    fn normalize_or_fallback(&self, frame: &str, v: HgvsVariant) -> HgvsVariant {
        normalize_or_fallback_with(&self.normalizer, frame, v)
    }

    /// Re-anchor an NC-frame pivot into its parent frame, then re-normalize in the
    /// parent's own frame (#737), returning the spec-canonical genomic form.
    ///
    /// On normalize error, emit the un-normalized re-anchored form (the dropped
    /// error is `trace!`-logged so a regression is observable rather than silently
    /// masked — the fallback swallows *any* normalize error, not only missing
    /// bases). The reanchor decline is returned as `Err`; the caller chooses
    /// whether to propagate it (`?`, public `project_to_genomic` contract) or
    /// degrade the genomic axis to `None` (`.ok()`, the multi-axis paths, #655/#702).
    ///
    /// Why renormalize: the pivot was 3'-normalized in transcript space, which is
    /// the genome's 5' end on a minus-strand transcript, so a shiftable del/dup/ins
    /// (or repeat) must be re-shuffled to its genomic-3' position against the output
    /// accession's own sequence.
    fn reanchor_and_normalize_genomic(
        &self,
        gv: crate::hgvs::variant::GenomeVariant,
        build: Option<&str>,
    ) -> Result<HgvsVariant, FerroError> {
        let reanchored = self.reanchor_genome_output(gv, build)?;
        Ok(self.normalize_or_fallback("genomic", reanchored))
    }

    /// Project a transcript-coordinate (`c.`/`n.`/`r.`) variant onto its genomic
    /// parent, or canonicalize an already-genomic (`g.`) variant, and return the
    /// **spec-canonical, normalized** genomic form.
    ///
    /// [`Self::project_to_genomic`] is the raw pivot: it intentionally does not
    /// normalize (#785), so a non-3'-most input yields a non-3'-most genomic
    /// output. This wrapper applies the projector's normalizer to the pivot
    /// output, so callers get the 3'-shifted / `ins`→`dup` canonical form they
    /// usually want (#867). Reach for the raw [`Self::project_to_genomic`] only
    /// when you explicitly need the un-normalized coordinate image.
    ///
    /// # Errors
    ///
    /// Propagates [`Self::project_to_genomic`]'s error contract. A normalization
    /// failure on the projected genomic variant is NOT propagated — it is logged at
    /// `warn` and the un-normalized projection is returned instead (the graceful
    /// fallback shared with [`Self::reanchor_and_normalize_genomic`] via
    /// [`Self::normalize_or_fallback`]), so the default (`normalize=True`) path never
    /// regresses a result that the pre-#867 `project_to_genomic` would have returned
    /// into a hard error.
    pub fn project_to_genomic_normalized(
        &self,
        variant: &HgvsVariant,
    ) -> Result<HgvsVariant, FerroError> {
        let projected = self.project_to_genomic(variant)?;
        Ok(self.normalize_or_fallback("genomic", projected))
    }

    /// Project a `c.pter`/`c.qter` (telomere-flank marker) coding input onto its
    /// parent reference's own genomic frame (#537).
    ///
    /// `pter` denotes the 5'-most position of the parent reference (`g.1`) and
    /// `qter` the 3'-most (`g.<length>`); a `pter_qter` range spans the whole
    /// reference. Unlike a numeric `c.` coordinate these markers do not number a
    /// transcript position — PR #534 correctly refuses to do so on the `c.`
    /// axis — so they map straight to the parent reference's termini with no
    /// cdot transcript mapping. The emitted `g.1` / `g.<length>` is normalized
    /// downstream (e.g. the 3' rule rolls `g.1del` through a leading homopolymer
    /// run, matching mutalyzer's `g.3del`).
    ///
    /// Returns `None` when `variant` is not a handled terminus case — not a
    /// `Cds` input, an endpoint that is not a `pter`/`qter` marker (numeric,
    /// `?`, `cen`, or a mixed marker/numeric range), or a reversed `qter_pter` —
    /// so the caller falls through to the normal transcript-mapped projection
    /// (which declines or numbers as appropriate). Returns `Some(Err(..))` only
    /// for a *supported* terminus whose parent reference is unresolvable or whose
    /// length is unknown to the provider (e.g. the pinned parent version is
    /// absent — a reference-coverage gap, #645/#672 — not a projection bug); the
    /// marker-pair classification runs *before* the parent-length lookup, so an
    /// unsupported pair always declines with `None` regardless of whether the
    /// parent length could be resolved.
    fn project_cds_terminus_to_parent(
        &self,
        variant: &HgvsVariant,
    ) -> Option<Result<HgvsVariant, FerroError>> {
        use crate::hgvs::interval::GenomeInterval;
        use crate::hgvs::location::GenomePos;
        use crate::hgvs::variant::{GenomeVariant, LocEdit};

        let HgvsVariant::Cds(v) = variant else {
            return None;
        };
        // Classify before resolving the parent length; unsupported marker pairs
        // must retain their normal rejection rather than a length-lookup error.
        let terminus = cds_arm_terminus(v)?;

        // Resolve the parent genomic reference: an explicit `genomic_context`
        // parent, or the structural `LRG_<n>` parent of a bare LRG transcript
        // (#480). No parent → leave it to the normal path, which raises the
        // canonical "no parent reference" error.
        let parent = match v.accession.genomic_context.as_deref().cloned() {
            Some(p) => p,
            None => Self::lrg_genomic_parent(&v.accession)?,
        };
        let length = match self.provider.get_sequence_length(&parent.full()) {
            Ok(n) => n,
            Err(e) => return Some(Err(e)),
        };
        // A zero-length parent is unreachable for any real NG/LRG/NC contig, but
        // guard the endpoint math against it (#526): `qter` would build an
        // invalid 1-based `g.0` and `pter_qter` a reversed `g.1_0`. Decline so
        // the normal path raises the canonical refusal rather than emitting a
        // malformed interval.
        if length == 0 {
            return None;
        }

        let (g_start, g_end) = match terminus {
            ArmTerminus::Pter => (1, 1),
            ArmTerminus::Qter => (length, length),
            ArmTerminus::Whole => (1, length),
        };

        let interval = GenomeInterval::new(GenomePos::new(g_start), GenomePos::new(g_end));
        let gv = GenomeVariant {
            accession: parent,
            gene_symbol: None,
            loc_edit: LocEdit::with_uncertainty(interval, v.loc_edit.edit.clone()),
        };
        Some(Ok(HgvsVariant::Genome(gv)))
    }

    /// Re-anchor a chromosome-frame genomic projection into its parent's own
    /// frame for *output* (#480), or decline.
    ///
    /// `gv` is a genome variant stamped with the parent accession from the
    /// projected transcript's `genomic_context` (as produced by
    /// [`Self::project_to_genomic_nc`]). An `NC_` chromosome parent is already in
    /// the genome frame and is returned unchanged; an `NG_`/`LRG_` parent is
    /// re-anchored into its own frame via
    /// [`ReferenceProvider::genomic_placement_on_build`].
    ///
    /// `build` is the genome build the *original input* carries (from
    /// [`Self::build_hint_for_variant`]); it selects the parent's build-appropriate
    /// placement (#653/#713). `None` (a bare `NG_` with no build signal) keeps the
    /// GRCh38-preferred behavior.
    ///
    /// Shared by the public [`Self::project_to_genomic`] (which propagates the
    /// decline as an error) and the multi-axis single-transcript path in
    /// [`Self::project_single_inner`] (which degrades the genomic axis to `None`
    /// on decline, keeping the still-valid coding/protein axes — #702).
    ///
    /// # Errors
    ///
    /// Returns [`FerroError::UnsupportedProjection`] for an `NG_`/`LRG_` parent
    /// with no known placement or an endpoint outside the placed span, and
    /// [`FerroError::InvalidCoordinates`] for an uncertain/compound endpoint
    /// (#655) — rather than emit a chromosome coordinate under the parent
    /// accession (invalid HGVS). When a placement exists but only on a build
    /// other than the requested one (an LRG/NG declining an explicit `GRCh37`
    /// request whose only placement is `GRCh38`, #2089), the decline names the
    /// build the placement is on and points at re-running under it, rather than
    /// reporting the placement as unknown (#2103).
    fn reanchor_genome_output(
        &self,
        gv: crate::hgvs::variant::GenomeVariant,
        build: Option<&str>,
    ) -> Result<HgvsVariant, FerroError> {
        let reanchored = match self
            .provider
            .genomic_placement_on_build(&gv.accession, build)
        {
            Some(placement) => Self::reanchor_genome_to_parent(gv, &placement)?,
            // No placement for the requested build: an `NC_` chromosome parent
            // is already in the genome frame and passes through unchanged, but
            // an `NG_`/`LRG_` parent cannot be re-anchored (cdot carries only
            // the transcript's `NC_` alignment). Emitting the `NC_` coordinate
            // under the `NG_`/`LRG_` accession would be invalid HGVS, so decline
            // instead (#480/#655).
            None if &*gv.accession.prefix == "NG" || gv.accession.is_lrg() => {
                // Distinguish a genuine data gap (no placement on any build)
                // from a placement that exists on a *different* build than the
                // one requested (#2103). After #2089 an LRG/NG whose only
                // chromosomal placement is GRCh38 declines an explicit GRCh37
                // request, and the two causes want different user actions: the
                // first is unplaceable, the second is answerable by re-running
                // under the build the placement actually carries. A build was
                // requested only when `build.is_some()`; with no preference a
                // `None` here is a genuine data gap (the no-preference lookup
                // returns the first available placement).
                let placed_on_other_build = build.and_then(|_| {
                    self.provider
                        .genomic_placement_on_build(&gv.accession, None)
                });
                if let Some(available) = placed_on_other_build {
                    let requested = build.unwrap_or("the requested build");
                    let available_build = self
                        .provider
                        .infer_genome_build(&available.nc)
                        .unwrap_or("another build");
                    return Err(FerroError::UnsupportedProjection {
                        reason: format!(
                            "cannot project to the {} parent frame on {requested}: its \
                             chromosomal placement is on {available_build} ({}), not \
                             {requested}; re-run with --assembly {available_build} to \
                             project against the placement's own build (#480/#2103)",
                            gv.accession.transcript_accession(),
                            available.nc,
                        ),
                    });
                }
                return Err(FerroError::UnsupportedProjection {
                    reason: format!(
                        "cannot project to the {} parent frame: no chromosomal \
                         placement is known for this NG_/LRG_ reference, so cdot's \
                         chromosome (NC_) coordinates cannot be re-anchored into the \
                         parent's own frame (#480/#655)",
                        gv.accession.transcript_accession(),
                    ),
                });
            }
            None => gv,
        };
        Ok(HgvsVariant::Genome(reanchored))
    }

    /// Project a transcript-coordinate variant onto its parent genomic reference
    /// in the **chromosome (`NC_`) frame** — the pivot for downstream
    /// genome→CDS/protein derivation, which cdot computes in chromosome
    /// coordinates. The public [`Self::project_to_genomic`] wraps this and
    /// re-anchors the *output* into an `NG_`/`LRG_` parent's own frame (#480).
    ///
    /// The output stamps the parent accession from `Accession.genomic_context`.
    ///
    /// # Errors
    ///
    /// Returns [`FerroError::UnsupportedProjection`] for:
    /// - `p.` / `m.` / `o.` / RNA-fusion / `Allele` / `NullAllele` / `UnknownAllele`
    ///   inputs (see #328 for allele support),
    /// - transcript-coordinate inputs whose `Accession.genomic_context` is
    ///   absent (no parent NG/NC reference) — except a bare LRG transcript,
    ///   whose `LRG_<n>` parent is derived structurally (#480),
    /// - `?` position sentinels in the start or end coordinate.
    ///
    /// Returns [`FerroError::InvalidCoordinates`] when an endpoint is a
    /// compound `(a_b)` `UncertainBoundary::Range` (no single position).
    ///
    /// Returns [`FerroError::ReferenceNotFound`] when the named transcript
    /// is absent from the cdot mapper.
    ///
    /// The output ref-base is **not** validated against the genomic reference;
    /// mismatches surface downstream in `Normalizer`.
    ///
    /// `r.` inputs carrying `Base::U` are translated to DNA on the way to the
    /// g. output (`U`→`T` on the plus strand, `U`→`A` via complement on the
    /// minus strand), so the emitted g. variant is always valid DNA (#395 item 4).
    /// Whether either endpoint of a `c.` input is a confirmed poly-A 3'UTR
    /// position (#797) — i.e. lands in the transcript's post-transcriptional
    /// poly-A tail, where it has no genomic alignment and is mapped only by the
    /// contiguous downstream walk of [`Self::try_extend_polya_to_genome`].
    ///
    /// Used by [`Self::deanchor_genomic_parent_input`] to keep an NG_/LRG_-parented
    /// poly-A `c.*` input in its transcript-coordinate form rather than de-anchoring
    /// it to a synthetic (off-exon) `NC_` `Genome`: the `c.` fan-out seed path
    /// (`extract_contig_and_pos`) handles poly-A endpoints by seeding the stab from
    /// the 3'-terminal exon anchor, whereas the off-exon `Genome` coordinate would
    /// land the stab off the transcript and fail enumeration. Resolves the
    /// transcript via the input's build and returns `false` (decline) when the
    /// transcript or an endpoint cannot be resolved.
    fn cds_input_has_polya_endpoint(&self, variant: &HgvsVariant) -> bool {
        let HgvsVariant::Cds(c) = variant else {
            return false;
        };
        let transcript_id = c.accession.transcript_accession();
        let build_hint = self.build_hint_for_variant(variant);
        let Ok(cdot_tx) = self.cdot_tx_with_build_hint(&transcript_id, build_hint) else {
            return false;
        };
        [
            c.loc_edit.location.start.inner(),
            c.loc_edit.location.end.inner(),
        ]
        .into_iter()
        .flatten()
        .any(|p| {
            self.try_extend_polya_to_genome(cdot_tx, &transcript_id, p)
                .is_some()
        })
    }

    /// Map a `c.*` 3'UTR position that falls in the transcript's poly-A tail to
    /// the contiguous downstream genome coordinate (#797), or `None` to decline.
    ///
    /// A transcript's poly-A tail is post-transcriptional and has no genomic
    /// coordinate, so a derived exon→genome structure (#790) strips it and the
    /// CDS-aware mapper declines a `c.*` position landing there. mutalyzer maps
    /// such a position by a base-agnostic coordinate walk into downstream genome
    /// from the transcript's own 3'-terminal exon; this performs that walk via
    /// [`CdotTranscript::tx_to_genome_extending_polya`].
    ///
    /// Returns `None` (so the caller propagates the original decline) unless ALL
    /// hold, so normal projection is never perturbed and no wrong coordinate is
    /// emitted:
    /// - the position is a `c.*` 3'UTR position (`utr3`, no `special` sentinel),
    ///   optionally with a *positive* intronic-style `offset` (`c.*N+k`);
    /// - the base position `c.*N` itself lands in the poly-A region (past the
    ///   3'-terminal exon) — never a real intron between exons;
    /// - the transcript has a `cds_end` (needed to resolve `c.*N`);
    /// - the effective transcript position (`c.*N` plus any offset) is
    ///   `< true_tx_length` — i.e. it lies inside the transcript's real poly-A
    ///   tail, not past the transcript end. The true length comes from the
    ///   transcript FASTA, because the derived exon map's length excludes the
    ///   stripped tail.
    ///
    /// A `c.*N+k` whose base is in the poly-A region is reinterpreted linearly:
    /// the poly-A tail is the transcript's 3' terminus, not an intron, so the
    /// offset displaces `k` bases further along the contiguous downstream genome
    /// (this matches the normalizer's `c.*N+k → c.*(N+k)` folding and mutalyzer).
    /// Folding the offset into the effective tx coordinate is strand-correct
    /// because [`CdotTranscript::tx_to_genome_extending_polya`] already encodes
    /// the strand walk direction.
    fn try_extend_polya_to_genome(
        &self,
        cdot_tx: &crate::data::cdot::CdotTranscript,
        transcript_id: &str,
        p: &crate::hgvs::location::CdsPos,
    ) -> Option<u64> {
        if !p.utr3 || p.special.is_some() || p.base < 1 {
            return None;
        }
        // Only a non-negative downstream offset is meaningful in the poly-A
        // region (a negative offset would point back toward the genomic core,
        // which is mapped — leave it to the normal path / decline).
        let offset = match p.offset {
            None => 0,
            Some(k) if k >= 0 => k as u64,
            Some(_) => return None,
        };
        let cds_end = cdot_tx.cds_end?;
        // `c.*N` lives at tx position `cds_end + N - 1` (cds_end is 0-based
        // exclusive, so `c.*1` is at `cds_end`); mirrors `cds_to_tx_aware` in
        // `data::mapping`. Use checked arithmetic throughout.
        let base_tx_pos = cds_end.checked_add(p.base as u64)?.checked_sub(1)?;
        // The base position must itself be in the poly-A region (past the
        // 3'-terminal exon). If `c.*N` is still inside an exon, an offset would
        // be a genuine intron position — not ours to handle. (tx coords are
        // contiguous in real cdot, so "no exon" here means "past the terminal
        // exon", never a pre-terminal hole; `tx_to_genome_extending_polya`
        // independently rejects a pre-terminal hole as a second guard.)
        if cdot_tx.tx_to_genome(base_tx_pos).is_some() {
            return None;
        }
        // Fold the (downstream) offset into the effective tx coordinate.
        let tx_pos = base_tx_pos.checked_add(offset)?;
        // Gate to the transcript's TRUE length (FASTA) so the walk stays within
        // the real poly-A tail. Decline if the length is unavailable.
        let true_tx_length = self.provider.get_sequence_length(transcript_id).ok()?;
        if tx_pos >= true_tx_length {
            return None;
        }
        let g = cdot_tx.tx_to_genome_extending_polya(tx_pos)?;
        // Validate the walked coordinate against the contig bounds: the plus-strand
        // walk (`genome_end + delta`) could in principle run off the 3' end of the
        // contig, and a 1-based genome coordinate is never 0. The transcript-length
        // guard above bounds the walk to the real poly-A tail, but that is a
        // transcript-frame bound, not a contig-frame one — decline if the resulting
        // genome coordinate falls outside `1..=contig_len`.
        if g == 0 {
            return None;
        }
        if let Ok(contig_len) = self.provider.get_sequence_length(&cdot_tx.contig) {
            if g > contig_len {
                return None;
            }
        }
        Some(g)
    }

    /// #785 silent-version-substitution gate for the c./n./r. → g. pivot: decline
    /// (`TranscriptVersionNotExact`) when the input names an explicit transcript
    /// version the reference does not carry exactly but a *sibling* version
    /// resolves — projecting onto the sibling's exon/CDS frame would silently
    /// disagree with the stated reference. `version_present` is the caller's
    /// `accession.version.is_some() && is_transcript_accession(id)` guard; an LRG
    /// transcript (no version) and a genuinely-absent transcript are both left
    /// untouched (the latter falls through to the `ReferenceNotFound` miss).
    /// Extracted from `project_to_genomic_nc`'s step 4 (#868); pure predicate over
    /// the provider + cdot.
    fn enforce_exact_transcript_version(
        &self,
        transcript_id: &str,
        version_present: bool,
        build_hint: Option<&'static str>,
    ) -> Result<(), FerroError> {
        let cdot_mapper = self.projector.mapper();
        // Silent version-substitution gate (#785), c.→g. direction. Unlike
        // `project_variant`/`project_variant_all`, this path does not normalize
        // the original transcript-coordinate input first, so it would not inherit
        // the gate the normalizer applies in `normalize_core`. Apply the same
        // guarantee here: when the input names an EXPLICIT transcript version the
        // reference does not carry exactly, the lenient `get_transcript[_on_build]`
        // pivot below would silently fall back to a *sibling* version and project
        // onto the genome using that sibling's exon/CDS frame — a spec-invalid
        // result whose stated reference and coordinate frame disagree, with no
        // error. Decline with `TranscriptVersionNotExact` instead of fuzzing the
        // version. The predicate permits exact-version cdot-genome synthesis and
        // rejects only cross-version substitution; an LRG transcript carries no
        // version (`accession.version == None`), so its exact RefSeq alias path is
        // untouched. A transcript that is simply absent with no sibling to
        // substitute is left to the `ReferenceNotFound` miss below, unchanged.
        if version_present && is_transcript_accession(transcript_id) {
            let exact = self.version_exact_on_build(transcript_id, build_hint);
            let resolves = match build_hint {
                Some(b) => cdot_mapper
                    .cdot()
                    .get_transcript_on_build(transcript_id, b)
                    .is_some(),
                None => cdot_mapper.cdot().get_transcript(transcript_id).is_some(),
            };
            if !exact && resolves {
                return Err(FerroError::TranscriptVersionNotExact {
                    requested: transcript_id.to_string(),
                });
            }
        }
        Ok(())
    }

    /// Whether `transcript_id` is available at exactly its requested version
    /// for a read on `build_hint`. The provider's probe answers for its own
    /// (primary-build) records; a selected build whose cdot alignment of the
    /// transcript is another numeric version is not exact, since the bases
    /// read for it are synthesized from that version's alignment even when the
    /// record keeps the requested identifier. (A different spelling of the same
    /// version is left to the identity checks.)
    fn version_exact_on_build(&self, transcript_id: &str, build_hint: Option<&str>) -> bool {
        if !self.provider.has_transcript_version_exact(transcript_id) {
            return false;
        }
        let (Some(build), Some(requested)) = (build_hint, numeric_version(transcript_id)) else {
            return true;
        };
        match self
            .projector
            .mapper()
            .cdot()
            .get_transcript_on_build_with_key(transcript_id, build)
        {
            Some((key, _)) => numeric_version(key).is_none_or(|aligned| aligned == requested),
            None => true,
        }
    }

    /// The net indel length of a transcript-axis variant counted in the genome
    /// frame, for the `is_frameshift` fallback only (#2317): the length of its
    /// `g.` form when the projection has one, else
    /// [`Self::bare_transcript_genome_span`] applied to its edit.
    fn genome_frame_indel_length(
        &self,
        variant: &HgvsVariant,
        genomic: Option<&HgvsVariant>,
        transcript_id: &str,
    ) -> Option<i64> {
        if let Some(g) = genomic {
            return crate::python_helpers::get_indel_length(g);
        }
        let span = self.bare_transcript_genome_span(variant, transcript_id)?;
        crate::python_helpers::indel_length_from_span(variant, |_| Some(span))
    }

    /// The number of genome bases a bare `c.`/`n.`/`r.` interval covers, from
    /// its endpoints mapped through the transcript's exons, or `None` when an
    /// endpoint cannot be mapped, the interval runs backwards on the genome, or
    /// the inclusive length cannot be represented as an `i64`.
    ///
    /// Used only to compute a length for the `is_frameshift` fallback (#2317)
    /// when the projection exposes no `g.` axis. It writes no coordinate: #327
    /// keeps a bare transcript input from naming a genomic parent, and nothing
    /// here does. The endpoints are mapped exactly as the genome pivot maps
    /// them ([`Self::map_cnr_position_to_genome`]), so the span equals the
    /// length of the `g.` form the same variant gets with a parent.
    fn bare_transcript_genome_span(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Option<i64> {
        use crate::hgvs::location::CdsPos;
        let (start, end, tx_relative) = match variant {
            HgvsVariant::Cds(v) => (
                *v.loc_edit.location.start.inner()?,
                *v.loc_edit.location.end.inner()?,
                false,
            ),
            HgvsVariant::Tx(v) => {
                let (s, e) = (
                    v.loc_edit.location.start.inner()?,
                    v.loc_edit.location.end.inner()?,
                );
                // `n.*N` has no genome mapping here (see the pivot's #1768 guard).
                if s.downstream || e.downstream {
                    return None;
                }
                let to_cds = |p: &TxPos| CdsPos {
                    base: p.base,
                    offset: p.offset,
                    utr3: false,
                    special: None,
                };
                (to_cds(s), to_cds(e), true)
            }
            HgvsVariant::Rna(v) => {
                let (s, e) = (
                    v.loc_edit.location.start.inner()?,
                    v.loc_edit.location.end.inner()?,
                );
                let to_cds = |p: &crate::hgvs::location::RnaPos| CdsPos {
                    base: p.base,
                    offset: p.offset,
                    utr3: p.utr3,
                    special: None,
                };
                (to_cds(s), to_cds(e), false)
            }
            _ => return None,
        };
        if start.is_unknown() || start.is_special() || end.is_unknown() || end.is_special() {
            return None;
        }
        let cdot_tx = self
            .projector
            .mapper()
            .cdot()
            .get_transcript(transcript_id)?;
        let is_coding = cdot_tx.cds_start.is_some() && cdot_tx.cds_end.is_some();
        if !is_coding && (start.utr3 || end.utr3) {
            return None;
        }
        let is_cds_input = matches!(variant, HgvsVariant::Cds(_));
        let map = |p: CdsPos| {
            self.map_cnr_position_to_genome(
                cdot_tx,
                transcript_id,
                p,
                is_coding,
                is_cds_input,
                tx_relative,
                None,
            )
            .ok()
        };
        let (g_start, g_end) = (map(start)?, map(end)?);
        let (lo, hi) = match cdot_tx.strand {
            crate::reference::Strand::Minus => (g_end, g_start),
            _ => (g_start, g_end),
        };
        i64::try_from(hi.checked_sub(lo)?.checked_add(1)?).ok()
    }

    /// Map a single c./n./r. position (as `CdsPos`) onto a genome coordinate on
    /// the transcript's chromosome. Encapsulates: the n./r. → CDS-frame
    /// conversion (`to_cds_frame`, #693), the coding (`cds_to_genome_on_build`)
    /// vs non-coding (`tx_to_genome`) primitive split, the #797 poly-A `c.*`
    /// fallback (coding, cds input only), and the #644 sequence-aware exon-indel
    /// correction. This is the reusable "coordinate math" #868 wanted separable
    /// from the outer pivot (step 5). Lifts the former `map_pos`/`to_cds_frame`
    /// closures verbatim.
    #[allow(clippy::too_many_arguments)]
    fn map_cnr_position_to_genome(
        &self,
        cdot_tx: &crate::data::cdot::CdotTranscript,
        transcript_id: &str,
        p: crate::hgvs::location::CdsPos,
        is_coding: bool,
        is_cds_input: bool,
        input_base_is_tx_relative: bool,
        build_hint: Option<&'static str>,
    ) -> Result<u64, FerroError> {
        use crate::hgvs::location::CdsPos;
        let cdot_mapper = self.projector.mapper();
        // For an `n.`/`r.` input on a coding transcript, the carried `base` is a
        // 1-based *transcript* position, not a CDS coordinate; convert it to the
        // CDS frame before the CDS-aware genome mapping (#693). An exonic
        // position converts directly; an intronic-offset position converts its
        // exon-anchor `base` and keeps the offset/utr3 flags. A transcript
        // position that cannot be expressed in the CDS frame (`base < 1`, or a
        // `None` conversion for a position past the last exon) is rejected here:
        // leaving it unconverted would let the CDS-aware mapping interpret an
        // `n.`/`r.` coordinate as a `c.` coordinate and emit the wrong g.
        // position (#693).
        let to_cds_frame = |p: CdsPos| -> Result<CdsPos, FerroError> {
            // A position already flagged 3'UTR/downstream (`r.*N`, `n.*N`) carries
            // its `*N` distance in `base`, not an absolute 1-based transcript
            // position — feeding it to `cds_pos_from_tx_pos` would renumber it as a
            // transcript base. Leave such positions untouched so the downstream
            // CDS-aware mapping interprets the `*N` directly.
            if !(input_base_is_tx_relative && is_coding) || p.utr3 {
                return Ok(p);
            }
            if p.base < 1 {
                return Err(FerroError::InvalidCoordinates {
                    msg: format!(
                        "transcript position {} is outside coding transcript {} and cannot be \
                         mapped as a CDS coordinate",
                        p.base, transcript_id
                    ),
                });
            }
            match cdot_tx.cds_pos_from_tx_pos((p.base - 1) as u64) {
                Some(cds) => Ok(CdsPos {
                    base: cds.base,
                    offset: p.offset,
                    // Keep the resolved 3'UTR flag even for intronic anchors
                    // (`c.*N±M`); dropping it when an offset is present would
                    // collapse a 3'UTR intron into a plain `c.N±M`.
                    utr3: cds.utr3,
                    special: p.special,
                }),
                None => Err(FerroError::InvalidCoordinates {
                    msg: format!(
                        "transcript position {} is outside coding transcript {} and cannot be \
                         mapped as a CDS coordinate",
                        p.base, transcript_id
                    ),
                }),
            }
        };
        let p = to_cds_frame(p)?;
        if is_coding {
            let result = match cdot_mapper.cds_to_genome_on_build(transcript_id, &p, build_hint) {
                Ok(r) => r,
                Err(e) => {
                    // Poly-A-region 3'UTR fallback (#797). A `c.*` position
                    // can land in the transcript's post-transcriptional
                    // poly-A tail, which the (e.g. #790-derived) exon→genome
                    // map strips — so `cds_to_genome` declines. mutalyzer
                    // maps such positions by a contiguous coordinate walk into
                    // downstream genome from the transcript's own 3'-terminal
                    // exon. `try_extend_polya_to_genome` self-gates (a `c.*`
                    // position whose base lands in the poly-A region, an
                    // optional positive downstream offset, and an effective
                    // tx position within the transcript's TRUE length, i.e.
                    // inside the real poly-A tail) and returns None to
                    // propagate the original decline otherwise — so beyond
                    // the tail we never walk into non-transcript genome.
                    if is_cds_input {
                        if let Some(g) = self.try_extend_polya_to_genome(cdot_tx, transcript_id, &p)
                        {
                            return Ok(g);
                        }
                    }
                    return Err(e);
                }
            };
            // Sequence-aware correction (#644), mirroring the g.→c. path.
            // Only simple exonic positions are corrected; intronic / special
            // positions are derived by boundary arithmetic the realignment
            // doesn't model, so leave them to the naive result.
            if p.offset.is_some() || p.special.is_some() || p.utr3 {
                return Ok(result.variant.base);
            }
            let tx_pos = match cdot_tx.cds_to_tx(p.base) {
                Some(t) => t,
                None => return Ok(result.variant.base),
            };
            self.correct_genome_for_exon_indel(cdot_tx, transcript_id, tx_pos, result.variant.base)
        } else {
            if p.offset.is_some() {
                // Intronic n. offsets require coding-style exon-boundary
                // arithmetic; we don't currently expose that primitive
                // for non-coding transcripts. Surface a clear error.
                return Err(FerroError::UnsupportedProjection {
                    reason: format!(
                        "project_to_genomic does not yet support intronic offsets on \
                         non-coding transcripts ({}); see #332",
                        transcript_id
                    ),
                });
            }
            // `base` is 1-based on TxPos / RnaPos; cdot's tx coords are
            // 0-based, so subtract 1.
            if p.base <= 0 {
                return Err(FerroError::InvalidCoordinates {
                    msg: format!(
                        "non-coding transcript {} position must be positive, got {}",
                        transcript_id, p.base
                    ),
                });
            }
            let tx_pos_0based = (p.base - 1) as u64;
            let naive = cdot_tx.tx_to_genome(tx_pos_0based).ok_or_else(|| {
                FerroError::InvalidCoordinates {
                    msg: format!(
                        "tx position {} not in any exon of {}",
                        p.base, transcript_id
                    ),
                }
            })?;
            // Sequence-aware correction (#644): the inbound g.→n. path runs
            // `correct_cds_for_exon_indel` regardless of coding status, so a
            // non-coding `n.`/`r.` coordinate is corrected on the way in.
            // Apply the matching outbound correction here so it round-trips.
            self.correct_genome_for_exon_indel(cdot_tx, transcript_id, tx_pos_0based, naive)
        }
    }

    fn project_to_genomic_nc(&self, variant: &HgvsVariant) -> Result<HgvsVariant, FerroError> {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::interval::GenomeInterval;
        use crate::hgvs::location::{CdsPos, GenomePos, TxPos};
        use crate::hgvs::variant::{GenomeVariant, HgvsVariant, LocEdit};
        use crate::reference::Strand as RefStrand;

        // The `UncertainBoundary<T>` → `T` resolver lives at module scope
        // (`resolve_uncertain_boundary`) so the direct bare-NM_ path shares the
        // exact `?`-vs-range classification used here.

        // 0. Reject variant kinds that have no genomic coordinate counterpart
        //    in this iteration (see #328 for allele support).
        match variant {
            HgvsVariant::Genome(_) => return Ok(variant.clone()),
            HgvsVariant::Protein(_) => {
                return Err(FerroError::UnsupportedProjection {
                    reason: "project_to_genomic does not support protein (p.) inputs".to_string(),
                })
            }
            HgvsVariant::Mt(_) => {
                return Err(FerroError::UnsupportedProjection {
                    reason: "project_to_genomic does not support mitochondrial (m.) inputs"
                        .to_string(),
                })
            }
            HgvsVariant::Circular(_) => {
                return Err(FerroError::UnsupportedProjection {
                    reason: "project_to_genomic does not support circular (o.) inputs".to_string(),
                })
            }
            HgvsVariant::RnaFusion(_) => {
                return Err(FerroError::UnsupportedProjection {
                    reason: "project_to_genomic does not support RNA fusion inputs".to_string(),
                })
            }
            HgvsVariant::GenomeRing(_) => {
                return Err(FerroError::UnsupportedProjection {
                    reason: "project_to_genomic does not support genome ring inputs".to_string(),
                })
            }
            HgvsVariant::Supernumerary(_) => {
                return Err(FerroError::UnsupportedProjection {
                    reason: "project_to_genomic does not support supernumerary (sup) inputs"
                        .to_string(),
                })
            }
            // Unreachable in practice: `project_to_genomic` handles `Allele`
            // before delegating here (#851). Kept for match exhaustiveness.
            HgvsVariant::Allele(_) => {
                return Err(FerroError::UnsupportedProjection {
                    reason: "project_to_genomic_nc does not handle allele inputs directly (#851)"
                        .to_string(),
                })
            }
            HgvsVariant::NullAllele | HgvsVariant::UnknownAllele => {
                return Err(FerroError::UnsupportedProjection {
                    reason: "project_to_genomic does not support null/unknown allele markers"
                        .to_string(),
                })
            }
            HgvsVariant::Cds(_) | HgvsVariant::Tx(_) | HgvsVariant::Rna(_) => {}
        }

        // 1. Pull the common pieces (accession, gene_symbol, edit, raw start/end
        //    as CdsPos) out of each transcript-coord variant kind. RNA and Tx
        //    positions have the same shape as CdsPos (base / offset / utr3-or-
        //    downstream), so we normalize to CdsPos here. Coding positions
        //    route through `data::mapping::CoordinateMapper::cds_to_genome`
        //    (which also handles intronic offsets and the `utr3` flag); the
        //    non-coding path uses `CdotTranscript::tx_to_genome` directly.
        // `input_base_is_tx_relative` marks the inputs whose `base` is a 1-based
        // *transcript* position, which must be converted to a CDS coordinate
        // before the CDS-aware genome mapping runs (#693) — without it, `n.204`
        // is mapped as if it were `c.204`.
        //
        // That is `n.` only. A `c.` input is already CDS-relative, and so is an
        // `r.` input: on a coding transcript the `r.` axis IS the `c.` axis
        // (`r.N` describes the same base as `c.N`; HGVS
        // `background/numbering.md` L58/L61, pinned by #469). Marking `r.` as
        // tx-relative applied the CDS offset to a coordinate that never carried
        // it, silently landing the genomic result `cds_start` bases away — which
        // on a transcript with large introns is hundreds of kb (#1177). On a
        // non-coding transcript `r.` and `n.` do coincide, but `to_cds_frame`
        // self-gates on `is_coding`, so no conversion runs there either way.
        let (
            accession,
            gene_symbol,
            edit_mu,
            axis_label,
            start_cds,
            end_cds,
            input_base_is_tx_relative,
        ) = match variant {
            HgvsVariant::Cds(v) => {
                let s = resolve_uncertain_boundary(&v.loc_edit.location.start, "c.", "start")?;
                let e = resolve_uncertain_boundary(&v.loc_edit.location.end, "c.", "end")?;
                (
                    v.accession.clone(),
                    v.gene_symbol.clone(),
                    v.loc_edit.edit.clone(),
                    "c.",
                    s,
                    e,
                    false,
                )
            }
            HgvsVariant::Tx(v) => {
                let s = resolve_uncertain_boundary(&v.loc_edit.location.start, "n.", "start")?;
                let e = resolve_uncertain_boundary(&v.loc_edit.location.end, "n.", "end")?;
                // A 3'-downstream (`n.*N`) endpoint is refused here, as
                // `project_noncoding_direct` already refuses one, because the pivot
                // below can neither honour it nor carry it (#1768).
                //
                // The two guards are NOT identical and must not be described as
                // such: `project_noncoding_direct` reshapes `r.` into `TxPos`
                // before its check, so it refuses `*N` on both axes
                // unconditionally. Here the axes part company — `r.*N` on a
                // CODING transcript is `c.*N` and projects correctly — so the
                // `r.` half is transcript-dependent and is guarded further
                // down, once `is_coding` is known.
                //
                // `TxPos::downstream` states `*N` as "N bases after the transcript
                // end", but the reshape immediately under this guard folds it into
                // `CdsPos.utr3`, which means "N bases after the STOP CODON" — two
                // different positions on any transcript with a 3'UTR. Measured on a
                // 15-base transcript whose CDS ends at tx 12,
                // `NC_000001.11(NM_UTR.1):n.*1del` came back as `c.*1del` /
                // `n.13del`: reinterpreted onto the CDS axis, and the marker gone
                // from the `n.` axis it was written on. On a NON-coding transcript
                // the same input is worse — `map_cnr_position_to_genome`'s
                // non-coding branch never reads `utr3` at all, so `n.*5` maps to
                // exactly the genome position `n.5` does.
                //
                // Nothing downstream can repair either case: the transcript axis is
                // rebuilt from the mapped genome coordinate, and both `TxPos::new`
                // and the CDS→`n.` derivation emit a plain `n.<base>`. So refuse,
                // rather than renumber silently.
                if s.downstream || e.downstream {
                    return Err(FerroError::UnsupportedProjection {
                        reason: "cannot project 3'-downstream (`*N`) positions on an n. input: \
                                 the genome pivot has no transcript-axis representation for \
                                 them and would silently renumber the position"
                            .to_string(),
                    });
                }
                let to_cds = |p: TxPos| CdsPos {
                    base: p.base,
                    offset: p.offset,
                    utr3: p.downstream,
                    special: None,
                };
                (
                    v.accession.clone(),
                    v.gene_symbol.clone(),
                    v.loc_edit.edit.clone(),
                    "n.",
                    to_cds(s),
                    to_cds(e),
                    true,
                )
            }
            HgvsVariant::Rna(v) => {
                let s = resolve_uncertain_boundary(&v.loc_edit.location.start, "r.", "start")?;
                let e = resolve_uncertain_boundary(&v.loc_edit.location.end, "r.", "end")?;
                // RnaPos mirrors CdsPos in both shape AND numbering: on a
                // coding transcript `r.` is the `c.` axis, so this reshape is
                // the whole conversion and the position must NOT be rebased
                // again (`false` below, #1177).
                let to_cds = |p: crate::hgvs::location::RnaPos| CdsPos {
                    base: p.base,
                    offset: p.offset,
                    utr3: p.utr3,
                    special: None,
                };
                (
                    v.accession.clone(),
                    v.gene_symbol.clone(),
                    v.loc_edit.edit.clone(),
                    "r.",
                    to_cds(s),
                    to_cds(e),
                    false,
                )
            }
            _ => unreachable!("variant kind already filtered above"),
        };

        // 1b. Reject the RNA-only *effects*. The kind ladder above asks "does
        //     this axis have a genomic counterpart"; this asks the same of the
        //     edit, which is a separate question and was never asked (#1264).
        //
        //     `spl` ("splicing affected", `RNA/splicing.md`) and `0` ("no
        //     product") describe what happens to the transcript, not a sequence
        //     change at a genomic locus, so there is no `g.spl` or `g.0` to
        //     emit. The trap is that the *position* maps perfectly well: the
        //     projector converted it and carried the edit token through
        //     verbatim, rendering `NC_000023.11:g.spl` — a string ferro's own
        //     parser rejects.
        //
        //     The check sits *after* the axis extraction, not on
        //     `HgvsVariant::Rna` before it, because these edits are not confined
        //     to the `r.` axis: `n.0` is a valid spec form for a non-coding
        //     transcript and parses to `HgvsVariant::Tx` (`parse_rna_no_product`
        //     is probed from the `n.` whole-entity path), so an `Rna`-only guard
        //     let it straight through: `NC_000001.11(NM_…):n.0` reported its
        //     genomic axis as `NC_000001.11:g.0`, which ferro cannot re-parse —
        //     the same defect as `g.spl`, reached by the other axis. The
        //     enumeration corpus carries no `n.0` input, so the census that found
        //     the `r.` half could not see this one. Asking the question of
        //     `edit_mu`, which every arm above populates, states the rule once
        //     for every axis that can reach here.
        //
        //     `hgvs_to_vcf` already declines exactly these two edits for
        //     exactly this reason (`vcf/from_hgvs.rs`), so this makes the two
        //     conversion paths agree rather than inventing a rule.
        if let Some(edit @ (NaEdit::Splice { .. } | NaEdit::NoProduct)) = edit_mu.inner() {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "`{axis_label}{edit}` is an RNA-level effect, not a sequence change, so it \
                     has no genomic representation"
                ),
            });
        }

        // 2. Reject `?` position sentinels explicitly — these have base == 0
        //    and no offset, which would otherwise propagate into the genomic
        //    mapper as a meaningless coordinate.
        if start_cds.is_unknown()
            || start_cds.is_special()
            || end_cds.is_unknown()
            || end_cds.is_special()
        {
            return Err(FerroError::UnsupportedProjection {
                reason: "project_to_genomic cannot resolve `?` or special (pter/qter/cen) \
                         position sentinels"
                    .to_string(),
            });
        }

        // 3. Resolve the genomic parent reference. Normally this is an explicit
        //    NG/NC parent on `genomic_context` — per #327 we do NOT synthesize a
        //    parent from cdot. The one exception is an LRG transcript/protein
        //    input (`LRG_<n>t<m>` / `LRG_<n>p<m>`): its genomic parent `LRG_<n>`
        //    is determined *structurally* by the accession itself, not inferred
        //    from cdot, so we derive it when no explicit parent is given (#480).
        let parent = match accession.genomic_context.as_deref().cloned() {
            Some(p) => p,
            None => Self::lrg_genomic_parent(&accession).ok_or_else(|| {
                FerroError::UnsupportedProjection {
                    reason: format!(
                        "input variant has no parent reference (genomic_context) on accession {}; \
                         project_to_genomic requires an explicit NG/NC parent (see #327)",
                        accession.full()
                    ),
                }
            })?,
        };

        // 4. Resolve the transcript via the cdot mapper (the same backing
        //    store used by the g. → c./n. path).  Working directly off cdot
        //    keeps us symmetric with `project_single_inner` and avoids a
        //    second `provider.get_transcript` load whose exon entries may
        //    lack genomic coordinates. When the NG/NC parent's version
        //    disambiguates a genome build (NC_*.10 → GRCh37, NC_*.11 →
        //    GRCh38) we ask cdot for that build's view so multi-build cdot
        //    loads project against the correct alignment (issue #389).
        let transcript_id = accession.transcript_accession();
        // Prefer the genome build encoded by the parent's chromosomal placement.
        // An `NG_`/`LRG_` parent accession carries no build, so without this the
        // cdot pivot below would fall back to cdot's primary build and could
        // compute coordinates on a different `NC_` build than the one the
        // placement — and the downstream re-anchor / de-anchor steps that stamp
        // `placement.nc` — assume (#646). Fall back to the parent's own build tag
        // (e.g. an explicit `NC_*` parent) when there is no placement.
        // Prefer the build the *input variant* carries (an explicit `NC_*.10`/`.11`
        // accession or `genomic_context`, or a `GRCh37(...)` assembly tag) — the
        // authoritative signal of intended build (#653/#713). Only when the input
        // is build-agnostic (e.g. a bare `NG_` parent) fall back to the build
        // implied by the GRCh38-preferred placement, then to the parent's own
        // version. Deriving the build from the variant first (rather than from the
        // chosen placement) lets the placement *selection* below honor it, instead
        // of being circularly fixed to GRCh38.
        let build_hint = self.build_hint_for_genomic_parent(variant, &parent);
        // Silent version-substitution gate (#785), c.→g. direction. Extracted to
        // `enforce_exact_transcript_version` (#868); called here before the
        // `get_transcript` pivot, with the same guard predicate as its argument.
        self.enforce_exact_transcript_version(
            &transcript_id,
            accession.version.is_some() && is_transcript_accession(&transcript_id),
            build_hint,
        )?;
        let (cdot_key, cdot_tx) =
            self.cdot_tx_with_build_hint_and_key(&transcript_id, build_hint)?;
        Self::validate_par_y_transcript_identity(cdot_key)?;
        let strand = cdot_tx.strand;
        if strand == RefStrand::Unknown {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "transcript {} has unknown strand; cannot project to g.",
                    transcript_id
                ),
            });
        }

        // 5. Pick the right primitive: for coding transcripts use the
        //    CDS-aware path from `data::mapping` (handles intronic offsets,
        //    UTR markers, and strand swap). For non-coding transcripts the
        //    input `base` is the 1-based tx_pos directly; convert it to the
        //    0-based form cdot exposes and use `CdotTranscript::tx_to_genome`.
        let is_coding = cdot_tx.cds_start.is_some() && cdot_tx.cds_end.is_some();

        // The `r.` half of #1768's refusal, which can only be asked here.
        //
        // The `n.` guard above is unconditional because `n.*N` never has a
        // referent. `r.*N` is not the same claim: on a CODING transcript the
        // `r.` axis IS the `c.` axis, so `r.*1` genuinely means `c.*1` and
        // projects correctly (`project_to_genomic_still_accepts_a_downstream_r_position`).
        // On a NON-coding transcript there is no stop codon for `*N` to be
        // relative to, and the non-coding branch of `map_cnr_position_to_genome`
        // never reads `utr3` at all — so `r.*5` and `r.5` returned the SAME
        // genomic coordinate (measured: both `NC_000001.11(NCGENE):g.1004del`),
        // which is the identical "two descriptions, one answer" defect the `n.`
        // guard refuses. `project_noncoding_direct` already refuses `*N` on both
        // axes; this is what makes the pivot path agree with it rather than
        // renumber what the other declines.
        //
        // It sits here rather than beside the `n.` guard because the axis alone
        // does not decide it — `is_coding` is not known until the cdot record is
        // resolved, immediately above.
        if !is_coding && (start_cds.utr3 || end_cds.utr3) {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "cannot project 3'-downstream (`*N`) positions on a {axis_label} input \
                     against non-coding transcript {transcript_id}: it has no stop codon for \
                     `*N` to be relative to, and the non-coding mapping would silently \
                     renumber the position as an in-transcript one"
                ),
            });
        }

        // The poly-A 3'UTR fallback inside `map_cnr_position_to_genome` is a
        // `c.*`-only refinement (#797): it reinterprets a `c.*` 3'UTR endpoint
        // that lands in the transcript's post-transcriptional poly-A tail.
        // `n.`/`r.` inputs are reshaped into `CdsPos` (with `utr3` carrying their
        // own downstream/3'UTR flag), so without this gate an off-exon `n.*`/`r.*`
        // endpoint would be reinterpreted as a `c.*` poly-A walk and emit a
        // genomic coordinate from a coordinate class that has no poly-A
        // semantics. Restrict the fallback to genuine `c.` (CDS) inputs.
        let is_cds_input = matches!(variant, HgvsVariant::Cds(_));
        // The coordinate map (n./r.→CDS frame #693, coding/non-coding split, #797
        // poly-A fallback, #644 correction) is extracted to
        // `map_cnr_position_to_genome` (#868).
        let start_g = self.map_cnr_position_to_genome(
            cdot_tx,
            &transcript_id,
            start_cds,
            is_coding,
            is_cds_input,
            input_base_is_tx_relative,
            build_hint,
        )?;
        let end_g = self.map_cnr_position_to_genome(
            cdot_tx,
            &transcript_id,
            end_cds,
            is_coding,
            is_cds_input,
            input_base_is_tx_relative,
            build_hint,
        )?;

        // 6. Build the genomic interval. On minus strand the c./n./r. interval
        //    runs anti-parallel to the genome, so the smaller genomic coord
        //    becomes the start.
        let (g_start_pos, g_end_pos) = match strand {
            RefStrand::Plus => (GenomePos::new(start_g), GenomePos::new(end_g)),
            RefStrand::Minus => (GenomePos::new(end_g), GenomePos::new(start_g)),
            RefStrand::Unknown => {
                return Err(FerroError::UnsupportedProjection {
                    reason: format!(
                        "transcript {} has unknown strand; cannot project to g.",
                        transcript_id
                    ),
                });
            }
        };
        let g_interval = GenomeInterval::new(g_start_pos, g_end_pos);

        // 7. Transform the edit for the transcript strand. The c./n./r. edit
        //    reads on the transcript's sense strand; on minus strand we need
        //    to reverse-complement to put it back onto the genomic reference.
        //    We extract the concrete `NaEdit` (preserving `Mu` certainty) and
        //    apply `transform_edit_for_strand` from the project::edit module.
        let edit_inner =
            edit_mu
                .inner()
                .cloned()
                .ok_or_else(|| FerroError::UnsupportedProjection {
                    reason: "project_to_genomic requires a concrete edit (not `?`)".to_string(),
                })?;
        let g_edit_inner: NaEdit = transform_edit_for_strand(&edit_inner, strand);
        // Preserve the Mu certainty (Certain vs Uncertain).
        let g_edit_mu = edit_mu.map(|_| g_edit_inner);

        // This NC-frame result is the **pivot** used downstream (genome→CDS via
        // cdot needs chromosome coordinates). The public `project_to_genomic`
        // re-anchors it into an NG_/LRG_ parent's own frame for the genomic
        // *output*; the pivot must stay NC (#480).
        let g_variant = GenomeVariant {
            accession: parent,
            gene_symbol,
            loc_edit: LocEdit::with_uncertainty(g_interval, g_edit_mu),
        };
        Ok(HgvsVariant::Genome(g_variant))
    }

    /// Re-anchor an NC-frame genome variant into a genomic parent's own frame
    /// using its [`GenomicPlacement`] (#480): map each endpoint with
    /// [`GenomicPlacement::nc_to_parent`], and reverse-complement the edit when
    /// the parent runs antiparallel to the chromosome. If an endpoint falls
    /// outside the placed span the variant is returned unchanged (chromosome
    /// frame).
    ///
    /// The transform is affine only when the placement carries no alignment
    /// gaps (#1833); an LRG whose record lists indel `<diff>`s is mapped through
    /// its gap list instead, and an endpoint landing on a chromosome base the
    /// parent does not contain declines like an out-of-span one.
    fn reanchor_genome_to_parent(
        gv: crate::hgvs::variant::GenomeVariant,
        placement: &crate::reference::GenomicPlacement,
    ) -> Result<crate::hgvs::variant::GenomeVariant, FerroError> {
        use crate::hgvs::interval::GenomeInterval;
        use crate::hgvs::variant::GenomeVariant;
        let bounds = match (
            gv.loc_edit.location.start.inner(),
            gv.loc_edit.location.end.inner(),
        ) {
            (Some(s), Some(e)) => Some((s.base, e.base)),
            _ => None,
        };
        let Some((nc_lo, nc_hi)) = bounds else {
            // Uncertain/compound endpoint: no single position to re-anchor.
            // Decline rather than stamp the parent accession on an unresolved
            // chromosome coordinate, which would be invalid HGVS (#655).
            return Err(FerroError::InvalidCoordinates {
                msg: format!(
                    "cannot re-anchor {} into its NG_/LRG_ parent frame: an endpoint has no \
                     single resolved position (uncertain or compound boundary) (#480/#655)",
                    gv.accession.transcript_accession(),
                ),
            });
        };
        let (Some(a), Some(b)) = (placement.nc_to_parent(nc_lo), placement.nc_to_parent(nc_hi))
        else {
            // Endpoint falls outside the placed genomic span: the parent frame
            // cannot express this coordinate. Decline rather than emit a
            // chromosome coordinate under the parent accession (#655).
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "cannot re-anchor {} into its NG_/LRG_ parent frame: an endpoint falls \
                     outside the placed genomic span (#480/#655)",
                    gv.accession.transcript_accession(),
                ),
            });
        };
        // A minus-strand placement reverses coordinate order.
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        let interval = GenomeInterval::new(GenomePos::new(lo), GenomePos::new(hi));
        let edit = if placement.strand == crate::reference::Strand::Minus {
            gv.loc_edit
                .edit
                .map(|inner| transform_edit_for_strand(&inner, crate::reference::Strand::Minus))
        } else {
            gv.loc_edit.edit
        };
        Ok(GenomeVariant {
            accession: gv.accession,
            gene_symbol: gv.gene_symbol,
            loc_edit: LocEdit::with_uncertainty(interval, edit),
        })
    }

    /// If `variant` is a genome variant on an `NG_`/`LRG_` parent whose
    /// chromosomal [`GenomicPlacement`] is known, rewrite it into the chromosome
    /// (`NC_`) frame — the inverse of [`Self::reanchor_genome_to_parent`] (#480).
    ///
    /// cdot indexes and aligns transcripts on `NC_` contigs, so an `NG_`/`LRG_`
    /// genomic *input* (e.g. `NG_012337.1:g.4812_4813insTAC`) cannot be
    /// enumerated or projected in its own frame. Translating it into the `NC_`
    /// frame lets the normal fan-out path find and project onto the overlapping
    /// transcripts.
    ///
    /// Returns the rewritten variant and the original parent accession when a
    /// rewrite happened (so the per-transcript output can be re-framed under the
    /// parent); otherwise returns the input unchanged with `None`. The only
    /// error is the source transcript's PAR-Y identity refusal from the c.→g.
    /// pivot; any other pivot failure keeps the input unchanged as before.
    fn deanchor_genomic_parent_input(
        &self,
        variant: &HgvsVariant,
    ) -> Result<(HgvsVariant, Option<Accession>), FerroError> {
        use crate::hgvs::interval::GenomeInterval;
        use crate::hgvs::variant::GenomeVariant;

        // The parent placement is selected by the build the input variant carries
        // (an explicit `NC_*.10`/`.11` or `GRCh37(...)` tag; `None` for a bare
        // `NG_`, which defaults to GRCh38). `None` keeps the prior GRCh38-preferred
        // behavior, so this is inert until an explicit build is present (#653/#713).
        let build = self.build_hint_for_variant(variant);

        // Transcript-coordinate inputs (c./n./r.) carrying an NG_/LRG_
        // genomic_context are taken into the chromosome (NC_) frame here too, so
        // the fan-out below enumerates the OTHER overlapping transcripts
        // (cross-isoform) and frames each result under the parent (#646). Without
        // this they project only onto the input transcript, unframed.
        let cnr_accession = match variant {
            HgvsVariant::Cds(c) => Some(&c.accession),
            HgvsVariant::Tx(t) => Some(&t.accession),
            HgvsVariant::Rna(r) => Some(&r.accession),
            _ => None,
        };
        if let Some(acc) = cnr_accession {
            if let Some(ctx) = acc.genomic_context.as_deref() {
                if let Some(placement) = (ctx.prefix.as_ref() == "NG" || ctx.is_lrg())
                    .then(|| self.provider.genomic_placement_on_build(ctx, build))
                    .flatten()
                {
                    // A poly-A `c.*` endpoint (#797) has no genomic alignment, so
                    // `project_to_genomic_nc` now derives it by a contiguous walk to
                    // an OFF-exon `NC_` coordinate. De-anchoring to that synthetic
                    // `Genome` would seed the fan-out stab off the transcript span
                    // (and then fail genome→CDS re-derivation). Keep the input's
                    // transcript-coordinate (`c.`) form instead and just signal the
                    // parent for re-framing: the `c.` fan-out seed path
                    // (`extract_contig_and_pos`) anchors poly-A endpoints to the
                    // 3'-terminal exon, so enumeration + the multi-axis short-circuit
                    // proceed correctly — mirroring how a bare-`NM_` poly-A `c.*`
                    // already fans out.
                    if self.cds_input_has_polya_endpoint(variant) {
                        return Ok((variant.clone(), Some(ctx.clone())));
                    }
                    let pivot = match self.project_to_genomic_nc(variant) {
                        // The source transcript's own identity refusal is the
                        // answer: fanning out from the transcript input instead
                        // would let another candidate's error replace it.
                        Err(FerroError::UnsupportedProjection { reason })
                            if reason.starts_with(PAR_Y_IDENTITY_DECLINE_PREFIX) =>
                        {
                            return Err(FerroError::UnsupportedProjection { reason });
                        }
                        other => other,
                    };
                    if let Ok(HgvsVariant::Genome(nc_gv)) = pivot {
                        // `nc_gv` carries the parent (NG_/LRG_) accession but NC_
                        // coordinates. Stamp the placement's own `NC_` accession —
                        // the authoritative chromosome for this parent — so the
                        // projector enumerates transcripts at the locus. This
                        // mirrors the bare-genomic branch below and
                        // `reanchor_genome_to_parent`, which also key off
                        // `placement.nc`; deriving the contig from cdot instead can
                        // disagree when cdot stores a `chr`-style alias rather than
                        // the `NC_` accession.
                        let nc_variant = HgvsVariant::Genome(GenomeVariant {
                            accession: placement.nc.clone(),
                            gene_symbol: None,
                            loc_edit: nc_gv.loc_edit,
                        });
                        return Ok((nc_variant, Some(ctx.clone())));
                    }
                }
            }
        }

        let HgvsVariant::Genome(gv) = variant else {
            return Ok((variant.clone(), None));
        };
        let Some(placement) = self
            .provider
            .genomic_placement_on_build(&gv.accession, build)
        else {
            return Ok((variant.clone(), None));
        };
        let bounds = match (
            gv.loc_edit.location.start.inner(),
            gv.loc_edit.location.end.inner(),
        ) {
            (Some(s), Some(e)) => Some((s.base, e.base)),
            _ => None,
        };
        let Some((p_lo, p_hi)) = bounds else {
            return Ok((variant.clone(), None));
        };
        let (Some(a), Some(b)) = (placement.parent_to_nc(p_lo), placement.parent_to_nc(p_hi))
        else {
            return Ok((variant.clone(), None));
        };
        // A minus-strand placement reverses coordinate order.
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        let interval = GenomeInterval::new(GenomePos::new(lo), GenomePos::new(hi));
        // Resolve any range-reference insertion (`ins<start>_<end>`, `delins…`)
        // against the *parent* (`NG_`/`LRG_`) sequence in the parent frame BEFORE
        // de-anchoring, so the de-anchored variant carries a frame-independent
        // literal. The range-ref endpoints are parent-frame coordinates; left
        // unresolved they would be fetched against the `NC_` accession stamped
        // below and come back as `insNNN…` (#652). Best-effort: if the parent
        // sequence can't be fetched, keep the original edit (no regression).
        let parent_resolved_edit = gv.loc_edit.edit.clone().map(|inner| {
            match crate::normalize::rules::canonicalize_insertion_expand(
                &inner,
                // The bare parent accession (strips any genomic_context), matching
                // the accessor `reanchor_genome_to_parent` uses — `full()` would
                // prepend a `CTX(…)` wrapper and fail the provider name lookup.
                &gv.accession.transcript_accession(),
                crate::normalize::rules::InsCoordKind::Direct,
                &self.provider,
            ) {
                // Range reference resolved to a literal — carry the frame-independent bases.
                Ok(Some(resolved)) => resolved,
                // Legitimate no-op: a plain literal / count / non-range payload returns
                // `Ok(None)` (src/normalize/rules.rs); keep the original edit.
                Ok(None) => inner,
                // A genuine resolution failure (out-of-bounds range, non-IUPAC base,
                // provider error). Do NOT silently re-emit the unresolved
                // `ins<start>_<end>` as `insNNN…` (#652) without a trace: surface it so
                // an unresolvable range reference is at least visible. (Only the
                // source transcript's PAR-Y identity refusal declines through the
                // `Result`.)
                Err(e) => {
                    log::warn!(
                        "deanchor_genomic_parent_input: failed to resolve range-reference \
                         insertion against parent {}: {} — keeping the unresolved edit",
                        gv.accession.transcript_accession(),
                        e,
                    );
                    inner
                }
            }
        });
        let edit = if placement.strand == crate::reference::Strand::Minus {
            parent_resolved_edit
                .map(|inner| transform_edit_for_strand(&inner, crate::reference::Strand::Minus))
        } else {
            parent_resolved_edit
        };
        let parent = gv.accession.clone();
        let nc_variant = HgvsVariant::Genome(GenomeVariant {
            accession: placement.nc.clone(),
            gene_symbol: gv.gene_symbol.clone(),
            loc_edit: LocEdit::with_uncertainty(interval, edit),
        });
        Ok((nc_variant, Some(parent)))
    }

    /// Project an already-normalized g. variant onto the *curated* set of
    /// overlapping transcripts (#656), skipping re-normalization.
    ///
    /// The result is the curated enumerated set rather than every
    /// cdot-overlapping record: superseded transcript versions are collapsed
    /// (only the highest version per base accession is kept) and predicted
    /// `XM_`/`XR_` models are dropped when a curated `NM_`/`NR_` transcript
    /// covers the same locus; predicted models are kept only when they are the
    /// sole coverage. See [`select_enumerated_transcript_ids`] for the policy.
    ///
    /// Callers that pre-normalize once and then fan-out across transcripts
    /// should use this method. See [`project_all`] for error-handling semantics,
    /// including the error when every retained candidate refuses a raw PAR-Y identity.
    pub fn project_normalized_all(
        &self,
        variant: &HgvsVariant,
    ) -> Result<Vec<VariantProjection>, FerroError> {
        // Surface a contradictory `--assembly` override like every other public
        // entry point (#715). The internal caller `project_variant_all` already
        // warns before delegating, so it routes through the non-warning
        // `project_normalized_all_inner` to avoid double-warning.
        self.warn_assembly_conflict(variant);
        self.project_normalized_all_inner(variant)
    }

    /// Fan-out projection without the `--assembly`-conflict warning, for callers
    /// (e.g. [`project_variant_all`]) that have already emitted it.
    fn project_normalized_all_inner(
        &self,
        variant: &HgvsVariant,
    ) -> Result<Vec<VariantProjection>, FerroError> {
        // 2. Extract contig + first-base position from the normalized variant.
        //    For Allele variants we use the first inner variant's accession.
        //    c./n./r. inputs are resolved via cdot (contig from the
        //    transcript's exon table, position from the start-of-range
        //    transcript→genome projection) so PR #379's per-transcript
        //    widening reaches the fan-out path here (issue #389 item 3).
        let (contig, pos) = self.extract_contig_and_pos(variant)?;

        // 3. Find overlapping transcripts via the Projector (sorted by priority).
        let projection_result = self.projector.project(&contig, pos)?;

        // 3a. Apply the enumeration policy (#656/#933): scope to the input's own
        //     source database, collapse superseded versions, and prefer curated
        //     transcripts over predicted models, so the enumerated set matches
        //     the comparator's curated, single-source set rather than every
        //     cdot-overlapping record.
        // Classify the input's source by its accession *prefix* pattern, not the
        // `ensembl_style` flag: that flag means "no `_` separator" (true for bare
        // chromosome names like `chr1`), whereas `is_ensembl_prefix` strictly
        // matches the Ensembl `ENS<species><feature>` stable-id shape — the same
        // `ENS`-prefix classification `ReferenceSource::of` applies to the
        // transcript ids being filtered.
        let input_source = match variant.accession() {
            Some(a) if Accession::is_ensembl_prefix(&a.prefix) => ReferenceSource::Ensembl,
            _ => ReferenceSource::RefSeq,
        };
        let all_ids: Vec<&str> = projection_result
            .projections
            .iter()
            .map(|p| p.transcript_id.as_str())
            .collect();
        let keep: std::collections::HashSet<&str> =
            select_enumerated_transcript_ids(&all_ids, input_source)
                .into_iter()
                .collect();

        // 4. Project against each kept overlapping transcript (priority order preserved).
        let mut results = Vec::with_capacity(keep.len());
        let mut only_identity_declines = !keep.is_empty();
        let mut first_identity_decline = None;
        for tx_proj in &projection_result.projections {
            if !keep.contains(tx_proj.transcript_id.as_str()) {
                continue;
            }
            match self.project_variant_inner(variant, &tx_proj.transcript_id) {
                Ok(vp) => {
                    only_identity_declines = false;
                    results.push(vp);
                }
                Err(e) => {
                    log::trace!(
                        "project_normalized_all: skipping {} for {}: {}",
                        tx_proj.transcript_id,
                        variant,
                        e
                    );
                    if matches!(&e, FerroError::UnsupportedProjection { reason }
                        if reason.starts_with(PAR_Y_IDENTITY_DECLINE_PREFIX))
                    {
                        first_identity_decline.get_or_insert(e);
                    } else {
                        only_identity_declines = false;
                    }
                }
            }
        }

        // Do not confuse a fully refused identity set with an empty locus.
        // Mixed successes and unrelated failure suppression retain their policy.
        if let Some(decline) = first_identity_decline.filter(|_| only_identity_declines) {
            return Err(decline);
        }
        Ok(results)
    }

    // -------------------------------------------------------------------------
    // Private helpers
    // -------------------------------------------------------------------------

    /// Core projection logic, operating on a variant that is assumed to be
    /// already normalized.  Does NOT re-normalize.
    fn project_variant_inner(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Result<VariantProjection, FerroError> {
        Self::validate_par_y_transcript_identity(transcript_id)?;
        // An RNA-only effect is representable on its own axis and nowhere else,
        // so it is answered here rather than by the per-axis conversions (#1264).
        // Letting it fall through would surface the axis guards' `Err` as a
        // whole-projection failure and lose the one axis that *is* valid.
        if let Some(projection) = self.project_rna_only_effect(variant, transcript_id) {
            return Ok(projection);
        }
        let protein_decline = self.projection_identity_preflight(variant, transcript_id)?;
        let protein_allowed = protein_decline.is_none();
        // Dispatch on variant kind.
        let mut projection = match variant {
            HgvsVariant::Allele(allele) => {
                self.project_allele_inner(allele, variant, transcript_id, protein_allowed)?
            }
            _ => self.project_single_inner(variant, transcript_id, protein_allowed)?,
        };
        // Re-decide the codon-frame exception against the transcript this
        // projection names, rather than inheriting whatever the authoring axis
        // chose (#1664). Runs on the assembled projection so it can compare the
        // axis that carries the reading frame against the ones that do not.
        projection = self.apply_codon_frame_exception(projection, transcript_id)?;
        // Withhold a genomic axis that came out as a non-flanking insertion
        // (#1264). Done here, on the assembled projection, so only the genomic
        // axis declines: the same variant's c./n./r./p. forms are unaffected by
        // the junction and stay reported. See `non_flanking_insertion_reason`.
        if let Some(reason) = projection
            .genomic
            .as_ref()
            .and_then(non_flanking_insertion_reason)
        {
            projection.genomic = None;
            projection.axis_decline_reasons.genomic = Some(reason);
        }
        if let Some(reason) = protein_decline {
            projection.axis_decline_reasons.protein = Some(reason);
        }
        Self::finalize_par_y_identity(projection)
    }

    fn input_only_rna_effect(variant: &HgvsVariant, transcript_id: &str) -> bool {
        matches!(variant, HgvsVariant::Rna(rna)
            if matches!(rna.loc_edit.edit.inner(), Some(NaEdit::Splice { .. } | NaEdit::NoProduct))
                && rna.accession.transcript_accession_smol().as_str() == transcript_id)
    }

    /// Classify leaf requirements for preflight across nonempty aggregates.
    /// Optional cis metadata consumption is checked separately after fetching.
    /// Empty, mixed-axis and unsupported shapes retain normal metadata policy.
    fn projection_metadata_use(
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> ProjectionMetadataUse {
        match variant {
            HgvsVariant::Allele(allele)
                if !allele.variants.is_empty() && variant.coordinate_axis().is_some() =>
            {
                let mut use_kind = ProjectionMetadataUse::InputDerivedLeaves;
                for member in &allele.variants {
                    match Self::projection_metadata_use(member, transcript_id) {
                        ProjectionMetadataUse::Normal => return ProjectionMetadataUse::Normal,
                        ProjectionMetadataUse::PrimaryCdotOnly => {
                            use_kind = ProjectionMetadataUse::PrimaryCdotOnly
                        }
                        ProjectionMetadataUse::InputDerivedLeaves => {}
                    }
                }
                use_kind
            }
            _ if Self::input_only_rna_effect(variant, transcript_id) => {
                ProjectionMetadataUse::InputDerivedLeaves
            }
            HgvsVariant::Cds(cds)
                if cds_arm_terminus(cds).is_some()
                    && cds.accession.transcript_accession_smol().as_str() == transcript_id
                    && (cds.accession.genomic_context.is_some()
                        || Self::lrg_genomic_parent(&cds.accession).is_some()) =>
            {
                ProjectionMetadataUse::PrimaryCdotOnly
            }
            _ => ProjectionMetadataUse::Normal,
        }
    }

    /// Validate resolved reference keys before optional axes can discard fetch
    /// errors. Unavailable records remain optional; a resolved unsafe key does not.
    fn projection_identity_preflight(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Result<Option<String>, FerroError> {
        let metadata_use = Self::projection_metadata_use(variant, transcript_id);
        if metadata_use == ProjectionMetadataUse::InputDerivedLeaves {
            return Ok(None);
        }
        let bare_transcript = variant.coordinate_axis()
            != Some(crate::hgvs::variant::CoordinateAxis::Genomic)
            && variant
                .accession()
                .is_some_and(|a| a.genomic_context.is_none());
        let terminus = metadata_use == ProjectionMetadataUse::PrimaryCdotOnly;
        // The whole-arm handler reads primary cdot metadata even with a parent.
        let build = if bare_transcript || terminus {
            None
        } else if let Some(parent) = variant
            .accession()
            .and_then(|accession| accession.genomic_context.as_deref())
        {
            self.build_hint_for_genomic_parent(variant, parent)
        } else {
            self.build_hint_for_variant(variant)
        };
        let cdot = self.projector.mapper().cdot();
        if variant.coordinate_axis() == Some(crate::hgvs::variant::CoordinateAxis::Genomic) {
            let span = match build {
                Some(b) => cdot.transcript_genome_span_on_build(transcript_id, b),
                None => cdot.transcript_genome_span(transcript_id),
            };
            if span.is_none() {
                // The genome path must still report its existing exact-span
                // ReferenceNotFound, not validate unused fallback metadata.
                return Ok(None);
            }
        }
        let metadata = match build {
            Some(b) => cdot.get_transcript_on_build_with_key(transcript_id, b),
            None => cdot.get_transcript_with_key(transcript_id),
        };
        if let Some((key, _)) = metadata {
            Self::validate_par_y_transcript_identity(key)?;
            if terminus {
                // No provider record or protein is consumed by this shortcut.
                return Ok(None);
            }
        }

        let carrier = if terminus {
            variant.clone()
        } else {
            self.transcript_cache_carrier(variant, transcript_id, build)
        };
        let key = (transcript_id.to_string(), Self::parent_key_for(&carrier));
        let provider_tx = transcript_cache_get_or_fetch(&self.transcript_cache, key, || match self
            .provider
            .get_transcript_for_variant(&carrier)
        {
            Ok(tx) => Ok(tx),
            Err(FerroError::ReferenceNotFound { .. }) => {
                self.provider.get_transcript(transcript_id)
            }
            Err(error) => Err(error),
        })
        .ok();
        if let Some(tx) = provider_tx.as_ref() {
            // A wrong-build optional record cannot supply an axis. When cdot
            // is absent, however, the provider itself supplies coding metadata.
            if metadata.is_none()
                || Self::require_transcript_on_build(build, tx, transcript_id, "reference identity")
                    .is_ok()
            {
                Self::validate_par_y_transcript_identity(&tx.id)?;
            }
        }
        if lrg_protein_accession(transcript_id).is_some() {
            return Ok(None);
        }
        // A present cdot record is authoritative even when its protein is None.
        let protein = match metadata {
            Some((_, tx)) => tx.protein.as_deref(),
            None => provider_tx.as_ref().and_then(|tx| tx.protein_id.as_deref()),
        };
        Ok(protein.and_then(par_y_identity_decline))
    }

    /// Refuse a metadata transcript key whose HGVS spelling names another key.
    fn validate_par_y_transcript_identity(id: &str) -> Result<(), FerroError> {
        match par_y_identity_decline(id) {
            Some(reason) => Err(FerroError::UnsupportedProjection { reason }),
            None => Ok(()),
        }
    }

    /// Find unsafe metadata spelling in any member, not just an allele's first.
    fn par_y_axis_identity_decline(variant: &HgvsVariant) -> Option<String> {
        match variant {
            HgvsVariant::Allele(allele) => allele
                .variants
                .iter()
                .find_map(Self::par_y_axis_identity_decline),
            _ => variant.accession().and_then(|accession| {
                par_y_identity_decline(&accession.transcript_accession_smol())
            }),
        }
    }

    /// Validate assembled metadata-derived single/allele projections. Transcript
    /// identity loss refuses the projection; unsafe protein metadata declines
    /// only its axis. The guarded, input-derived RNA-only shortcut returns earlier.
    fn finalize_par_y_identity(
        mut projection: VariantProjection,
    ) -> Result<VariantProjection, FerroError> {
        for axis in [&projection.coding, &projection.noncoding, &projection.rna] {
            if let Some(reason) = axis.as_ref().and_then(Self::par_y_axis_identity_decline) {
                return Err(FerroError::UnsupportedProjection { reason });
            }
        }
        if let Some(reason) = projection
            .protein
            .as_ref()
            .and_then(Self::par_y_axis_identity_decline)
        {
            projection.protein = None;
            projection.axis_decline_reasons.protein = Some(reason);
        }
        Ok(projection)
    }

    /// Re-decide `DNA/delins.md:18`'s one-amino-acid exception against the
    /// transcript the projection names, instead of inheriting the partition the
    /// authoring axis happened to choose (#1664).
    ///
    /// The exception — "two variants separated by one nucleotide, together
    /// affecting one amino acid, should be described as a 'delins'" — is settled
    /// for this project (`rulings[delins-codon-carve-out-gap-one]`, `decided`),
    /// and the normalizer applies it wherever the *axis being written* carries a
    /// reading frame. In a projection that gate asks the wrong question: every
    /// axis here is rendered against one transcript, so the frame is available
    /// on all of them, and letting each axis answer for itself made one variant
    /// render as one member or two depending on which spelling the caller
    /// happened to hand in.
    ///
    /// Two halves, one rule:
    ///
    /// * **the transcript axes.** A genomic input arrives already partitioned by
    ///   a frameless normalization, and `c.`/`n.`/`r.`/`p.` inherit it verbatim.
    ///   Merging the coding allele and re-projecting from it puts every
    ///   transcript axis back on the partition the frame licenses.
    /// * **the genomic axis.** A transcript input keeps its merged form on
    ///   `c.`/`n.`/`r.`/`p.` and loses it on `g.`, where the derived form is
    ///   re-normalized in a frame-free axis and splits back apart. The pair is
    ///   re-merged from the coding axis's own answer.
    ///
    /// # The #79 boundary
    ///
    /// Closed issue #79 scoped this exception out of the bare genomic axis: a
    /// `g.` description names no transcript, so there is no frame to consult.
    /// That is preserved, and more simply than #1664's first cut managed:
    /// nothing here runs outside a projection, so plain `Normalizer::normalize`
    /// of a `g.` description is untouched, and the exception is applied only to
    /// axes that *have* a reading frame. There is deliberately no genomic half —
    /// a derived `g.` axis is still a `g.` description, and `general.md:23-31`
    /// makes the prefix a statement about the type of reference sequence used.
    /// See the comment at the end of this function for the full reasoning.
    fn apply_codon_frame_exception(
        &self,
        mut projection: VariantProjection,
        transcript_id: &str,
    ) -> Result<VariantProjection, FerroError> {
        use crate::project::codon_exception as codon;

        // Half one: a partition decided without a frame, inherited by axes that
        // have one. Re-normalizing the coding allele is what performs the merge
        // — the `c.` axis is CDS-relative, so the normalizer's own
        // `apply_coding_codon_exception` fires there — which keeps exactly one
        // implementation of the rule in the tree.
        if let Some(coding) = projection.coding.clone() {
            // The transcript is fetched only once a candidate pair exists, so a
            // projection this rule never touches pays no extra lookup.
            let pairs = codon::coding_codon_pairs(&coding);
            // EVERY candidate pair must clear the exon test, not just one. The
            // merge is the normalizer's and it merges all of them, so a single
            // junction-crossing pair anywhere in the allele makes the whole
            // re-normalization unsafe to run — there is no way to ask it for a
            // subset. Declining outright leaves the description exactly as the
            // axis produced it, which is the conservative direction.
            //
            // This is the TRIGGER only. `coding_codon_pairs` enumerates a
            // narrower shape than the re-normalization merges — see its docs for
            // the two measured ways — so an `all()` over it authorizes nothing
            // about the merges it never saw. The authorization is
            // `merged_members_stay_within_one_exon` below, which reads the
            // result instead of predicting it.
            let all_within_one_exon = !pairs.is_empty()
                && pairs.iter().all(|&(left, right)| {
                    self.codon_pair_is_within_one_exon(transcript_id, left, right)
                });
            if all_within_one_exon {
                if let Ok(merged) = self.normalizer.normalize(&coding) {
                    if codon::member_count(&merged) < codon::member_count(&coding)
                        && self.merged_members_stay_within_one_exon(transcript_id, &coding, &merged)
                    {
                        // Terminates: `merged` has strictly fewer members, so
                        // the re-projection's coding axis cannot re-enter here.
                        //
                        // A failed re-projection must not fail the projection.
                        // This is a refinement of an answer that is already
                        // valid — `projection` was built and is returnable — and
                        // the merge attempt two lines up is deliberately
                        // swallowed on failure for exactly that reason. A `?`
                        // here would make the two failure modes disagree and let
                        // the refinement destroy the result it was refining.
                        let Ok(mut reprojected) =
                            self.project_variant_inner(&merged, transcript_id)
                        else {
                            return Ok(projection);
                        };
                        // The reported genomic axis is not re-derived from the
                        // merged form: for a genomic input it is that input's
                        // own normalization, which is #79's answer and stays.
                        // Its decline reason travels with it and the other four
                        // axes' do not — they explain values the re-projection
                        // just derived. See `carry_pre_merge_state`.
                        codon::carry_pre_merge_state(&mut reprojected, &mut projection);
                        projection = reprojected;
                    }
                }
            }
        }

        // There is deliberately no second half re-merging the derived genomic
        // axis from the coding axis's answer.
        //
        // `general.md:23-31` makes the prefix a statement about the **type of
        // reference sequence used** — "`c` for a coding DNA reference sequence,
        // `g` for a linear genomic reference sequence" — and every frame-derived
        // rule in the recommendations is conditioned on that type, e.g.
        // `repeated.md:21`'s "using a coding DNA reference sequence (`"c."`
        // description)". A `g.` description therefore declares a genomic
        // reference no matter how gene-scoped its accession is: `LRG_199:g.…` is
        // genomic, `LRG_199t1:c.…` is the coding one. So there is no `NG_`/`LRG_`
        // carve-out to make either.
        //
        // Merging here would put information into the genomic string that cannot
        // be recovered from its own reference. Whether a transcript covers the
        // locus, which isoform, which strand, which frame — none of that is a
        // property of the genomic sequence; it is annotation, and it is routinely
        // ambiguous. Two consequences, and the second is the serious one:
        //
        // 1. The output is not reproducible. Given the string and the genome,
        //    nobody — including ferro — can re-derive the merge, which is exactly
        //    why it was not a fixed point.
        // 2. It is non-confluent **within one axis**: the merged and split forms
        //    denote the same bases on the same accession, so one genomic variant
        //    would have two stable strings depending on whether it was reached by
        //    projection or by normalization.
        //
        // That the projector happens to hold a transcript is *provenance*, and
        // `canonical-form-choice-when-both-legal` rules that ferro does not read
        // provenance at runtime. #79 had already scoped this exception out of the
        // bare genomic axis; the derived axis is the same question, because the
        // string it produces is a `g.` description either way.

        Ok(projection)
    }

    /// Does every member the re-normalization **produced** sit inside one exon?
    ///
    /// This is the authorization the codon-frame exception rests on, and it is
    /// stated over the merge's result rather than over a prediction of it.
    /// `codon_exception::coding_codon_pairs` enumerates a narrower shape than
    /// `normalize` merges — measured two ways, both recorded on that function —
    /// so an `all()` over its pairs licenses every merge it failed to
    /// enumerate. Reading the members that came out cannot fall behind the
    /// normalizer's rule set, because it never restates it.
    ///
    /// Declines when a produced member cannot be placed on the CDS body at all:
    /// there is then no basis to claim it stays inside one exon, which is the
    /// direction [`Self::codon_pair_is_within_one_exon`] already takes for an
    /// unservable transcript.
    fn merged_members_stay_within_one_exon(
        &self,
        transcript_id: &str,
        coding: &HgvsVariant,
        merged: &HgvsVariant,
    ) -> bool {
        let Some(spans) = crate::project::codon_exception::merged_member_spans(coding, merged)
        else {
            return false;
        };
        spans
            .iter()
            .all(|&(first, last)| self.codon_pair_is_within_one_exon(transcript_id, first, last))
    }

    /// Do CDS positions `left` and `right` sit inside one exon of
    /// `transcript_id`?
    ///
    /// `false` for an unservable transcript or one with no CDS: without an exon
    /// table there is no basis to claim the pair does not cross a junction, and
    /// the codon exception's caller declines on `false`.
    fn codon_pair_is_within_one_exon(&self, transcript_id: &str, left: i64, right: i64) -> bool {
        // `cached_get_transcript`, not `cached_get_transcript_for_variant`: for a
        // genomic-authored input the latter resolves the *chromosome* accession to
        // a CDS-less transcript — an `Ok`, so the `ReferenceNotFound` fallback to
        // `get_transcript(transcript_id)` never fires — which left `cds_start`
        // `None` and declined every codon-frame merge on the projected coding
        // axis, so `project --axis c` of a genomic cis allele disagreed with
        // `normalize` of the coding-authored form (#2127).
        let Ok(transcript) = self.cached_get_transcript(transcript_id) else {
            return false;
        };
        let Some(cds_start) = transcript.cds_start.and_then(|s| i64::try_from(s).ok()) else {
            return false;
        };
        // `Exon::start`/`end` are 1-based inclusive TRANSCRIPT coordinates, and
        // `c.n` is `cds_start + n - 1` on that axis.
        let (lo, hi) = (cds_start + left - 1, cds_start + right - 1);
        transcript.exons.iter().any(|exon| {
            i64::try_from(exon.start).is_ok_and(|start| start <= lo)
                && i64::try_from(exon.end).is_ok_and(|end| hi <= end)
        })
    }

    /// Project an RNA-only effect (`r.spl`, `r.spl?`, `r.0`): the `r.` axis is
    /// the input, every other axis declines with a reason (#1264).
    ///
    /// `RNA/splicing.md` defines `spl` as "splicing affected" and `0` as "no
    /// product" — statements about the transcript, not sequence changes at a
    /// locus, so no genomic, coding or protein counterpart exists. The
    /// projector had no `NaEdit::Splice` handling at all: it converted the
    /// *position*, which maps perfectly well, and carried the edit token
    /// through verbatim, emitting `NC_000023.11:g.spl` and `NM_….1:c.1spl` —
    /// strings ferro's own parser rejects.
    ///
    /// Answering here, rather than by returning `Err` from the per-axis
    /// conversions, keeps the decline *per axis*: the caller still gets
    /// `rna = Some(r.spl)`. `hgvs_to_vcf` declines the same two edits
    /// (`vcf/from_hgvs.rs`), so the conversion paths now agree.
    ///
    /// Returns `None` for every other input, leaving the normal dispatch alone.
    ///
    /// Unlike the empty-allele branch of [`Self::project_allele_inner`], this
    /// one deliberately does **not** check that `transcript_id` is a transcript
    /// cdot knows: that branch validates because it must read `gene_name` out of
    /// cdot to answer at all, whereas every field here comes from the input
    /// variant, and the answer — "the `r.` axis is the input, the rest decline"
    /// — is true whether or not a reference has been loaded. The check that does
    /// matter is that the input is on the transcript being asked about, which is
    /// enforced below.
    fn project_rna_only_effect(
        &self,
        variant: &HgvsVariant,
        transcript_id: &str,
    ) -> Option<VariantProjection> {
        use crate::hgvs::uncertainty::Mu;

        let HgvsVariant::Rna(rna) = variant else {
            return None;
        };
        let edit = rna.loc_edit.edit.inner()?;
        // Only claim the input when it is on the transcript being projected
        // against. This short-circuit runs *ahead* of the dispatch that checks
        // `transcript_id` for every other transcript-coordinate input, so
        // without the check here the projection would be stamped with a
        // transcript the variant is not on — and `project_normalized_all_inner`
        // calls this once per overlapping transcript, so a single `r.spl` would
        // be reported against every one of them.
        //
        // Declining to claim it (rather than erroring here) hands the input back
        // to the normal path, which raises the established `transcript_id
        // mismatch` error — one wording for one contract, in one place.
        if !Self::input_only_rna_effect(variant, transcript_id) {
            return None;
        }
        let reason = format!(
            "`r.{edit}` is an RNA-level effect, not a sequence change, so it has no \
             representation on this axis"
        );
        // The `rna` axis is documented as the *predicted* consequence (`r.(…)`),
        // and the path this replaces already wrapped `r.spl` as `r.(spl)`.
        // Preserve that so the only rows this change moves are the ones that
        // were genuinely broken.
        let mut predicted = rna.clone();
        predicted.loc_edit.edit = Mu::Uncertain(edit.clone());
        Some(VariantProjection {
            genomic: None,
            coding: None,
            noncoding: None,
            protein: None,
            rna: Some(HgvsVariant::Rna(predicted)),
            transcript_id: transcript_id.to_string(),
            gene_symbol: rna.gene_symbol.clone(),
            is_frameshift: false,
            // The effect names no exon/intron position to classify.
            is_intronic: false,
            is_utr: false,
            affects_init: false,
            normalization_warnings: Vec::new(),
            axis_decline_reasons: AxisDeclineReasons {
                genomic: Some(reason.clone()),
                coding: Some(reason.clone()),
                noncoding: Some(reason.clone()),
                protein: Some(reason),
                rna: None,
            },
        })
    }

    /// Project a compound [`AlleleVariant`] by recursively projecting each
    /// inner variant and combining the results.
    fn project_allele_inner(
        &self,
        allele: &AlleleVariant,
        original: &HgvsVariant,
        transcript_id: &str,
        protein_allowed: bool,
    ) -> Result<VariantProjection, FerroError> {
        // Empty allele: pass through with no coding/protein, but validate the
        // transcript ID — every other path through `project_variant_inner` errors
        // out for unknown transcripts (via `project_single_inner`), and this
        // branch must behave the same to avoid silently returning bogus
        // projections for typo'd or missing accessions.
        if allele.variants.is_empty() {
            // Honor the input's parent NG/NC (or assembly tag) when
            // resolving the gene_name from cdot, so an NG/NC-parented
            // allele on a multi-build cdot picks the correct build's
            // transcript record (issue #389).
            let build_hint = self.build_hint_for_variant(original);
            let gene_symbol = match build_hint {
                Some(b) => self
                    .projector
                    .mapper()
                    .cdot()
                    .get_transcript_on_build(transcript_id, b),
                None => self.projector.mapper().cdot().get_transcript(transcript_id),
            }
            .ok_or_else(|| FerroError::ReferenceNotFound {
                id: transcript_id.to_string(),
            })?
            .gene_name
            .clone();
            return Ok(VariantProjection {
                normalization_warnings: Vec::new(),
                axis_decline_reasons: AxisDeclineReasons::default(),
                // No inner variant to derive a genomic form from; report `None`
                // rather than wrapping the (possibly non-genomic) input allele
                // into `.genomic`. Consistent with `coding`/`protein`, which are
                // already `None` for the empty allele (#508 review).
                genomic: None,
                coding: None,
                // Empty allele: no inner member to derive an n. form from.
                noncoding: None,
                protein: None,
                rna: None,
                transcript_id: transcript_id.to_string(),
                gene_symbol,
                is_frameshift: false,
                is_intronic: false,
                is_utr: false,
                // Empty allele: no inner edit, so no initiation-codon effect.
                affects_init: false,
            });
        }

        // Recursively project each inner variant.
        let mut inner_projections = Vec::with_capacity(allele.variants.len());
        for inner in &allele.variants {
            let proj = self.project_variant_inner(inner, transcript_id)?;
            inner_projections.push(proj);
        }

        // `is_frameshift` and the whole-allele protein are computed together for
        // the cis case below (#1070): a cis compound's members compose on one
        // molecule, so the flag and the combined protein consequence are both
        // derived from the translated combined product.
        let is_intronic = inner_projections.iter().any(|p| p.is_intronic);
        let is_utr = inner_projections.iter().any(|p| p.is_utr);

        // gene_symbol from any projection that has one.
        let gene_symbol = inner_projections.iter().find_map(|p| p.gene_symbol.clone());

        // Build the coding allele from inner c./n. variants.
        let coding_variants: Option<Vec<HgvsVariant>> =
            inner_projections.iter().map(|p| p.coding.clone()).collect();
        let coding = coding_variants
            .map(|variants| HgvsVariant::Allele(AlleleVariant::new(variants, allele.phase)));

        // Build the n. (transcript-relative) allele the same all-or-nothing way:
        // only when EVERY member carries an n. form (mirrors the coding rule).
        // A member's n. form can itself be an allele, re-derived from one `c.`
        // edit (#1712); `fold_split_allele_members` settles where its edits go.
        let noncoding_variants: Option<Vec<HgvsVariant>> = inner_projections
            .iter()
            .map(|p| p.noncoding.clone())
            .collect();
        let (noncoding, split_member_decline) = match noncoding_variants
            .map(|variants| fold_split_allele_members(variants, allele.phase))
        {
            Some(Ok(variants)) => (
                Some(HgvsVariant::Allele(AlleleVariant::new(
                    variants,
                    allele.phase,
                ))),
                None,
            ),
            Some(Err(reason)) => (None, Some(reason)),
            None => (None, None),
        };

        // #1198: because the rule above is all-or-nothing, an absent allele `n.`
        // axis means at least one member's was absent — and that member may have
        // recorded why. Carry it up rather than letting the aggregate fall back
        // to the generic wording: the explanation already exists, and dropping it
        // here would reintroduce exactly the defect being fixed. The reason is
        // labelled as a member's, since it describes one member's coordinates and
        // not the whole allele. Several members may have declined; the first
        // recorded cause is reported, because one true cause is more use than
        // none and picking a "primary" among them would be invention.
        let noncoding_decline = if noncoding.is_none() {
            split_member_decline.or_else(|| {
                inner_projections
                    .iter()
                    .find_map(|p| p.axis_decline_reasons.noncoding.as_deref())
                    .map(|reason| format!("an allele member has no n. form: {reason}"))
            })
        } else {
            None
        };

        // A cis allele whose member disrupts the translation initiation codon
        // has an unknown whole-protein consequence: once initiation is uncertain
        // the downstream members are moot (a protein product whose start codon
        // is unknown cannot be described). Collapse to that member's init-unknown
        // form — `p.(Met1?)` on a canonical `ATG` start, `p.?` on a
        // non-AUG-initiation transcript — mirroring the single-variant path
        // (#771) and the corpus row `NM_024426.4:c.1_4delinsATGA` →
        // `c.[1C>A;4C>A]` → `p.?`. This also rescues the common case where a
        // downstream non-initiation member declines under the #625 non-`ATG`
        // guard, which would otherwise drop the all-or-nothing allele protein to
        // `None`. Cis only: trans members are independent alleles, left to the
        // all-or-nothing rule below.
        let cis_init_unknown = if allele.phase == AllelePhase::Cis {
            inner_projections
                .iter()
                .find(|p| p.affects_init)
                .and_then(|p| p.protein.clone())
        } else {
            None
        };
        // The "all-or-nothing" protein: build the protein allele only when EVERY
        // member carries a protein, combining in-cis adjacent substitutions into a
        // single delins (#855; delins.md: `p.[Arg76Ser;Cys77Trp]` is "not correct"
        // for adjacent residues; separated subs / non-sub members keep the
        // bracketed allele). Cis only — trans members are independent alleles.
        let build_all_or_nothing = || -> Option<HgvsVariant> {
            if !inner_projections.iter().all(|p| p.protein.is_some()) {
                return None;
            }
            let protein_variants: Vec<HgvsVariant> = inner_projections
                .iter()
                .filter_map(|p| p.protein.clone())
                .collect();
            if allele.phase == AllelePhase::Cis {
                combine_cis_substitution_proteins(&protein_variants).or_else(|| {
                    Some(HgvsVariant::Allele(AlleleVariant::new(
                        protein_variants,
                        allele.phase,
                    )))
                })
            } else {
                Some(HgvsVariant::Allele(AlleleVariant::new(
                    protein_variants,
                    allele.phase,
                )))
            }
        };
        // The #855 in-cis frameshift collapse: a genuine frameshift makes the
        // combined product uncertain (no spec form for "sense change + frameshift"
        // in one allele) → `p.?` (uncertain.md), reusing a member protein's
        // accession/gene_symbol. Falls back to all-or-nothing when no member
        // carries a protein.
        let build_cis_frameshift_unknown = || -> Option<HgvsVariant> {
            inner_projections
                .iter()
                .find_map(|p| p.protein.as_ref())
                .map(build_cis_whole_protein_unknown)
                .or_else(build_all_or_nothing)
        };

        let (is_frameshift, protein) = if allele.phase != AllelePhase::Cis {
            // trans / unknown phase: members are independent products — OR the
            // per-member flags, and use the all-or-nothing protein (the #855
            // collapse and combined-cis path are cis-only).
            (
                inner_projections.iter().any(|p| p.is_frameshift),
                build_all_or_nothing(),
            )
        } else {
            self.project_cis_flag_and_protein(
                original,
                transcript_id,
                &inner_projections,
                cis_init_unknown,
                &build_all_or_nothing,
                &build_cis_frameshift_unknown,
                protein_allowed,
            )?
        };

        // Derive `.genomic` from the inner projections, not the raw `original`:
        // for a c./n./r. allele `original` is a non-genomic allele, and a
        // bare-NM_ inner projection has no genomic form at all. Mirror the
        // protein rule — build a g. allele only when EVERY member carries a
        // genomic form; otherwise report `None` so a genome-less projection
        // honestly says so rather than stuffing a transcript-coordinate allele
        // into `.genomic` (#508 review).
        let all_have_genomic = inner_projections.iter().all(|p| p.genomic.is_some());
        let genomic = if all_have_genomic {
            let mut genomic_variants: Vec<HgvsVariant> = inner_projections
                .iter()
                .filter_map(|p| p.genomic.clone())
                .collect();
            // #894: re-canonicalize cis members into ascending genomic order, so the
            // user-facing `project_variant().genomic` matches the raw `project_to_genomic`
            // pivot (which sorts at :1365). A minus-strand transcript projects members in
            // descending genomic order; cis alleles must be listed genomic-ascending
            // (alleles.md:118). Trans alleles encode haplotype assignment by member order
            // and must NOT reorder — same cis-only guard as the raw path.
            if allele.phase == AllelePhase::Cis {
                sort_genomic_allele_members(&mut genomic_variants);
            }
            Some(HgvsVariant::Allele(AlleleVariant::new(
                genomic_variants,
                allele.phase,
            )))
        } else {
            None
        };

        // The genomic half of the #1198 rule applied to `.noncoding` above: the
        // all-or-nothing build means an absent allele `g.` axis is always some
        // member's absence, and that member may have recorded why. Carry it up
        // rather than reporting an unexplained `None` — the explanation already
        // exists, and dropping it here is the same defect #1198 fixed one axis
        // over. This matters most for the mixed allele #1264 introduces, where
        // one member straddles a splice junction and the others are ordinary:
        // the junction reason is the only answer anyone has for the drop.
        let genomic_decline = if genomic.is_none() {
            inner_projections
                .iter()
                .find_map(|p| p.axis_decline_reasons.genomic.as_deref())
                .map(|reason| format!("an allele member has no g. form: {reason}"))
        } else {
            None
        };

        // Predicted RNA allele (#693): predict from the assembled coding allele
        // — `predict_rna` handles the `Allele` shape directly, emitting one
        // outer predicted wrapper `r.([a;b])` (recommendations/RNA/alleles.md).
        // Re-frame under the input's parent so it matches the input framing.
        // Build-scope the transcript fetch by the input's NC/NG build (#843):
        // for a bare `g.` allele the member NC accession is build-bearing but
        // unparented, so a raw `cached_get_transcript_for_variant(original, …)`
        // would read the primary (GRCh38) transcript even for a GRCh37 input,
        // yielding a wrong-build `r.`. `predict_rna_transcript` stamps the
        // build-bearing accession as `genomic_context` first, mirroring the
        // single genome-pivot path's `cache_variant`.
        let rna = coding.as_ref().and_then(|coding_allele| {
            self.predict_rna_transcript(original, transcript_id)
                .ok()
                .and_then(|tx| crate::project::rna::predict_rna(coding_allele, &tx))
        });
        let rna = Self::reframe_rna_from_input(rna, original);

        Ok(VariantProjection {
            normalization_warnings: Vec::new(),
            axis_decline_reasons: AxisDeclineReasons {
                noncoding: noncoding_decline,
                genomic: genomic_decline,
                protein: if protein.is_none() {
                    inner_projections
                        .iter()
                        .find_map(|projection| projection.axis_decline_reasons.protein.clone())
                } else {
                    None
                },
                ..Default::default()
            },
            genomic,
            coding,
            noncoding,
            protein,
            rna,
            transcript_id: transcript_id.to_string(),
            gene_symbol,
            is_frameshift,
            is_intronic,
            is_utr,
            // Aggregate: true when any member's edit reaches the initiation codon.
            affects_init: inner_projections.iter().any(|p| p.affects_init),
        })
    }

    /// Decide `(is_frameshift, protein)` for a **cis** compound allele (#1070).
    ///
    /// A cis compound's members lie on one molecule, so their frame shifts
    /// compose and can cancel before the stop. The flag and the whole-allele
    /// protein are therefore both derived from the translated combined product
    /// rather than a per-member OR. Members are classified
    /// ([`classify_cis_member`]); the combined product is translated
    /// ([`try_project_cis_combined`]) when every member is trustworthy **and**
    /// either the members net a frameshift, or they net in frame with at least one
    /// individually-frameshifting member — a trustworthy net-in-frame allele with
    /// no such member stays on the per-residue paths below. The result is either a
    /// bounded in-frame delins or — when the composed members net a genuine
    /// frameshift — the `p.(Xxx{N}Yyyfs Ter{K})` that same product implies
    /// (#1588), whose flag is read off the built consequence rather than off the
    /// arm, since that builder also emits nonsense and extension forms. That
    /// second case used to collapse to `p.?` (#855) purely because the allele had
    /// more than one member, even though the sequence determined the answer.
    /// Everything else keeps today's behavior:
    /// - an untrustworthy (`Opaque`) member, or a combined build the guards
    ///   decline, → `p.?` when the transcript is coding with a complete CDS start
    ///   — the honest whole-protein-unknown (#855). The one
    ///   exception: when every `Opaque` member carries its own protein (one in
    ///   the codon the classifier treats as the terminal stop, say) and no member is flagged a frameshift, the
    ///   all-or-nothing form is kept, since every member's consequence is known;
    /// - an initiation-codon member → `p.(Met1?)`/`p.?` (#771), which wins first;
    /// - a plain in-frame allele → the all-or-nothing / combined-substitution form.
    #[allow(clippy::too_many_arguments)]
    fn project_cis_flag_and_protein(
        &self,
        original: &HgvsVariant,
        transcript_id: &str,
        inner_projections: &[VariantProjection],
        cis_init_unknown: Option<HgvsVariant>,
        build_all_or_nothing: &dyn Fn() -> Option<HgvsVariant>,
        build_cis_frameshift_unknown: &dyn Fn() -> Option<HgvsVariant>,
        protein_allowed: bool,
    ) -> Result<(bool, Option<HgvsVariant>), FerroError> {
        // Fetch the transcript + reference translation used for classification
        // and the combined build. If unavailable, fall back to the per-member OR
        // flag and the existing protein branches (today's behavior). This OUTER
        // fetch-failure can only use `any()` — the net%3 base flag needs the
        // bundle that just failed to load.
        //
        // Key the caches on a build-aware carrier (mirroring
        // `predict_rna_transcript`), NOT the raw `original` allele: a bare `g.`
        // allele is unparented, so keying on it would insert a parentless
        // `(id, None)` transcript-cache entry and read the primary build (#843).
        // Stamping the input's build context reuses the build-scoped key each
        // member's genome pivot already created.
        let build_hint = self.transcript_axis_build(original).or_else(|| {
            // Only placed inputs may inherit the members' genome-pivot build.
            // Bare transcripts keep primary-build metadata, even with --assembly.
            let placed = original.coordinate_axis()
                == Some(crate::hgvs::variant::CoordinateAxis::Genomic)
                || original
                    .accession()
                    .is_some_and(|a| a.genomic_context.is_some());
            if placed {
                inner_projections
                    .iter()
                    .filter_map(|p| p.genomic.as_ref())
                    .find_map(|g| self.infer_input_build(g))
            } else {
                None
            }
        });
        let cache_variant = self.transcript_cache_carrier(original, transcript_id, build_hint);
        let fetched = self
            .cached_get_transcript_for_variant(&cache_variant, transcript_id)
            .and_then(|tx| {
                Self::require_transcript_on_build(build_hint, &tx, transcript_id, "translate cis")?;
                self.cached_ref_translation(&cache_variant, transcript_id, &tx)
                    .map(|bundle| (tx, bundle))
            });
        let (tx, bundle) = match fetched {
            Ok(pair) => pair,
            Err(_) => {
                let fs = inner_projections.iter().any(|p| p.is_frameshift);
                if !protein_allowed {
                    return Ok((fs, None));
                }
                let protein = if let Some(init) = cis_init_unknown {
                    Some(init)
                } else if fs {
                    build_cis_frameshift_unknown()
                } else {
                    build_all_or_nothing()
                };
                return Ok((fs, protein));
            }
        };

        // The whole-protein unknown for this allele. When no member carries a
        // protein there is no member accession to stamp on the `p.?`, so name
        // the transcript's protein the way the single-variant path does (LRG
        // protein, else the cdot/reference protein id, else the transcript
        // id). The version gate mirrors that path too: a silently
        // version-substituted transcript predicts no protein.
        let cdot_tx = match self.cdot_tx_with_build_hint_and_key(transcript_id, build_hint) {
            Ok((key, metadata)) => {
                // Input-derived leaves may defer preflight metadata checks, but
                // a successful optional cis fetch makes this raw key authoritative.
                Self::validate_par_y_transcript_identity(key)?;
                Some(metadata)
            }
            Err(_) => None,
        };
        let frameshift_unknown = || -> Option<HgvsVariant> {
            // Match the selected single-member view and cdot-first precedence.
            let is_coding = cdot_tx.map_or(tx.cds_start.is_some() && tx.cds_end.is_some(), |t| {
                t.cds_start.is_some()
            });
            let incomplete = cdot_tx.map_or(tx.cds_start_incomplete, |t| t.cds_start_incomplete);
            if !is_coding || incomplete {
                return None;
            }
            build_cis_frameshift_unknown().or_else(|| {
                if !self.version_exact_on_build(transcript_id, build_hint) {
                    return None;
                }
                let prot_acc = if let Some(accession) = lrg_protein_accession(transcript_id)
                    .or_else(|| cdot_tx.and_then(|t| t.protein.clone()))
                {
                    accession
                } else {
                    // Protein metadata requires a positively identified build;
                    // Unknown-build bases are allowed above, but cannot name it.
                    let provider_tx = if let Some(build) = build_hint {
                        (tx.genome_build.to_string() == build).then_some(&tx)?
                    } else {
                        &tx
                    };
                    provider_tx
                        .protein_id
                        .clone()
                        .unwrap_or_else(|| transcript_id.to_string())
                };
                Some(build_whole_protein_unknown(&prot_acc, &tx))
            })
        };
        let ref_cds_len = bundle.ref_cds.len() as i64;
        let classes: Vec<CisMemberClass> = inner_projections
            .iter()
            .map(|p| classify_cis_member(p, ref_cds_len))
            .collect();
        let has_opaque = classes.iter().any(|c| matches!(c, CisMemberClass::Opaque));
        let any_simple_fs = classes
            .iter()
            .any(|c| matches!(c, CisMemberClass::SimpleExonic { is_fs: true, .. }));
        // CDS-frame net over members (SimpleExonic → its indel length,
        // ProteinIrrelevant → 0); indeterminate when any member is Opaque.
        let cds_frame_net: Option<i64> = if has_opaque {
            None
        } else {
            Some(
                classes
                    .iter()
                    .map(|c| match c {
                        CisMemberClass::SimpleExonic { indel_len, .. } => *indel_len,
                        _ => 0,
                    })
                    .sum(),
            )
        };
        // Base flag: net%3 when determinate, else the conservative per-member OR.
        let base_flag = match cds_frame_net {
            Some(n) => n != 0 && n % 3 != 0,
            None => inner_projections.iter().any(|p| p.is_frameshift),
        };

        // Identity refusal is not missing metadata: none of the combined
        // builders may resurrect a protein under the transcript-ID fallback.
        if !protein_allowed {
            return Ok((base_flag, None));
        }
        // As in member prediction: bases read from another version of the
        // transcript must not be described under the requested one, so no
        // combined protein is built from them. That covers a record that names
        // another version and a selected build whose alignment is another
        // version (its bases are synthesized under the requested identifier).
        if record_is_another_version(&tx.id, transcript_id)
            || !self.version_exact_on_build(transcript_id, build_hint)
        {
            log::trace!("cis p. withheld: {transcript_id} was read from {}", tx.id);
            return Ok((base_flag, None));
        }
        // Initiation-codon member wins the protein (#771); the flag stays base.
        if let Some(init) = cis_init_unknown {
            return Ok((base_flag, Some(init)));
        }

        // Combined-translation gate. Every member must be trustworthy (no
        // Opaque), which is also what makes `cds_frame_net` determinate. Two
        // arms reach the combined build:
        //
        // - **net in-frame** (#1070), and ≥1 member individually frameshifts:
        //   the members' shifts cancel, so the allele can become a bounded
        //   in-frame delins. The individually-frameshifting requirement keeps
        //   pure-substitution and length-preserving alleles on the per-residue
        //   paths below, which already render those correctly.
        // - **net frameshift** (#1588): the members compose to a genuine
        //   frameshift, whose consequence is computable from the same combined
        //   product — `p.(Xxx{N}Yyyfs Ter{K})`, byte-identical to what a
        //   single-member spelling of the same sequence change yields. Ferro
        //   used to answer `p.?` here purely because the allele had more than
        //   one member; see the note on the `base_flag` fallback below for what
        //   still legitimately collapses.
        //
        //   What decides it is the evidence, not a clause. The equivalence is
        //   asserted at the builder seam, by
        //   `cis_combined_frameshift_arm_matches_the_single_member_builder` and
        //   `cis_combined_frameshift_stopping_in_the_3utr_matches_the_single_member_builder`
        //   (`protein::indel`), which run `try_project_cis_combined` and
        //   `predict_indel_protein` over the same product and compare byte for
        //   byte. Note the projector-level test cannot carry that claim:
        //   normalization re-partitions any equivalent single delins back into
        //   the same members, so both of its sides take one code path (measured;
        //   see that test's own doc). Over the committed multi-member cis
        //   fixture, 62 rows
        //   move off `p.?` onto a concrete consequence — 59 onto a `p.(…fs…)`
        //   and 3 onto the nonsense substitution the immediate-stop rule
        //   requires instead of an illegal `fsTer1` (those same 3 are the only
        //   rows whose `is_frameshift` moves, true → false, agreeing with their
        //   single-member spelling). A strictly more informative answer for the
        //   same sequence, in every case.
        //
        //   `protein/frameshift.md:24` is supporting context, not the deciding
        //   authority: it is lowercase prose, not an RFC 2119 requirement (see
        //   `docs/READING_THE_SPEC.md`, "Almost nothing in the recommendations is normative").
        //   It reads "the (predicted) amino acid changes of additional variants
        //   on the same allele (in cis) downstream of the frameshift are not
        //   described unless they change the amino acid sequence or length of
        //   the shifted reading frame" — so the spec at least contemplates this
        //   shape, a frameshift with further cis members, and describes *one*
        //   shifted product with downstream members folded in only where they
        //   move it. Translating the combined CDS is what implements that: a
        //   downstream member that does not alter the shifted product cannot
        //   alter the description, and one that does is already in the product.
        //
        // `any_simple_fs` is deliberately NOT conjoined onto the net-frameshift
        // arm, and the reason is not the tempting one. A net%3≠0 does require a
        // member whose `indel_len % 3 != 0`, but `any_simple_fs` does not test
        // that: `is_fs` is the member's own `proj.is_frameshift`, i.e. its
        // *protein consequence* flag via `frameshift_flag_from_consequence`, which
        // is `false` for a member whose shifted frame stops immediately (on
        // `NM_FSSTOP.1`, `c.4del` yields `p.(Val2Ter)` — `is_fs == false` with
        // `indel_len == -1`). So conjoining it here would silently drop exactly
        // the population this arm exists to describe. Do not "tidy" this to
        // `net_frameshift && any_simple_fs`.
        let net_in_frame = matches!(cds_frame_net, Some(n) if n % 3 == 0);
        let net_frameshift = matches!(cds_frame_net, Some(n) if n % 3 != 0);
        if !has_opaque && (net_frameshift || (net_in_frame && any_simple_fs)) {
            let members: Vec<(i64, i64, &NaEdit)> = classes
                .iter()
                .filter_map(|c| match c {
                    CisMemberClass::SimpleExonic { lo, hi, edit, .. } => Some((*lo, *hi, *edit)),
                    _ => None,
                })
                .collect();
            let prot_acc = cis_member_protein_accession(inner_projections, transcript_id);
            match try_project_cis_combined(&tx, &bundle, &members, &prot_acc) {
                // Read the flag off the built consequence, exactly as the
                // single-member path does (`frameshift_flag_from_consequence`),
                // rather than off which arm we landed in. `build_frameshift_variant`
                // does not always yield a frameshift form: an immediate stop in the
                // shifted frame is the nonsense substitution `p.(<aa><pos>Ter)`
                // (`fsTer1` is illegal, frameshift.md:22) and a divergence at or past
                // the reference terminator is a C-terminal extension. Hardcoding
                // `true` here would make `is_frameshift` disagree with the
                // single-member spelling of the same sequence change — reintroducing
                // on the flag the member-arity dependence #1588 removes from the
                // protein string.
                Ok(CisCombined::InFrame(pv)) | Ok(CisCombined::Frameshift(pv)) => {
                    let flag = protein_consequence_is_frameshift(&pv);
                    return Ok((flag, Some(*pv)));
                }
                // Expected degradation (overlap / unreadable CDS): bundle IS in
                // hand, so use the net%3 base flag (NOT `any()`), decoupling the
                // flag from protein-buildability, and collapse the protein to
                // `p.?`. Mirrors the single-variant path's selective swallow
                // (`project_single_inner` NaEdit arms) — an unexpected error
                // propagates rather than being masked as a `p.?` projection.
                Err(FerroError::UnsupportedProjection { .. })
                | Err(FerroError::ProteinSequenceUnavailable { .. }) => {
                    return Ok((base_flag, frameshift_unknown()));
                }
                Err(other) => return Err(other),
            }
        }

        // Same-codon in-cis substitutions (#1076): when the allele is entirely
        // single-base substitutions and two members share a codon, translate the
        // combined codon once rather than predicting each member against the
        // reference codon (which yields the spec-forbidden per-member
        // `p.[(Asp2His);(Asp2Glu)]`). Gated to the shared-codon case so the
        // established adjacent-/separated-residue behavior (`build_all_or_nothing`
        // → `combine_cis_substitution_proteins`) is untouched; that path already
        // renders those correctly. Codon-level, so it also covers a codon split
        // across an intron, where DNA-level coalescing cannot reach.
        if !base_flag {
            if let Some(subs) = cis_substitution_members(&classes) {
                let shares_codon = {
                    let mut codons: Vec<i64> = subs.iter().map(|(pos, _)| (pos - 1) / 3).collect();
                    codons.sort_unstable();
                    codons.windows(2).any(|w| w[0] == w[1])
                };
                if shares_codon {
                    let prot_acc = cis_member_protein_accession(inner_projections, transcript_id);
                    if let Some(pv) = combine_cis_substitutions_by_codon(&tx, &subs, &prot_acc) {
                        return Ok((false, Some(pv)));
                    }
                }
            }
        }

        // Decomposed-delins in-cis members (#1079): a `delins` that
        // normalization split into a cis allele of sub-edits (e.g.
        // `c.415_419delinsATATG` → `c.[415T>A;417_419inv]`) must still be
        // described as ONE protein consequence over the residues its *combined*
        // product changes. Predicting each member against the reference codon
        // emits the spec-forbidden bracketed protein allele
        // (substitution.md: `p.[Arg76Ser;Cys77Trp]` "is not correct") and can
        // name the wrong amino acid — the "conflicting and incorrect
        // predictions" delins.md's coalescing rule exists to prevent. Runs
        // itself: the #1076 codon path above is the special case where every
        // member is a single-base substitution sharing a codon.
        //
        // Declines (keeping the existing bracket) when the changed residues are
        // separated by an unchanged residue — those are described individually
        // (delins.md, #855) — or when the combined product changes length, which
        // `try_project_cis_combined` above already describes.
        if !base_flag && !has_opaque {
            let members: Vec<(i64, i64, &NaEdit)> = classes
                .iter()
                .filter_map(|c| match c {
                    CisMemberClass::SimpleExonic { lo, hi, edit, .. } => Some((*lo, *hi, *edit)),
                    _ => None,
                })
                .collect();
            if members.len() > 1 {
                let prot_acc = cis_member_protein_accession(inner_projections, transcript_id);
                match combine_cis_members_by_residue(&tx, &bundle, &members, &prot_acc) {
                    CisResidueRendering::Rendered(pv) => return Ok((false, Some(*pv))),
                    // The combination moves the terminator: a premature stop or a
                    // stop-loss. Build it, exactly as the net-frameshift arm above
                    // builds its product, rather than falling through to the
                    // per-member bracket.
                    //
                    // Falling through is what produced `p.[(Val2Ter);(Lys3=)]` on
                    // `NM_FSSTOP.1:c.[4_5delinsTA;9A>G]`: the members are
                    // individually a nonsense substitution and a silent change, so
                    // each per-member prediction is correct **about the reference**
                    // and the bracket of them describes a protein that is not
                    // translated — `Lys3` lies past a terminator the pair itself
                    // introduces. `frameshift.md:22` forbids `fsTer1` and requires
                    // the nonsense substitution `p.(Val2Ter)`, which is what
                    // `try_project_cis_combined` builds from the combined product.
                    //
                    // This arm is reached only where the earlier one is not: it
                    // needs `net_in_frame` and no member carrying its own
                    // frameshift consequence, which is precisely the pair above
                    // (net 0, and each member's `is_frameshift` false).
                    CisResidueRendering::TerminatorMoved => {
                        match try_project_cis_combined(&tx, &bundle, &members, &prot_acc) {
                            Ok(CisCombined::InFrame(pv)) | Ok(CisCombined::Frameshift(pv)) => {
                                // Read off the built consequence, as the arm above
                                // does — an immediate stop is a nonsense
                                // substitution and not a frameshift.
                                let flag = protein_consequence_is_frameshift(&pv);
                                return Ok((flag, Some(*pv)));
                            }
                            Err(FerroError::UnsupportedProjection { .. })
                            | Err(FerroError::ProteinSequenceUnavailable { .. }) => {
                                return Ok((base_flag, frameshift_unknown()));
                            }
                            Err(other) => return Err(other),
                        }
                    }
                    CisResidueRendering::Declined => {}
                }
            }
        }

        // No combined path. Three cases arrive here for different reasons, so
        // read them separately:
        //
        // - `base_flag == true` now implies an `Opaque` member. With no Opaque
        //   member `cds_frame_net` is `Some(n)`, and a `true` flag means
        //   `n % 3 != 0`, which the gate above admits and always returns from. So
        //   the CDS-frame net is indeterminate and no combined CDS can be spliced:
        //   nothing establishes *where* the frame breaks, and `p.?` (#855) is the
        //   honest answer.
        // - `base_flag == false` is reached constantly with NO Opaque member —
        //   `cds_frame_net == Some(0)`, or net-in-frame with no individually
        //   frameshifting member, or the residue/codon paths above declining — and
        //   uses the all-or-nothing / combined-subs form, except for the next case.
        // - An `Opaque` member with no protein of its own (an exon-boundary
        //   deletion such as `c.9_10+3del`, or a CDS→3'UTR span such as
        //   `c.16_*1del`) also takes `p.?`, whatever the flag says. Its effect
        //   on the product is unknown, and the all-or-nothing form would drop
        //   the allele's protein altogether, because that member has none. This
        //   used to depend on the member's own length: before #2317 a wrong
        //   offset-dropping length happened to read most such members as
        //   frameshifts, so `c.[4_6del;9_10+3del]` was `p.?` while
        //   `c.[4_6del;8_10+3del]` had no protein. An `Opaque` member that does
        //   carry its own protein (one in the codon the classifier treats as the
        //   terminal stop) keeps the all-or-nothing form.
        let opaque_without_protein = classes
            .iter()
            .zip(inner_projections)
            .any(|(c, p)| matches!(c, CisMemberClass::Opaque) && p.protein.is_none());
        if base_flag || opaque_without_protein {
            Ok((base_flag, frameshift_unknown()))
        } else {
            Ok((false, build_all_or_nothing()))
        }
    }

    /// Project a single (non-allele) variant, assuming it has already been
    /// normalized.
    ///
    /// Accepts g./c./n./r. inputs. Non-genomic inputs are first
    /// projected back to their parent NG/NC reference via
    /// [`Self::project_to_genomic`], then re-enter the g.-anchored
    /// projection path. The parent reference must be present in the
    /// input's `Accession.genomic_context` (per #327); inputs without
    /// it surface a clear "no parent reference" diagnostic.
    ///
    /// **Transcript-id constraint.** For c./n./r. inputs the caller's
    /// `transcript_id` must equal the input's own
    /// `accession.transcript_accession()`. Mixing the two (e.g. passing
    /// `c.4C>A` on NM_FOO.1 but requesting projection against NM_BAR.1)
    /// is rejected with a clear error rather than silently projecting
    /// through one transcript's exons then re-projecting through
    /// another's. For g. inputs there is no such input-transcript, so
    /// the caller's `transcript_id` is the only target.
    ///
    /// **3'-shift asymmetry note (re #334).** This routine receives a
    /// pre-normalized variant. The c./n./r. normalizer respects the
    /// HGVS exon-junction exception (does not shift across exons),
    /// while the g. normalizer does not. Consequently, the same
    /// biological variant fed as c. vs. g. near an exon junction can
    /// project to different `(g., c., p.)` tuples. This is intentional:
    /// the input axis carries the spec-correct semantic for *that*
    /// axis. Callers who want g.-axis semantics should pass the g.
    /// variant. The c.-input projection preserves the c.-axis canonical
    /// form by construction.
    /// (#328)
    /// Predict the protein consequence of a coding variant from its 1-based
    /// CDS position(s) and edit. Shared by the genome-pivot path
    /// (`project_single_inner`) and the direct bare-NM_ path
    /// (`project_coding_direct`) so both compute protein identically.
    ///
    /// Returns `Ok(None)` when no protein consequence applies — most intronic
    /// edits, UTR, a non-coding transcript, or an edit shape with no
    /// in-frame/frameshift prediction. The intronic carve-out: a deletion whose
    /// endpoints are both intronic and bracket one or more complete coding exons
    /// (`whole_exon_deletion_span` returns `Some`) *is* predicted — it routes
    /// through the indel predictor on its clamped exonic CDS span (#498) — so
    /// only non-whole-exon intronic edits return `None`. `Err` is reserved for
    /// genuine failures (unknown reference, etc.), never for "no consequence"
    /// (mirrors the existing contract).
    ///
    /// `cds_start`/`cds_end` are 1-based CDS positions; `cache_variant` keys
    /// the per-(transcript, parent) sequence and ref-translation caches.
    /// `build_hint` is the selected build; a known mismatch withholds only protein.
    #[allow(clippy::too_many_arguments)]
    fn predict_protein_consequence(
        &self,
        transcript_id: &str,
        cdot_protein: Option<String>,
        is_coding: bool,
        is_intronic: bool,
        is_utr: bool,
        c_edit: &NaEdit,
        cds_start: &CdsPos,
        cds_end: &CdsPos,
        cache_variant: &HgvsVariant,
        build_hint: Option<&'static str>,
        protein_allowed: bool,
    ) -> Result<Option<HgvsVariant>, FerroError> {
        if !protein_allowed {
            return Ok(None);
        }
        // An edit whose span reaches the translation initiation codon (CDS
        // 1–3) has an unpredictable protein consequence, reported as
        // `p.(Met1?)` on a canonical-`ATG`-initiation transcript, or as `p.?`
        // on a non-AUG-initiation transcript where residue 1 is not `Met`
        // (#771; see the start-codon split at the `affects_init` branch below)
        // (HGVS recommendations/protein/{substitution.md:51,
        // deletion.md:62}; #512). This holds even when the edit's 5' end lies
        // in the 5'UTR (CDS base ≤ 0) — e.g. a boundary-spanning insertion or
        // duplication like `c.-1_2dup` — so the coarse `is_utr` gate must not
        // drop it to "no protein predicted" (#504). Intronic offsets never
        // reach the initiation codon, so an offset disqualifies the edit here.
        let affects_init = edit_reaches_initiation_codon(c_edit, cds_start, cds_end, is_intronic);
        // A deletion that removes one or more complete coding exons (both
        // endpoints intronic, bracketing the exon) has a predictable protein
        // consequence (HGVS protein/deletion.md "one or more exons"; #498).
        // Clamp it to the exonic CDS bases removed; if that yields a span, let
        // it through the intronic gate so the indel predictor runs on it below.
        let whole_exon = whole_exon_deletion_span(c_edit, cds_start, cds_end);
        // A deletion spanning the CDS→3'UTR boundary disrupts the termination
        // codon (stop-loss) and yields a C-terminal extension — the 3'-side
        // mirror of `affects_init`. Without this carve-out the coarse `is_utr`
        // gate (set because the 3' end is a `*N` position) would drop it to "no
        // protein predicted" before the extension predictor runs (#857).
        let affects_term = edit_spans_cds_into_3utr(cds_start, cds_end, is_intronic);
        if (is_intronic && whole_exon.is_none())
            || !is_coding
            || (is_utr && !affects_init && !affects_term)
        {
            return Ok(None);
        }
        // Resolve the protein accession: the authoritative cdot/reference value
        // if present, else the transcript id itself as the `p.` accession (the
        // HGVS p. grammar requires a sequence identifier; see #310).
        //
        // We deliberately do NOT infer `NP_*`/`XP_*` from `NM_*`/`XM_*` by
        // preserving the number: RefSeq does not guarantee the NM and NP
        // numbers match (e.g. `NM_000077.4` ↔ `NP_000068.1`), so that inference
        // is frequently wrong and would attach a real, translated prediction to
        // a non-existent protein accession (#808). Falling back to the
        // transcript id keeps the output honest — the identifier names the
        // transcript whose CDS we actually translated — and still satisfies the
        // grammar.
        // #860: when the input names an LRG transcript (LRG_<n>t<k>), echo its
        // LRG protein namespace (LRG_<n>p<k>) rather than the resolved NP_ — both
        // are spec-valid public references (general.md L16), and preserving the
        // input's namespace matches the reference the caller used. Non-LRG inputs
        // return None here and keep the cdot NP_ (or the honest transcript-id
        // fallback, #310/#808) — byte-identical to the prior behavior.
        let prot_acc = lrg_protein_accession(transcript_id)
            .or(cdot_protein)
            .unwrap_or_else(|| transcript_id.to_string());
        // Issue #505: protein prediction below reads this transcript's CDS
        // bases directly and translates them. If the reference only carries a
        // *different* version of the transcript (a silent version-strip
        // substitution), those bases may pair with a different CDS/exon
        // structure, so the prediction would be wrong yet attributed to the
        // requested version. Decline to predict rather than emit a wrong
        // protein — this gates *all* downstream prediction, including the
        // initiation-codon short-circuit below, whose CDS positions are
        // likewise mapped against the requested-version transcript. The
        // predicate still permits exact-version cdot-genome synthesis — it
        // rejects only cross-version substitution.
        if !self.version_exact_on_build(transcript_id, build_hint) {
            return Ok(None);
        }
        // Issue #625: CDS-start sanity. Every protein prediction below trusts
        // that `Transcript.cds_start` points at the first base of the
        // initiation codon and translates the CDS bases directly from there.
        // When the cdot CDS annotation is inconsistent with the transcript
        // FASTA — cds_start lands mid-frame, not on an `ATG` (e.g.
        // NM_000425.3 cds_start→"AGG", NM_152263.2 cds_start→"GAT") — that
        // assumption is false: translation reads the wrong frame and would
        // fabricate a garbage consequence (premature internal stop, Xaa,
        // wrong anchor). Decline to predict rather than emit a bogus protein.
        //
        // The discriminator is the START codon only. Selenoproteins (e.g.
        // SELENON / NM_020451.2) legitimately carry an in-frame internal `TGA`
        // recoded as selenocysteine yet begin with `ATG`; keying on internal
        // stops would wrongly decline them, so we never inspect them here.
        //
        // This is a deliberate over-approximation: a few RefSeq transcripts use
        // experimentally-supported non-AUG initiation (CUG/GUG with a
        // `transl_except`), whose CDS is consistent yet non-`ATG`; we decline
        // those too (for non-initiation edits) rather than risk wrong-frame
        // translation of the common inconsistent-annotation case. An
        // initiation-codon-affecting edit is the exception — it reports an
        // unknown form (`p.?`) without translating, so it is handled below
        // before this decline (#771).
        //
        // A failure to read the CDS (missing sequence, degenerate coords) is
        // left to the per-edit paths below, which already treat
        // `ProteinSequenceUnavailable` as a non-fatal "no protein" — so we
        // only act on a CDS we could read whose start is not `ATG`. Read just
        // the start codon (not the whole 1–10 kbp CDS) since that is all the
        // guard inspects.
        let tx_for_cds_check = self
            .cached_get_transcript_for_variant_unchecked_identity(cache_variant, transcript_id)?;
        if let Err(error) = Self::require_transcript_on_build(
            build_hint,
            &tx_for_cds_check,
            transcript_id,
            "predict p.",
        ) {
            log::trace!("predicted p. withheld: {error}");
            return Ok(None);
        }
        // The provider's exact-version probe can answer from the primary build
        // while the selected build's record is another version of the
        // transcript: its bases must not be reported under the requested one.
        if record_is_another_version(&tx_for_cds_check.id, transcript_id) {
            log::trace!(
                "predicted p. withheld: {transcript_id} was read from {}",
                tx_for_cds_check.id
            );
            return Ok(None);
        }
        Self::validate_par_y_transcript_identity(&tx_for_cds_check.id)?;
        // Read the start codon once; it drives two independent decisions below,
        // with deliberately *different* defaults when the CDS is unreadable
        // (missing sequence / degenerate coords): the strict ATG form-choice
        // defaults conservative (`false` → `p.?`), the downstream decline gate
        // defaults permissive (`true` → translate). Each default is documented at
        // its assignment.
        let start_codon = read_cds_start_codon(&tx_for_cds_check);
        // Strict `ATG`: drives the initiation-codon-unknown form choice (#771) —
        // an init-codon edit yields `p.(Met1?)` on an `ATG` start, `p.?` on a
        // non-AUG start (residue 1 is not `Met`). A CUG-start init-codon variant
        // must stay `p.?`, so the form choice keeps the strict `ATG` test.
        // Unreadable start ⇒ default `false`: no `ATG` was observed, so emitting
        // `p.(Met1?)` would assert a `Met1` start that was never seen. Fall to the
        // conservative whole-protein-unknown `p.?` instead.
        let start_is_atg = start_codon
            .as_deref()
            .map(cds_has_valid_start)
            .unwrap_or(false);
        // Recognized initiator (`ATG` or a near-cognate `CTG`/`GTG`/`TTG`): drives
        // the #625 decline gate for a *downstream* edit. A near-cognate start
        // translates in the correct frame with the initiator `Met` installed, so
        // a downstream variant on a legitimate non-AUG-initiation transcript (e.g.
        // WT1 `NM_024426.4`) is translated rather than declined (#780). Genuine
        // off-the-start drift (neither `ATG` nor near-cognate) still declines.
        let start_is_recognized_initiator = start_codon
            .as_deref()
            .map(cds_has_recognized_start)
            .unwrap_or(true);
        // An initiation-codon-affecting edit short-circuits to an unknown-protein
        // form here, before edit-type dispatch, so boundary-spanning edits whose
        // 5' end is in the 5'UTR (which the per-edit paths reject via their
        // `cds base > 0` guards) are still reported. The in-CDS start-codon cases
        // (e.g. `c.1A>G`) also funnel through here; the per-edit paths keep their
        // own `affects_initiation_codon` guard as defense in depth for direct
        // callers (#504, #512). The consequence is reported WITHOUT translating,
        // so the non-ATG #625 frame concern does not apply: a canonical ATG start
        // gives `p.(Met1?)`; a non-AUG-initiation transcript (#625) gives the
        // plain whole-protein unknown `p.?` (residue 1 is not `Met`, so the
        // `Met1?` form would be wrong) — #771.
        if affects_init {
            let tx_for_codon =
                self.cached_get_transcript_for_variant(cache_variant, transcript_id)?;
            let prot = if start_is_atg {
                build_initiator_unknown(&prot_acc, &tx_for_codon)
            } else {
                build_whole_protein_unknown(&prot_acc, &tx_for_codon)
            };
            return Ok(Some(prot));
        }
        // Issue #625 (non-initiation edits only — initiation-codon edits already
        // returned an unknown form above). Decline to translate when the CDS does
        // not begin with a recognized initiator (`ATG` or a near-cognate
        // `CTG`/`GTG`/`TTG`): a start codon outside that set means `cds_start` is
        // likely inconsistent with the FASTA (off-the-start drift), so translation
        // would read the wrong frame and fabricate a bogus consequence. A
        // legitimate non-AUG-initiation transcript (CUG/GUG) keeps a correct frame
        // with the initiator `Met` installed, so its downstream variants now
        // translate (#780) — only genuine drift is declined.
        if !start_is_recognized_initiator {
            log::trace!(
                "declining protein prediction for {transcript_id}: reference CDS does not begin \
                 with a recognized initiator (ATG/CTG/GTG/TTG); cds_start is inconsistent with \
                 the transcript FASTA",
            );
            return Ok(None);
        }
        // Issue #332: route per-codon lookups through the variant-aware path
        // so an NG/NC-parented `cache_variant` picks the build-correct
        // chromosome; falls back to the bare provider lookup on
        // ReferenceNotFound. For a bare-NM_ `cache_variant` (no parent) this
        // is just the plain provider lookup.
        let mut protein = None;
        match c_edit {
            NaEdit::Substitution { .. } => {
                let tx_for_codon =
                    self.cached_get_transcript_for_variant(cache_variant, transcript_id)?;
                protein = Some(predict_substitution_protein(
                    &tx_for_codon,
                    cds_start.base,
                    c_edit,
                    &prot_acc,
                )?);
            }
            // Whole-exon deletion (both endpoints intronic): predict from the
            // clamped exonic CDS span, reusing the indel predictor on a clean
            // exonic deletion of that span (#498).
            NaEdit::Deletion { .. } if whole_exon.is_some() => {
                let (lo, hi) = whole_exon.expect("checked is_some");
                let tx_for_codon =
                    self.cached_get_transcript_for_variant(cache_variant, transcript_id)?;
                let ref_bundle =
                    self.cached_ref_translation(cache_variant, transcript_id, &tx_for_codon)?;
                let exonic_del = NaEdit::Deletion { sequence: None, length: None };
                match predict_indel_protein(
                    &tx_for_codon,
                    &ref_bundle,
                    lo,
                    hi,
                    &exonic_del,
                    &prot_acc,
                ) {
                    Ok(pv) => protein = Some(pv),
                    Err(FerroError::UnsupportedProjection { .. })
                    | Err(FerroError::ProteinSequenceUnavailable { .. }) => {}
                    Err(other) => return Err(other),
                }
            }
            // Boundary-spanning deletion (CDS 5' end, 3'UTR `*N` 3' end):
            // stop-loss → C-terminal extension. Splices against the extended
            // (CDS + 3'UTR) reference; `predict_stop_region_extension` returns
            // `None` if it is not a clean stop-loss. Must precede the combined
            // arm below (whose `cds_end.base > 0` would otherwise match a `*1`
            // end and panic in the CDS-only splice) (#857).
            NaEdit::Deletion { .. }
                if cds_end.utr3
                    && !cds_start.utr3
                    && cds_start.base > 0
                    && cds_start.offset.is_none()
                    && cds_end.offset.is_none() =>
            {
                let tx_for_codon =
                    self.cached_get_transcript_for_variant(cache_variant, transcript_id)?;
                let ref_bundle =
                    self.cached_ref_translation(cache_variant, transcript_id, &tx_for_codon)?;
                match predict_stop_region_extension(
                    &tx_for_codon,
                    &ref_bundle,
                    cds_start.base,
                    cds_end.base,
                    c_edit,
                    &prot_acc,
                ) {
                    Ok(pv) => protein = pv,
                    Err(FerroError::UnsupportedProjection { .. })
                    | Err(FerroError::ProteinSequenceUnavailable { .. }) => {}
                    Err(other) => return Err(other),
                }
            }
            NaEdit::Deletion { .. }
            | NaEdit::Insertion { .. }
            | NaEdit::Duplication { .. }
            | NaEdit::Delins { .. }
            | NaEdit::Inversion { .. }
                // Only predict for concrete exonic CDS positions. This arm's
                // own `offset.is_none()` guards exclude intronic offsets — the
                // loosened intronic gate above no longer does, since whole-exon
                // deletions now pass it (they are handled by the arm above). The
                // `!utr3` guards keep a `*N` end (which has `base > 0`) out of
                // the CDS-only splice, where it would panic; such a 3'UTR-
                // spanning edit is handled by the boundary arm above or falls to
                // `_ => {}` (#857).
                if cds_start.offset.is_none()
                    && cds_end.offset.is_none()
                    && cds_start.base > 0
                    && cds_end.base > 0
                    && !cds_start.utr3
                    && !cds_end.utr3 =>
            {
                let tx_for_codon =
                    self.cached_get_transcript_for_variant(cache_variant, transcript_id)?;
                let ref_bundle =
                    self.cached_ref_translation(cache_variant, transcript_id, &tx_for_codon)?;
                match predict_indel_protein(
                    &tx_for_codon,
                    &ref_bundle,
                    cds_start.base,
                    cds_end.base,
                    c_edit,
                    &prot_acc,
                ) {
                    Ok(pv) => protein = Some(pv),
                    // Non-fatal: unsupported edits or missing sequence → None.
                    Err(FerroError::UnsupportedProjection { .. })
                    | Err(FerroError::ProteinSequenceUnavailable { .. }) => {}
                    Err(other) => return Err(other),
                }
            }
            // No c.→p. consequence predictor exists yet for the remaining edit
            // kinds — Repeat / MultiRepeat (STR expansion/contraction), DupIns,
            // Conversion, NPaddedDeletion, SubstitutionNoRef, BreakpointInsertion,
            // and Identity — nor for the whole-entity / non-coding-DNA kinds
            // (Unknown, Methylation, CopyNumber, Splice, NoProduct, PositionOnly).
            // A concrete Deletion / Insertion / Duplication / Delins / Inversion
            // whose CDS position failed the coding-span guards above (e.g. a `*N`
            // 3'UTR endpoint, or an intronic offset not caught by the whole-exon
            // or boundary arms) also lands here. We decline by leaving
            // `protein = None`, but log the edit kind so the gap is *observable*
            // rather than a silent empty result callers cannot distinguish from a
            // deliberate "no consequence". Implementing these consequences (e.g.
            // a repeat-expansion `p.` form) is future work tracked by #952.
            other => {
                log::trace!(
                    "no c.→p. protein consequence predicted for {transcript_id}: edit \
                     {other:?} has no protein predictor (or a concrete indel here failed \
                     the coding-span guards); declining (protein=None) rather than emitting \
                     a silent empty result (#952)",
                );
            }
        }
        Ok(protein)
    }

    /// Derive the `n.` (transcript-relative) axis from resolved CDS positions,
    /// keeping the reason when the derivation declines.
    ///
    /// Best-effort by contract: a derivation edge — the transcript sequence not
    /// being fetchable, or a `c.` position 5' of the transcript's first base
    /// (#1193) — leaves the axis `None` rather than failing the whole
    /// projection, because one underivable axis must not cost the other four.
    ///
    /// #1198: the *derivation's* declining error is returned alongside the
    /// (absent) axis instead of only being logged at `trace`. It was previously
    /// computed and dropped, which left `ferro project` able to say only that an
    /// axis was unavailable, never why. Recording a reason does not change the
    /// exit code — the axis is still a clean decline, per the best-effort
    /// contract above — it only stops the explanation being thrown away.
    ///
    /// Only explanations that are about the *user's variant* are recorded — see
    /// [`variant_decline_explanation`]. A failure to *fetch* the transcript is
    /// deliberately excluded on the same rule: it is a fact about the reference
    /// installation, so reporting "Reference not found: NM_X" as the answer to
    /// "why is there no `n.` form?" would mislabel the cause, and the `r.` axis
    /// — which fails on the very same fetch a few lines later — would keep the
    /// generic wording, telling the user two different stories about one
    /// problem. That arm is defensive in any case: on the paths reached today a
    /// missing transcript has already failed the whole projection before the
    /// `n.` derivation runs.
    ///
    /// Returns `(axis, decline_reason)`; the reason is `None` whenever the axis
    /// is `Some`.
    ///
    /// # The axis IS re-derived on its own reference (#1712)
    ///
    /// `noncoding_from_coding` reframes the coordinates and clones the `c.`
    /// form's edit verbatim, so on its own the `n.` axis would inherit whatever
    /// canonical form the *coding* frame settled on — including forms the coding
    /// frame chose **because** it declares a reading frame, which `n.` does not.
    /// The reframed form is therefore normalized here, on the `n.` axis's own
    /// reference, exactly as the genomic axis is
    /// ([`Self::normalize_or_fallback`], #737).
    ///
    /// **Decided by `rulings[noncoding-axis-is-re-derived-on-its-own-reference]`**
    /// (operator ruling, 2026-08-13), which closes the half its predecessor
    /// `projection-codon-exception-is-decided-by-the-rendered-axis` deliberately
    /// parked — that record's scope paragraph names this axis and rules only on
    /// the genomic one. In one line: `general.md:22`/`:27` make the `n.` prefix
    /// a mandatory claim that the reference is a *non-coding* DNA sequence, and
    /// `DNA/delins.md:42`'s antecedent — "together affecting one amino acid" —
    /// is not statable against such a reference, so a frame-derived merge
    /// rendered under `n.` contradicts its own prefix. Read the record, not this
    /// comment.
    ///
    /// Without the normalize, bare normalization rewrote 61 of the 681 projected
    /// `n.` axes measured against the prepared GRCh38 reference on the shipped
    /// partition default (`c.3305_3306del` -> `n.3709_3710del`, which normalizes
    /// on to `n.3708_3710T[1]`); with it the residue is 0, pinned by
    /// `axis_noncoding_idempotent`.
    ///
    /// **Accepted cost, stated rather than discovered later:** `r.` merges on
    /// `RNA/delins.md:18`'s own authority, so one change now spells differently
    /// on `n.` and `r.`. That divergence is spec-licensed — the same shape as
    /// the `g.`/`c.` divergence the parked record already accepts — not a
    /// defect.
    ///
    /// The normalizer reads through the projector's shared transcript cache
    /// (#1860), so re-deriving the axis adds no transcript fetch of its own: a
    /// build-scoped lookup's record is pinned for the normalizer, and a bare one
    /// is served from the same `(id, None)` cache entry.
    /// `projection::transcript_cache_collapses_repeat_lookups` and
    /// `projection::normalizer_shares_the_projectors_transcript_cache` pin that.
    ///
    /// `build` is the build the projection ran on (see
    /// [`Self::require_transcript_on_build`] for why it is passed in rather than
    /// read off `normalized`). When the record the lookup returns is from
    /// another build, the axis is withheld rather than normalized against
    /// foreign bases.
    #[allow(clippy::too_many_arguments)]
    fn noncoding_axis_with_reason(
        &self,
        normalized: &HgvsVariant,
        build: Option<&'static str>,
        transcript_id: &str,
        cds_start: &CdsPos,
        cds_end: &CdsPos,
        c_edit: &NaEdit,
        gene_symbol: Option<String>,
    ) -> (Option<HgvsVariant>, Option<String>) {
        let tx = match self.cached_get_transcript_for_variant(normalized, transcript_id) {
            Ok(tx) => tx,
            Err(e) => {
                log::trace!("c→n derivation failed for {transcript_id}: {e}");
                return (None, None);
            }
        };
        // The `n.` axis is normalized against `tx`'s bases below, so a
        // wrong-build fallback record is withheld rather than shifted along.
        if let Err(e) = Self::require_transcript_on_build(build, &tx, transcript_id, "normalize n.")
        {
            log::trace!("c→n derivation withheld: {e}");
            return (None, None);
        }
        match crate::project::transcript_axis::noncoding_from_coding(
            cds_start,
            cds_end,
            &tx,
            c_edit,
            transcript_id,
            gene_symbol,
        ) {
            // Re-derive on the `n.` reference rather than shipping the reframed
            // `c.` form — see the ruling in this function's doc comment. The
            // fallback is the un-normalized reframed form, so a normalize error
            // costs canonicality and never the axis.
            //
            // Only a form that reads back is re-derived. The normalizer's
            // contract (`FERRO_ASSERT_REPARSE`) is that it is never handed an
            // input it cannot re-parse outside a closed list of deliberate
            // shapes, and the reframe can build ones outside it: an edit-less
            // range the spec harvests (`c.3675-45_3692` reframes to an
            // `n.3925-45_3942` the parser refuses), or an accession the parser
            // does not accept. Those are emitted exactly as before this ruling,
            // un-normalized; re-deriving what cannot be read back would only
            // move the defect into the normalizer.
            //
            // The reframed form is bare, so the normalizer's own lookup would
            // key it `(id, None)` and read the primary build's transcript. When
            // `tx` came from a build-scoped lookup, normalize against `tx`
            // itself, so a GRCh37 axis is not shifted along GRCh38 bases.
            Ok(v) if crate::hgvs::parser::parse_hgvs(&v.to_string()).is_ok() => {
                let normalized_axis = if Self::parent_key_for(normalized).is_some() {
                    let pinned = Normalizer::with_config(
                        self.normalizer.provider().pinned_to(transcript_id, tx),
                        self.normalizer.config().clone(),
                    );
                    normalize_or_fallback_with(&pinned, "non-coding", v)
                } else {
                    self.normalize_or_fallback("non-coding", v)
                };
                (Some(normalized_axis), None)
            }
            Ok(v) => (Some(v), None),
            Err(e) => {
                log::trace!("c→n derivation failed for {transcript_id}: {e}");
                (None, variant_decline_explanation(&e))
            }
        }
    }

    /// The genomic reference this transcript is aligned to, when the reference
    /// data names one — for phrasing the remedy in
    /// [`Self::bare_transcript_genomic_decline`], never for deriving an axis.
    ///
    /// cdot first (the mapper that would perform the projection), then the
    /// sequence provider's own transcript record, mirroring the cdot-first /
    /// provider-fallback resolution the direct paths already use for their
    /// coding metadata. Runs only on a decline, so it costs nothing on the
    /// paths that render.
    fn aligned_genomic_reference(&self, transcript_id: &str) -> Option<String> {
        if let Some(t) = self.projector.mapper().cdot().get_transcript(transcript_id) {
            if !t.contig.is_empty() {
                return Some(t.contig.clone());
            }
        }
        self.provider
            .get_transcript(transcript_id)
            .ok()
            .and_then(|t| t.chromosome.clone())
            .filter(|c| !c.is_empty())
    }

    /// Why the `g.` axis declines for a bare transcript description (#1713).
    ///
    /// The decline itself is by design and is not this function's subject:
    /// #327 specifies that a transcript-coordinate input with no resolvable
    /// parent reference is refused, and `project_to_genomic_nc` deliberately
    /// does **not** synthesize a parent from cdot. `axis_label` is the input's
    /// own axis (`c.`/`n.`/`r.`), so the worked remedy is spelled on the axis
    /// the user actually wrote.
    ///
    /// What this fixes is the *reporting*. The reason was articulated inside
    /// `project_to_genomic_nc` and never recorded, so `ferro project --axis g`
    /// fell back to `unavailable_reason`'s string synthesized from the axis code
    /// alone — "no g. representation for this variant" — which asserts a
    /// property of the **variant**. That is the wrong subject and it is
    /// routinely false: the alignment is usually present (the projection
    /// renders the moment the description names a parent), so the missing thing
    /// is in the description, not in the reference or in the variant. #1713 was
    /// filed against ferro on the strength of that wording, reading it as a CLI
    /// path failing to reach a capability the library had; the library declines
    /// identically, and the wording is what made the two look different.
    fn bare_transcript_genomic_decline(&self, transcript_id: &str, axis_label: &str) -> String {
        // Fall back to an elided accession rather than inventing one: a wrong
        // worked example is worse than a shaped one, and this arm is reached
        // only when the reference names no alignment at all.
        let parent = self
            .aligned_genomic_reference(transcript_id)
            .unwrap_or_else(|| "NC_…".to_string());
        format!(
            "no genomic reference for {transcript_id}: a bare transcript description names no \
             genomic parent, so the g. axis cannot be derived (see #327); name one in the \
             description, e.g. {parent}({transcript_id}):{axis_label}…"
        )
    }

    /// Direct c.→p. projection for a bare transcript coding input (no
    /// `genomic_context` parent). The c.→g.→CDS roundtrip cannot run, there
    /// being no genomic reference in the description to write the `g.` axis
    /// against (#327) — **not** because the reference lacks an alignment, which
    /// it usually has; see [`Self::bare_transcript_genomic_decline`] and #1713.
    /// Protein prediction only needs the transcript's CDS sequence and the
    /// 1-based CDS position — which an exonic c. variant already provides. The
    /// genomic axis is `None` for a bare `NM_`/`NR_` input, but is filled with
    /// the reanchored `LRG_<n>:g.…` form when the input is a bare LRG
    /// transcript whose structural parent resolves (`lrg_genomic_parent`, #886)
    /// (#498).
    fn project_coding_direct(
        &self,
        cds: &CdsVariant,
        normalized: &HgvsVariant,
        transcript_id: &str,
        protein_allowed: bool,
    ) -> Result<VariantProjection, FerroError> {
        // Mirror the genome path's transcript_id-mismatch guard.
        let input_tx = cds.accession.transcript_accession();
        if input_tx != transcript_id {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "transcript_id mismatch: input is on {} but projection requested \
                     against {}; transcript-coordinate inputs must be projected against \
                     their own transcript",
                    input_tx, transcript_id,
                ),
            });
        }

        // Coding/protein/gene metadata: prefer cdot, fall back to the
        // sequence provider's transcript record. `cds_start_incomplete` (#972)
        // rides along the same cdot-first/provider-fallback resolution as
        // `is_coding` so a bare `c.` input on a `cds_start_NF` transcript is
        // gated the same way the genome-pivot path is.
        let (is_coding, cds_start_incomplete, cdot_protein, gene_symbol) =
            match self.projector.mapper().cdot().get_transcript(transcript_id) {
                Some(t) => (
                    t.cds_start.is_some(),
                    t.cds_start_incomplete,
                    t.protein.clone(),
                    t.gene_name.clone(),
                ),
                None => {
                    let tx = self.cached_get_transcript_for_variant(normalized, transcript_id)?;
                    (
                        tx.cds_start.is_some(),
                        tx.cds_start_incomplete,
                        tx.protein_id.clone(),
                        tx.gene_symbol.clone(),
                    )
                }
            };

        let edit = cds.loc_edit.edit.inner().cloned().ok_or_else(|| {
            FerroError::UnsupportedProjection {
                reason: "coding variant has no concrete edit".to_string(),
            }
        })?;
        // Resolve the c. boundaries through the shared resolver so a bare `c.?`
        // (`Single(Mu::Unknown)`) surfaces as `UnsupportedProjection` — matching
        // the genome-pivot `project_to_genomic` contract — while a genuine range
        // boundary still surfaces as `InvalidCoordinates` (#508 review).
        let cds_start = resolve_uncertain_boundary(&cds.loc_edit.location.start, "c.", "start")?;
        let cds_end = resolve_uncertain_boundary(&cds.loc_edit.location.end, "c.", "end")?;

        // `resolve_uncertain_boundary` only rejects the parsed `?` sentinel
        // (`Single(Mu::Unknown)`). A programmatically-built `CdsPos::unknown`
        // carries its `base == 0` sentinel inside a `Mu::Certain`, so it slips
        // through above; without this guard `base <= 0` would misclassify it as
        // 5'UTR and return `Ok`. Reject it here to match the
        // `project_to_genomic` contract (#508 review).
        if cds_start.is_unknown()
            || cds_start.is_special()
            || cds_end.is_unknown()
            || cds_end.is_special()
        {
            return Err(FerroError::UnsupportedProjection {
                reason: "cannot resolve `?` or special (pter/qter/cen) position sentinels on \
                         direct c.→p. projection"
                    .to_string(),
            });
        }

        // Flags derived straight from the input c. position (no genome):
        // intronic = any offset; UTR = 5'UTR (base ≤ 0) or 3'UTR (`*`).
        let is_intronic = cds_start.offset.is_some() || cds_end.offset.is_some();
        let is_utr = !is_intronic
            && (cds_start.base <= 0 || cds_end.base <= 0 || cds_start.utr3 || cds_end.utr3);

        let protein = self.predict_protein_consequence(
            transcript_id,
            cdot_protein,
            is_coding,
            is_intronic,
            is_utr,
            &edit,
            &cds_start,
            &cds_end,
            normalized,
            None,
            protein_allowed,
        )?;

        // c↔n axis: derive the n. (transcript-relative) form from the resolved
        // CDS positions via the exon/CIGAR-aware mapper. Carry the *input's*
        // gene symbol (`cds.gene_symbol`) so the n. form matches the `coding`
        // form (which is the raw input here) rather than disagreeing on the
        // gene tag. Best-effort — a derivation edge (e.g. legacy c.0) is logged
        // and leaves the axis None rather than failing the whole projection —
        // but the declining error's message is kept so it can reach the user
        // (#1198) instead of being computed and dropped.
        let (noncoding, noncoding_decline) = self.noncoding_axis_with_reason(
            normalized,
            self.transcript_axis_build(normalized),
            transcript_id,
            &cds_start,
            &cds_end,
            &edit,
            cds.gene_symbol.clone(),
        );

        // Build-scope the `predict_rna` transcript fetch via the shared helper
        // for consistency with the allele site and the genome-pivot path (#843).
        // NOTE: this site is reached ONLY for a bare-`NM_` c. input
        // (`genomic_context.is_none()` gates the dispatch above), which carries no
        // genome build at all — so `rna_build_context` returns `None` and the
        // fetch is byte-identical to the prior build-agnostic lookup. The change
        // is therefore a deliberate latent no-op here: it makes every
        // `predict_rna` fetch flow through one build-aware helper, so a future
        // build-bearing input reaching this path would be scoped automatically
        // rather than silently reading the primary build. (The reachable
        // build-scoping fix is at the allele site.)
        let rna = self
            .predict_rna_transcript(normalized, transcript_id)
            .ok()
            .and_then(|tx| crate::project::rna::predict_rna(normalized, &tx));
        let rna = Self::reframe_rna_from_input(rna, normalized);

        // #886: a bare LRG transcript has a structurally derivable genomic
        // parent, so its genomic axis IS resolvable (the normalized wrapper
        // fills the LRG parent, reanchors into the LRG frame, and 3'-shifts). A
        // bare NM_/NR_ names no genomic parent for the axis to be written
        // against (#327), so it stays None — the alignment itself is usually
        // present, which is the misreading #1713 records. Use
        // `project_to_genomic_normalized` (not the raw pivot) so the reported
        // genomic axis is spec-canonical (#867); `.ok()` degrades to None if the
        // LRG placement is genuinely unavailable.
        //
        // #1713: either way the axis's absence now carries its reason, so the
        // CLI reports the real cause instead of synthesizing one from the axis
        // code. Both arms decline exactly as before — only the record changes.
        let (genomic, genomic_decline) = if Self::lrg_genomic_parent(&cds.accession).is_some() {
            match self.project_to_genomic_normalized(normalized) {
                Ok(g) => (Some(g), None),
                Err(e) => {
                    log::trace!("LRG genomic axis declined for {transcript_id}: {e}");
                    (None, variant_decline_explanation(&e))
                }
            }
        } else {
            (
                None,
                Some(self.bare_transcript_genomic_decline(transcript_id, "c.")),
            )
        };
        // Computed after `genomic`, which it falls back to when the `c.` length
        // is unknown (#2317). A bare `NM_` has no `g.` axis (#327), so the
        // fallback maps the endpoints through the exons instead.
        let frameshift = frameshift_flag_from_consequence(&protein, normalized, || {
            self.genome_frame_indel_length(normalized, genomic.as_ref(), transcript_id)
        });

        // #972: decline coding/protein on a `cds_start_NF` transcript — see the
        // genome-pivot path's identical guard for the rationale. `.noncoding`
        // (derived above from the resolved CDS positions) is unaffected. `rna`
        // numbering is CDS-relative for a coding transcript (identical to
        // `c.`, per `project::rna`'s module doc), so it inherits the same
        // "no confirmed ATG" problem and is gated alongside `coding`/`protein`.
        let (coding, protein, rna) = if is_coding && cds_start_incomplete {
            (None, None, None)
        } else {
            (Some(normalized.clone()), protein, rna)
        };

        Ok(VariantProjection {
            normalization_warnings: Vec::new(),
            axis_decline_reasons: AxisDeclineReasons {
                noncoding: noncoding_decline,
                genomic: genomic_decline,
                ..Default::default()
            },
            genomic,
            coding,
            noncoding,
            protein,
            rna,
            transcript_id: transcript_id.to_string(),
            gene_symbol,
            is_frameshift: frameshift,
            is_intronic,
            is_utr,
            affects_init: edit_reaches_initiation_codon(&edit, &cds_start, &cds_end, is_intronic),
        })
    }

    /// Direct n./r.→CDS→p. projection for a bare transcript non-coding (`n.`)
    /// or RNA (`r.`) input (no `genomic_context` parent). The c.→g.→CDS
    /// roundtrip cannot run, there being no genomic reference in the
    /// description to write the `g.` axis against (#327) — **not** because the
    /// reference lacks an alignment; see
    /// [`Self::bare_transcript_genomic_decline`] and #1713. An `n.` base is a
    /// 1-based transcript position: convert it to a CDS position via the
    /// transcript's `cds_start` (the exon/CIGAR-aware
    /// [`CoordinateMapper::tx_to_cds`]), then run the same protein-consequence
    /// prediction the coding path uses. The genomic axis is `None` for a bare
    /// `NM_`/`NR_` input, but is filled with the reanchored `LRG_<n>:g.…` form
    /// when the input is a bare LRG transcript whose structural parent resolves
    /// (`lrg_genomic_parent`, #886) (#506).
    ///
    /// `normalized` must be an [`HgvsVariant::Tx`] or [`HgvsVariant::Rna`].
    fn project_noncoding_direct(
        &self,
        normalized: &HgvsVariant,
        transcript_id: &str,
        protein_allowed: bool,
    ) -> Result<VariantProjection, FerroError> {
        use crate::reference::Strand as RefStrand;

        // Pull the common pieces (accession, gene_symbol, edit, raw start/end)
        // out of the n. / r. input. `RnaPos` and `TxPos` share a
        // `base`/`offset`/`utr3`↔`downstream` *shape*, so both reshape into
        // `TxPos` — but they do NOT share an *origin*, so for an `r.` input the
        // reshaped value is still CDS-relative and gets rebased below
        // (`input_is_rna`, #1177). RNA edits carry `Base::U`; the protein
        // machinery reads the transcript's DNA CDS, so we translate U→T below.
        let (accession, gene_symbol, edit_mu, axis_label, raw_start, raw_end, input_is_rna) =
            match normalized {
                HgvsVariant::Tx(v) => {
                    let s = resolve_uncertain_boundary(&v.loc_edit.location.start, "n.", "start")?;
                    let e = resolve_uncertain_boundary(&v.loc_edit.location.end, "n.", "end")?;
                    (
                        v.accession.clone(),
                        v.gene_symbol.clone(),
                        v.loc_edit.edit.clone(),
                        "n.",
                        s,
                        e,
                        false,
                    )
                }
                HgvsVariant::Rna(v) => {
                    let s = resolve_uncertain_boundary(&v.loc_edit.location.start, "r.", "start")?;
                    let e = resolve_uncertain_boundary(&v.loc_edit.location.end, "r.", "end")?;
                    // Shape-only reshape; the numbering is still CDS-relative.
                    let to_tx = |p: crate::hgvs::location::RnaPos| TxPos {
                        base: p.base,
                        offset: p.offset,
                        downstream: p.utr3,
                    };
                    (
                        v.accession.clone(),
                        v.gene_symbol.clone(),
                        v.loc_edit.edit.clone(),
                        "r.",
                        to_tx(s),
                        to_tx(e),
                        true,
                    )
                }
                _ => {
                    return Err(FerroError::UnsupportedProjection {
                        reason: format!(
                            "project_noncoding_direct only accepts n./r. inputs, got {}",
                            normalized.variant_type()
                        ),
                    })
                }
            };

        // Mirror the genome path's transcript_id-mismatch guard: an n./r. input
        // must be projected against its own transcript.
        //
        // This precedes the RNA-only-effect guard below deliberately. Both can
        // apply to the same input, and the mismatch is the more fundamental
        // objection — it holds whatever the edit is, so answering "this edit has
        // no other representation" for a variant that was never on this
        // transcript describes the wrong problem. It is also the order the
        // genome path already uses (`project_single_inner` checks the mismatch
        // before delegating to `project_to_genomic_nc`, which holds that path's
        // RNA-only guard), so the two routes now agree.
        let input_tx = accession.transcript_accession();
        if input_tx != transcript_id {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "transcript_id mismatch: input is on {} but projection requested \
                     against {}; transcript-coordinate inputs must be projected against \
                     their own transcript",
                    input_tx, transcript_id,
                ),
            });
        }

        // Mirror the genome path's RNA-only-effect guard (#1264): `r.spl` and
        // `r.0` describe the transcript, not a sequence change, so they have no
        // `c.`/`n.`/`p.` counterpart either. Without this a bare-`NM_` `r.spl`
        // rendered as `NM_….1:c.1spl`, which ferro cannot re-parse — the same
        // defect the genomic path had, reached by the other route.
        //
        // In practice this guard now fires only for the `Tx` path — `n.0`, a
        // valid spec form. `project_rna_only_effect` claims every matching `r.`
        // spelling before dispatch reaches here, and the one case it declines
        // (a foreign transcript) is caught by the mismatch guard above. The
        // `r.` wording is kept anyway: the guard states the rule for the loc/
        // edit pair it is given, and should not silently stop holding if a
        // future caller reaches it by another route.
        if let Some(edit @ (NaEdit::Splice { .. } | NaEdit::NoProduct)) = edit_mu.inner() {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "`{axis_label}{edit}` is an RNA-level effect, not a sequence change, so \
                     it has no representation on another axis"
                ),
            });
        }

        // `?` sentinel (base == 0) has no concrete transcript position; reject
        // it up front to match the coding-path contract. (Transcript positions
        // cannot carry chromosome-arm markers — only `CdsPos` has a `special`
        // field — so there is no pter/qter/cen case to handle here.)
        if raw_start.base == 0 || raw_end.base == 0 {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "cannot resolve `?` position sentinel on direct {axis_label}→p. projection"
                ),
            });
        }

        // 3'-downstream (`*N`) positions carry the `*N` *relative* 3'UTR offset
        // in `base` with `downstream = true`. `CoordinateMapper::tx_to_cds`
        // (used below) classifies purely by comparing `base` against the CDS
        // bounds and never reads this flag, so it would misread `n.*5` / `r.*5`
        // as in-transcript position 5 — yielding a bogus `c.` form and a
        // spurious protein prediction. The genome-pivot path reshapes
        // `downstream` into `CdsPos.utr3` (which `cds_to_genome` honors), but the
        // direct path has no exon-aware 3'UTR translation, so reject these up
        // front rather than mis-project them.
        if raw_start.downstream || raw_end.downstream {
            return Err(FerroError::UnsupportedProjection {
                reason: format!(
                    "cannot project 3'-downstream (`*N`) positions on direct {axis_label}→p. \
                     projection without a genome alignment"
                ),
            });
        }

        // The transcript record is needed both for its CDS structure (to
        // convert tx→CDS) and for protein metadata. Prefer the cdot view for
        // gene/protein metadata, but the full `Transcript` is what carries the
        // exon table and `cds_start`/`cds_end` used by `tx_to_cds`.
        let tx = self.cached_get_transcript_for_variant(normalized, transcript_id)?;
        // Coding/protein/gene metadata: prefer cdot, fall back to the sequence
        // provider's transcript record. Mirror the coding-path sibling
        // (`project_coding_direct`) by resolving `is_coding` cdot-first too — the
        // two transcript stores can disagree (cdot lists a CDS, the provider
        // record doesn't), and reading `is_coding` from a different source than
        // the sibling would silently drop protein where the sibling predicts it.
        // `cds_start_incomplete` (#972) rides along the same cdot-first/
        // provider-fallback resolution as `is_coding`, mirroring `project_coding_direct`.
        let (is_coding, cds_start_incomplete, cdot_protein, gene_symbol_meta) =
            match self.projector.mapper().cdot().get_transcript(transcript_id) {
                Some(t) => (
                    t.cds_start.is_some(),
                    t.cds_start_incomplete,
                    t.protein.clone(),
                    t.gene_name.clone(),
                ),
                None => (
                    tx.cds_start.is_some() && tx.cds_end.is_some(),
                    tx.cds_start_incomplete,
                    tx.protein_id.clone(),
                    tx.gene_symbol.clone(),
                ),
            };
        // Carry the input's gene symbol through to the derived axes when it has
        // one, else the metadata gene symbol; mirrors the coding path.
        let gene_symbol = gene_symbol.or(gene_symbol_meta);

        // #1177: rebase an `r.` input onto the transcript axis. On a CODING
        // transcript `r.` is CDS-relative — the same axis as `c.`, so `r.N`
        // describes the same base as `c.N` (HGVS `background/numbering.md`
        // L58/L61, pinned by #469) — whereas everything below this point works in
        // 1-based transcript coordinates. Reshaping `RnaPos` into `TxPos` above
        // matched the struct but not the origin, so without this step the CDS
        // offset was applied to a coordinate that never carried it: every `r.`
        // input came out shifted by `cds_start`, silently, on the c./n./r. axes
        // and on the derived protein gate.
        //
        // On a NON-CODING transcript there is no CDS for `r.` to be relative to,
        // so the two axes genuinely coincide and the reshape alone is already
        // correct — hence the `is_coding` gate (and `cds_to_tx` would error
        // there anyway, having no CDS bounds to work from).
        let (start_tx, end_tx) = if input_is_rna && is_coding {
            let mapper = crate::convert::mapper::CoordinateMapper::new(&tx);
            // Re-label rather than convert: these values are already CDS-relative,
            // and `cds_to_tx` is the exon-aware inverse of the `tx_to_cds` applied
            // below. `utr3` is known false — the `*N` guard above rejected it.
            let to_cds = |p: TxPos| CdsPos {
                base: p.base,
                offset: p.offset,
                utr3: p.downstream,
                special: None,
            };
            (
                mapper.cds_to_tx(&to_cds(raw_start))?,
                mapper.cds_to_tx(&to_cds(raw_end))?,
            )
        } else {
            (raw_start, raw_end)
        };

        let edit = edit_mu
            .inner()
            .cloned()
            .ok_or_else(|| FerroError::UnsupportedProjection {
                reason: format!("{axis_label} variant has no concrete edit"),
            })?;
        // Translate any RNA `U` bases to DNA `T` so the edit reads against the
        // transcript's DNA CDS. On the transcript sense strand no reverse-
        // complement is needed (the c./n. form already reads in transcript
        // orientation), so we pass `Strand::Plus`, whose only effect is the
        // U→T mapping. This is a no-op for n. (DNA) inputs.
        let c_edit = transform_edit_for_strand(&edit, RefStrand::Plus);

        // #1086 (D2): `.noncoding` is contracted to always mean the `n.` form.
        // For an `n.` input that IS the input; for an `r.` input the input is an
        // RNA description (`r.` prefix, lowercase RNA alphabet with `u`), and
        // returning it verbatim reports the wrong coordinate system on the `n.`
        // axis. Re-expressing it is a prefix + alphabet change (`c_edit`'s U→T
        // mapping) **plus** a change of origin on a coding transcript, where `r.`
        // is CDS-relative and `n.` is transcript-relative; `start_tx`/`end_tx`
        // above already carry that rebase (#1177), so use them rather than the
        // input's own positions. The edit's certainty is carried through so a
        // predicted `r.(11u>g)` stays predicted on the `n.` axis.
        let noncoding_axis = match normalized {
            HgvsVariant::Rna(_) => HgvsVariant::Tx(TxVariant {
                accession: accession.clone(),
                gene_symbol: gene_symbol.clone(),
                loc_edit: LocEdit::with_uncertainty(
                    TxInterval::new(start_tx, end_tx),
                    edit_mu.map_ref(|e| transform_edit_for_strand(e, RefStrand::Plus)),
                ),
            }),
            _ => normalized.clone(),
        };

        // #886: a bare LRG transcript has a structurally derivable genomic
        // parent, so its genomic axis IS resolvable; a bare NM_/NR_ has no
        // genome alignment -> stays None. Use `project_to_genomic_normalized`
        // (not the raw pivot) so the reported genomic axis is spec-canonical
        // (#867). Computed once here because the two return sites below sit in
        // different branches (the `!is_coding` early return and the tail), so
        // there is no shared tail to set it in.
        //
        // #1713: the decline carries its reason, on the same terms as the
        // coding path's. `axis_label` is the input's own axis, so the worked
        // remedy is spelled `n.`/`r.` rather than always `c.`.
        let is_lrg = normalized
            .accession()
            .is_some_and(|acc| Self::lrg_genomic_parent(acc).is_some());
        let (genomic, genomic_decline) = if is_lrg {
            match self.project_to_genomic_normalized(normalized) {
                Ok(g) => (Some(g), None),
                Err(e) => {
                    log::trace!("LRG genomic axis declined for {transcript_id}: {e}");
                    (None, variant_decline_explanation(&e))
                }
            }
        } else {
            (
                None,
                Some(self.bare_transcript_genomic_decline(transcript_id, axis_label)),
            )
        };

        // Non-coding transcript: there is no CDS to convert into, so there is
        // no protein consequence and no c. form. The n. form is the input
        // itself; report it on the non-coding axis and stop.
        if !is_coding {
            return Ok(VariantProjection {
                normalization_warnings: Vec::new(),
                axis_decline_reasons: AxisDeclineReasons {
                    genomic: genomic_decline,
                    ..Default::default()
                },
                genomic,
                coding: None,
                noncoding: Some(noncoding_axis),
                protein: None,
                // No coding form on a non-coding transcript; the RNA prediction
                // surface (#485) predicts from the c. form, so it's unavailable here.
                rna: None,
                transcript_id: transcript_id.to_string(),
                gene_symbol,
                is_frameshift: false,
                is_intronic: start_tx.offset.is_some() || end_tx.offset.is_some(),
                is_utr: false,
                // Non-coding transcript: no CDS, so no initiation codon to reach.
                affects_init: false,
            });
        }

        // Convert the 1-based transcript positions to CDS positions via the
        // exon/CIGAR-aware mapper (the inverse of `noncoding_from_coding`'s
        // `cds_to_tx`). The intronic offset is carried through.
        let mapper = crate::convert::mapper::CoordinateMapper::new(&tx);
        let cds_start = mapper.tx_to_cds(&start_tx)?;
        let cds_end = mapper.tx_to_cds(&end_tx)?;

        // Flags derived from the resolved CDS positions (no genome): intronic =
        // any offset; UTR = 5'UTR (base ≤ 0) or 3'UTR (`*`). Mirrors the coding
        // path so the protein gate behaves identically.
        let is_intronic = cds_start.offset.is_some() || cds_end.offset.is_some();
        let is_utr = !is_intronic
            && (cds_start.base <= 0 || cds_end.base <= 0 || cds_start.utr3 || cds_end.utr3);

        let protein = self.predict_protein_consequence(
            transcript_id,
            cdot_protein,
            is_coding,
            is_intronic,
            is_utr,
            &c_edit,
            &cds_start,
            &cds_end,
            normalized,
            None,
            protein_allowed,
        )?;

        // Build the c. (coding) form from the resolved CDS positions and the
        // (U→T-translated) edit. Best-effort: keep the bare transcript
        // accession so it renders without an NC_* wrapper, matching the
        // genome-pivot `coding` field.
        let coding = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession(transcript_id),
            gene_symbol: gene_symbol.clone(),
            loc_edit: LocEdit::new(CdsInterval::new(cds_start, cds_end), c_edit.clone()),
        });

        let frameshift = frameshift_flag_from_consequence(&protein, normalized, || {
            self.genome_frame_indel_length(normalized, genomic.as_ref(), transcript_id)
        });

        let rna = crate::project::rna::predict_rna(&coding, &tx);
        // The synthesized `coding` form carries a cdot-looked-up gene symbol the
        // input did not have; re-frame the predicted `r.` from the input so it
        // renders bare (or under the input's parent for an `NG_(NM_)` input).
        let rna = Self::reframe_rna_from_input(rna, normalized);

        // #972: decline coding/protein on a `cds_start_NF` transcript — see the
        // genome-pivot path's identical guard for the rationale. The `n.`/`r.`
        // axis reported on `.noncoding` is the *input itself* (transcript-native
        // numbering, no ATG required) and is unaffected. `.rna`, however, is the
        // *derived* `r.` prediction built from the synthesized `coding` value a
        // few lines up — RNA numbering is CDS-relative for a coding transcript
        // (identical to `c.`, per `project::rna`'s module doc), so that
        // derived-from-`c.` prediction inherits the same "no confirmed ATG"
        // problem and is gated alongside `coding`/`protein`.
        let (coding, protein, rna) = if cds_start_incomplete {
            (None, None, None)
        } else {
            (Some(coding), protein, rna)
        };

        Ok(VariantProjection {
            normalization_warnings: Vec::new(),
            axis_decline_reasons: AxisDeclineReasons {
                genomic: genomic_decline,
                ..Default::default()
            },
            genomic,
            coding,
            // The non-coding axis is the input itself for an `n.` input, and the
            // `n.`-reframed form of an `r.` input (#1086).
            noncoding: Some(noncoding_axis),
            protein,
            rna,
            transcript_id: transcript_id.to_string(),
            gene_symbol,
            is_frameshift: frameshift,
            is_intronic,
            is_utr,
            affects_init: edit_reaches_initiation_codon(&c_edit, &cds_start, &cds_end, is_intronic),
        })
    }

    /// Fetch the exon's genome and transcript sequence slices in transcript
    /// 5'→3' orientation, ready to feed [`crate::data::exon_realign`].
    ///
    /// Returns `None` (decline) on any condition where a sequence-aware
    /// correction should not be attempted: the exon already carries a cdot
    /// CIGAR (its alignment is modelled — leave the existing E3007 / arithmetic
    /// behavior untouched), genomic data is unavailable, or a slice cannot be
    /// fetched. The two slices are returned `(genome, tx)` with the genome slice
    /// reverse-complemented on a minus-strand transcript so both read in
    /// transcript orientation.
    fn exon_slices_for_realign(
        &self,
        cdot_tx: &CdotTranscript,
        transcript_id: &str,
        exon_idx: usize,
    ) -> Option<(Vec<u8>, Vec<u8>)> {
        // Only the ungapped-but-divergent class is in scope (#644). Exons cdot
        // models with a CIGAR keep their existing semantics.
        match cdot_tx.exon_cigars.get(exon_idx) {
            Some(None) | None => {}
            Some(Some(_)) => return None,
        }
        if !self.provider.has_genomic_data() {
            return None;
        }
        let exon = cdot_tx.exons.get(exon_idx)?;
        let (genome_start, genome_end, tx_start, tx_end) = (exon[0], exon[1], exon[2], exon[3]);
        if genome_end <= genome_start || tx_end <= tx_start {
            return None;
        }

        // Transcript slice: cdot tx coords are 0-based half-open; the provider's
        // `get_sequence` is also 0-based half-open.
        let tx_seq = self
            .provider
            .get_sequence(transcript_id, tx_start, tx_end)
            .ok()?;
        // Genome slice: cdot genome coords are HGVS-value-based, so HGVS g.X is
        // 0-based X-1. The exon spans HGVS [genome_start, genome_end), i.e.
        // 0-based [genome_start - 1, genome_end - 1).
        let genome_seq = self
            .provider
            .get_genomic_sequence(&cdot_tx.contig, genome_start - 1, genome_end - 1)
            .ok()?;

        let genome_bytes = if cdot_tx.strand == crate::reference::Strand::Minus {
            crate::sequence::reverse_complement(&genome_seq).into_bytes()
        } else {
            genome_seq.into_bytes()
        };
        Some((genome_bytes, tx_seq.into_bytes()))
    }

    /// Apply the sequence-aware exon-indel correction to a genome→CDS mapping
    /// (issue #644).
    ///
    /// `naive` is the `CdsPos` the cdot arithmetic produced for `genome_pos`.
    /// When the containing exon is reported ungapped by cdot but its transcript
    /// and genome sequences differ by an indel, the naive position is off by the
    /// indel size; this re-derives the position from a local realignment. Only
    /// simple exonic positions are corrected — intronic / special / UTR-range
    /// positions (which carry an `offset` or a `special` marker) are returned
    /// unchanged, as is any position the realignment cannot confidently place.
    ///
    /// Returns `AlignmentGap` when the corrected position would fall strictly
    /// inside a genome-only gap discovered by the realignment (a genome base
    /// with no transcript counterpart) — consistent with the #603 E3007
    /// semantics for modelled CIGAR deletions.
    fn correct_cds_for_exon_indel(
        &self,
        cdot_tx: &CdotTranscript,
        transcript_id: &str,
        info: &MappingInfo,
        genome_pos: &GenomePos,
        naive: &CdsPos,
    ) -> Result<CdsPos, FerroError> {
        use crate::data::exon_realign::{correct_genome_offset, ExonOffsetCorrection};

        // Only correct simple exonic positions. Intronic offsets and special
        // sentinels are derived by boundary arithmetic the realignment doesn't
        // model; leave them alone.
        if info.is_intronic || naive.offset.is_some() || naive.special.is_some() {
            return Ok(*naive);
        }
        // The mapping records the 1-based exon number; the parallel exon /
        // exon_cigars index is `number - 1`.
        let exon_number = match info.exon_numbers.first() {
            Some(n) => *n,
            None => return Ok(*naive),
        };
        let exon_idx = (exon_number as usize).saturating_sub(1);
        let exon = match cdot_tx.exons.get(exon_idx) {
            Some(e) => e,
            None => return Ok(*naive),
        };
        let (genome_start, genome_end) = (exon[0], exon[1]);

        let (genome_seq, tx_seq) =
            match self.exon_slices_for_realign(cdot_tx, transcript_id, exon_idx) {
                Some(slices) => slices,
                None => return Ok(*naive),
            };

        // Offset of the queried genome position from the exon's transcript-5'
        // end, measured on the genome axis — the same orientation the slices
        // are in (see `cigar_deletion_gap_at_genome_pos`).
        let genome_offset = match cdot_tx.strand {
            crate::reference::Strand::Plus => {
                if genome_pos.base < genome_start || genome_pos.base >= genome_end {
                    return Ok(*naive);
                }
                (genome_pos.base - genome_start) as usize
            }
            crate::reference::Strand::Minus => {
                if genome_pos.base < genome_start || genome_pos.base >= genome_end {
                    return Ok(*naive);
                }
                (genome_end - 1 - genome_pos.base) as usize
            }
            crate::reference::Strand::Unknown => return Ok(*naive),
        };

        match correct_genome_offset(&genome_seq, &tx_seq, genome_offset) {
            None => Ok(*naive),
            Some(ExonOffsetCorrection::InsideGenomeOnlyGap) => Err(FerroError::AlignmentGap {
                msg: format!(
                    "genomic position {} falls in a transcript-genome alignment gap \
                     (sequence-detected genome-only indel) in exon {}",
                    genome_pos.base, exon_number
                ),
            }),
            Some(ExonOffsetCorrection::Delta(0)) => Ok(*naive),
            Some(ExonOffsetCorrection::Delta(delta)) => {
                // Apply the correction in transcript space and re-derive the
                // CDS position so a correction crossing a CDS/UTR boundary is
                // resolved correctly.
                let naive_tx = (exon[2] as i64) + (genome_offset as i64);
                let corrected_tx = naive_tx + delta;
                if corrected_tx < 0 {
                    return Ok(*naive);
                }
                cdot_tx
                    .cds_pos_from_tx_pos(corrected_tx as u64)
                    .map(Ok)
                    .unwrap_or(Ok(*naive))
            }
        }
    }

    /// Apply the sequence-aware exon-indel correction to a transcript→genome
    /// mapping — the c.→g. mirror of [`Self::correct_cds_for_exon_indel`]
    /// (issue #644).
    ///
    /// `tx_pos` is the 0-based transcript position being mapped and `naive` is
    /// the genome coordinate the cdot arithmetic produced for it. When the
    /// containing exon is reported ungapped by cdot but its sequences differ by
    /// an indel, the naive genome coordinate is off by the indel size; this
    /// re-derives it from the local realignment. Returns `naive` unchanged when
    /// no confident correction applies, and `AlignmentGap` when the transcript
    /// position has no genome counterpart (a transcript-only indel base).
    fn correct_genome_for_exon_indel(
        &self,
        cdot_tx: &CdotTranscript,
        transcript_id: &str,
        tx_pos: u64,
        naive: u64,
    ) -> Result<u64, FerroError> {
        use crate::data::exon_realign::{correct_tx_offset, TxOffsetCorrection};

        let exon = match cdot_tx.exon_for_tx_pos(tx_pos) {
            Some(e) => e,
            None => return Ok(naive),
        };
        let exon_idx = (exon.number as usize).saturating_sub(1);
        let (genome_seq, tx_seq) =
            match self.exon_slices_for_realign(cdot_tx, transcript_id, exon_idx) {
                Some(slices) => slices,
                None => return Ok(naive),
            };

        let tx_offset = (tx_pos - exon.tx_start) as usize;
        match correct_tx_offset(&genome_seq, &tx_seq, tx_offset) {
            None | Some(TxOffsetCorrection::Delta(0)) => Ok(naive),
            Some(TxOffsetCorrection::InsideTxOnlyGap) => Err(FerroError::AlignmentGap {
                msg: format!(
                    "transcript position {} falls in a transcript-genome alignment gap \
                     (sequence-detected transcript-only indel) in exon {}",
                    tx_pos, exon.number
                ),
            }),
            Some(TxOffsetCorrection::Delta(delta)) => {
                // The delta is in the genome axis, measured from the exon's
                // transcript-5' end. Apply it to the naive genome coordinate in
                // the strand's genomic direction (the naive coord already came
                // from `genome_start + tx_offset` on plus, `genome_end - 1 -
                // tx_offset` on minus, so on minus the axis runs the other way).
                let corrected = match cdot_tx.strand {
                    crate::reference::Strand::Plus => naive as i64 + delta,
                    crate::reference::Strand::Minus => naive as i64 - delta,
                    crate::reference::Strand::Unknown => return Ok(naive),
                };
                if corrected < 0 {
                    return Ok(naive);
                }
                Ok(corrected as u64)
            }
        }
    }

    fn project_single_inner(
        &self,
        normalized: &HgvsVariant,
        transcript_id: &str,
        protein_allowed: bool,
    ) -> Result<VariantProjection, FerroError> {
        // #887: resolve a whole-arm terminus (pter/qter) to the parent genome
        // frame via the same handler the raw project_to_genomic pivot uses
        // (1310), BEFORE the direct-path gate and the nc pivot — both reject the
        // sentinel. Fires only for a CDS special-terminus with a derivable
        // parent; otherwise falls through to the existing (correct) rejection.
        // Enforce the transcript_id match first (mirrors the pivot arm at
        // 3572-3584) so a mismatched target still errors.
        if let HgvsVariant::Cds(c) = normalized {
            // `.is_special()` lives on `CdsPos`, not on `UncertainBoundary<CdsPos>`,
            // so reach through `.inner()` — the exact idiom normalize uses
            // (normalize/mod.rs:1993).
            let start_special = c
                .loc_edit
                .location
                .start
                .inner()
                .is_some_and(|p| p.is_special());
            let end_special = c
                .loc_edit
                .location
                .end
                .inner()
                .is_some_and(|p| p.is_special());
            if start_special || end_special {
                if let Some(acc) = normalized.accession() {
                    let input_tx = acc.transcript_accession();
                    if input_tx != transcript_id {
                        return Err(FerroError::UnsupportedProjection {
                            reason: format!(
                                "transcript_id mismatch: input is on {} but projection \
                                 requested against {}; transcript-coordinate inputs must \
                                 be projected against their own transcript",
                                input_tx, transcript_id,
                            ),
                        });
                    }
                }
                if let Some(result) = self.project_cds_terminus_to_parent(normalized) {
                    // `result?` propagates a genuine terminus-resolution error
                    // (parent known but its length lookup failed). Normalize the
                    // resolved terminus to match the raw pivot + harness normalize;
                    // on a normalize failure fall back to the un-normalized parent
                    // terminus (still a valid coordinate) rather than aborting the
                    // whole projection — the genomic axis degrades gracefully,
                    // via the same `normalize_or_fallback` helper (warn-logs the
                    // dropped error) that `reanchor_and_normalize_genomic` uses.
                    let raw = result?;
                    let genomic = self.normalize_or_fallback("genomic", raw);
                    return Ok(self.terminus_multiaxis_projection(
                        normalized,
                        transcript_id,
                        genomic,
                    ));
                }
                // No derivable parent (bare NM_/NR_) or cen/?/reversed -> fall
                // through; the direct-path gate / nc pivot rejects it as today.
            }
        }
        // Direct c.→p. path: a bare coding input (no genomic_context parent)
        // has no genome alignment to roundtrip through, but protein can be
        // predicted straight from the CDS (#498).
        if let HgvsVariant::Cds(c) = normalized {
            if c.accession.genomic_context.is_none() {
                return self.project_coding_direct(c, normalized, transcript_id, protein_allowed);
            }
        }
        // Direct n./r.→CDS→p. path: a bare non-coding (`n.`) or RNA (`r.`)
        // input likewise has no genome alignment. An `n.` base is a 1-based
        // transcript position; convert it to a CDS position via the
        // transcript's `cds_start` and run the same protein prediction the
        // coding path uses (#506).
        match normalized {
            HgvsVariant::Tx(t) if t.accession.genomic_context.is_none() => {
                return self.project_noncoding_direct(normalized, transcript_id, protein_allowed);
            }
            HgvsVariant::Rna(r) if r.accession.genomic_context.is_none() => {
                return self.project_noncoding_direct(normalized, transcript_id, protein_allowed);
            }
            _ => {}
        }
        // Track which g. variant feeds the downstream pipeline AND will
        // be reported in `VariantProjection.genomic`. For g. input the
        // two are the same; for c./n./r. input we project once and use
        // the projected form for both — the `.genomic` field is the
        // canonical g. representation of the variant, not the input
        // axis.
        let projected_genome: HgvsVariant = match normalized {
            HgvsVariant::Genome(_) => normalized.clone(),
            HgvsVariant::Cds(_) | HgvsVariant::Tx(_) | HgvsVariant::Rna(_) => {
                // Reject transcript_id mismatch up front: projecting a
                // c.-on-NM_FOO through NM_BAR's exons and back through
                // NM_FOO's would silently produce nonsensical results.
                if let Some(acc) = normalized.accession() {
                    let input_tx = acc.transcript_accession();
                    if input_tx != transcript_id {
                        return Err(FerroError::UnsupportedProjection {
                            reason: format!(
                                "transcript_id mismatch: input is on {} but projection \
                                 requested against {}; transcript-coordinate inputs must \
                                 be projected against their own transcript",
                                input_tx, transcript_id,
                            ),
                        });
                    }
                }
                // Pivot in the chromosome (NC_) frame: genome→CDS/protein
                // derivation below runs through cdot, which is NC-based. The
                // re-anchored (NG_/LRG_) form is the genomic *output* only and
                // would mis-map back through cdot (#480).
                let g = self.project_to_genomic_nc(normalized)?;
                match &g {
                    HgvsVariant::Genome(_) => g,
                    _ => {
                        // Defensive: project_to_genomic is documented to
                        // return Genome for these axes. If a future
                        // refactor changes that contract, surface a
                        // clear error rather than silently misprojecting.
                        return Err(FerroError::UnsupportedProjection {
                            reason: format!(
                                "project_to_genomic returned a non-Genome variant for {} input",
                                normalized.variant_type()
                            ),
                        });
                    }
                }
            }
            _ => {
                return Err(FerroError::UnsupportedProjection {
                    reason: format!(
                        "VariantProjector does not accept {} inputs",
                        normalized.variant_type()
                    ),
                });
            }
        };
        let genome_variant = match &projected_genome {
            HgvsVariant::Genome(g) => g.clone(),
            _ => unreachable!("projected_genome is always Genome by construction above"),
        };

        let edit = genome_variant
            .loc_edit
            .edit
            .inner()
            .cloned()
            .ok_or_else(|| FerroError::UnsupportedProjection {
                reason: "g. variant has no concrete edit".to_string(),
            })?;

        // Look up the transcript in the cdot mapper. Prefer the build the
        // *input* carries — an explicit `NC_*.10`/`.11`, a `genomic_context`
        // parent, or the `--assembly` override that `project_to_genomic_nc`
        // already used to pick the placement (#716). Re-deriving the build
        // solely from the projected NC_ accession loses that signal when the
        // pivot anchored onto a contig whose version the heuristic does not
        // recognize (it would fall back to cdot's primary view and reject or
        // misproject the NC-frame pivot). A build-agnostic NG/LRG-stamped pivot
        // must retain the placement-derived build used to compute its coordinates,
        // rather than falling back to the primary metadata view.
        let build_hint = self.build_hint_for_genomic_parent(normalized, &genome_variant.accession);
        let cdot_tx = match build_hint {
            Some(b) => self
                .projector
                .mapper()
                .cdot()
                .get_transcript_on_build(transcript_id, b),
            None => self.projector.mapper().cdot().get_transcript(transcript_id),
        }
        .ok_or_else(|| FerroError::ReferenceNotFound {
            id: transcript_id.to_string(),
        })?;
        let strand = cdot_tx.strand;
        let gene_symbol = cdot_tx.gene_name.clone();
        let cdot_protein = cdot_tx.protein.clone();
        let is_coding = cdot_tx.cds_start.is_some();

        // Extract start and end genomic positions from the variant interval.
        let g_start = genome_variant
            .loc_edit
            .location
            .start
            .inner()
            .cloned()
            .ok_or_else(|| FerroError::InvalidCoordinates {
                msg: "genomic interval start is unknown".to_string(),
            })?;
        let g_end = genome_variant
            .loc_edit
            .location
            .end
            .inner()
            .cloned()
            .ok_or_else(|| FerroError::InvalidCoordinates {
                msg: "genomic interval end is unknown".to_string(),
            })?;

        let mapper = self.projector.mapper();

        // Genomic extent of the transcript — used to short-circuit the
        // genome-to-CDS mapping when the variant is outside the transcript's
        // span. The cached primary-build side-table is consulted via
        // `transcript_genome_span_on_build`; for alt builds the span is
        // computed on demand against the alt-build exon table (#389).
        let (tx_genome_start, tx_genome_end) = match build_hint {
            Some(b) => mapper
                .cdot()
                .transcript_genome_span_on_build(transcript_id, b),
            None => mapper.cdot().transcript_genome_span(transcript_id),
        }
        .ok_or_else(|| FerroError::ReferenceNotFound {
            id: transcript_id.to_string(),
        })?;

        // #797 (multi-axis): a `c.*` poly-A input maps to a genome coordinate that
        // is outside the cdot exon span by construction (the post-transcriptional
        // poly-A tail has no genomic alignment; `project_to_genomic_nc` derives it
        // by a contiguous downstream walk). Re-deriving the coding axis from that
        // synthetic coordinate via genome→CDS would fail the span check below
        // (`TranscriptNotOverlapping`), so short-circuit: keep the input's own
        // coding form and report the walked genome coordinate as the genomic axis.
        // Only a `c.*` (CDS) input whose pivot lands past the span qualifies: the
        // poly-A tail fallback is keyed on a `c.*` 3'UTR endpoint
        // (`try_extend_polya_to_genome` self-gates on `p.utr3`), so it has no
        // meaning for `n.`/`r.` inputs. A genuine off-transcript `g.` input — or a
        // non-overlapping `n.`/`r.` input — must still raise
        // `TranscriptNotOverlapping` via the normal path below.
        //
        // Gate on ANY outside endpoint, not both: a boundary-spanning interval
        // like `c.*3_*4del` has one endpoint inside the stripped terminal exon
        // (the 3'UTR genomic core) and the other in the poly-A tail past the span.
        // Requiring BOTH outside would miss that case — `map_position` would then
        // reject the single outside (poly-A) endpoint as `TranscriptNotOverlapping`
        // even though `project_to_genomic_nc` already walked it. This is safe for
        // exactly this `c.` branch: `projected_genome` only ever holds an off-span
        // coordinate that `project_to_genomic_nc` produced via the `c.`-gated
        // poly-A walk (`cds_to_genome` otherwise yields an in-exon coordinate), so
        // an outside endpoint here is necessarily a validated poly-A endpoint —
        // `polya_multiaxis_projection` re-anchors that already-walked genome
        // coordinate rather than re-deriving anything from it.
        if matches!(normalized, HgvsVariant::Cds(_)) {
            let outside = |p: &GenomePos| p.base < tx_genome_start || p.base >= tx_genome_end;
            if outside(&g_start) || outside(&g_end) {
                if let Some(projection) = self.polya_multiaxis_projection(
                    normalized,
                    transcript_id,
                    &projected_genome,
                    gene_symbol.clone(),
                    // #972: gate the poly-A fallback's `coding` echo the same
                    // way the normal path gates `coding`/`protein`/`rna` below —
                    // `cdot_tx` is already resolved above, so reuse it rather
                    // than re-fetching inside the callee.
                    is_coding && cdot_tx.cds_start_incomplete,
                ) {
                    return Ok(projection);
                }
            }
        }

        // Helper: map one GenomePos → CdsPos, converting out-of-range errors.
        // `normalized.to_string()` is only consumed by the error message and
        // the happy path doesn't touch it; building it eagerly was ~2% of
        // SNP CPU per `fmt::write` self-time, so defer it to the moment we
        // actually construct a `TranscriptNotOverlapping` error.
        let map_position = |gp: &GenomePos| -> Result<(CdsPos, MappingInfo), FerroError> {
            if gp.base < tx_genome_start || gp.base >= tx_genome_end {
                return Err(FerroError::TranscriptNotOverlapping {
                    variant: normalized.to_string(),
                    transcript_id: transcript_id.to_string(),
                });
            }
            match mapper.genome_to_cds_on_build(transcript_id, gp, build_hint) {
                Ok(res) => {
                    // Sequence-aware correction (#644): when cdot reports the
                    // containing exon ungapped but the transcript and genome
                    // FASTAs genuinely differ by an indel, the naive arithmetic
                    // `res.variant` is off by the indel's size. Re-derive the
                    // CDS position from a local realignment of the exon's two
                    // sequences. A no-op (and unchanged behavior) when the
                    // sequences agree, the exon already carries a CIGAR, or the
                    // alignment is not confident enough to correct.
                    let corrected = self.correct_cds_for_exon_indel(
                        cdot_tx,
                        transcript_id,
                        &res.info,
                        gp,
                        &res.variant,
                    )?;
                    Ok((corrected, res.info))
                }
                Err(FerroError::InvalidCoordinates { .. })
                | Err(FerroError::ConversionError { .. }) => {
                    Err(FerroError::TranscriptNotOverlapping {
                        variant: normalized.to_string(),
                        transcript_id: transcript_id.to_string(),
                    })
                }
                Err(other) => Err(other),
            }
        };

        let (cds_start_raw, info_start) = map_position(&g_start)?;
        let (cds_end_raw, info_end) = map_position(&g_end)?;

        // On minus strand the start and end of the c. interval are swapped.
        let (cds_start, cds_end) = match strand {
            crate::reference::Strand::Plus => (cds_start_raw, cds_end_raw),
            crate::reference::Strand::Minus => (cds_end_raw, cds_start_raw),
            crate::reference::Strand::Unknown => {
                return Err(FerroError::UnsupportedProjection {
                    reason: format!(
                        "transcript {} has unknown strand; cannot project g. → c./n.",
                        transcript_id
                    ),
                });
            }
        };

        // Transform the edit for the transcript strand.
        let c_edit = transform_edit_for_strand(&edit, strand);

        // Build the c./n. HGVS variant returned in `VariantProjection.coding`.
        // Built bare-accession (no NC_* wrapper) here; the caller-visible
        // framing is applied at the end of this function by
        // `reframe_transcript_axis_from_input` (#1086), which re-stamps the
        // input's own `NC_`/`NG_` parent. Build-awareness for the parent-aware
        // caches goes through `cache_variant` below.
        let coding = if is_coding {
            let interval = CdsInterval::new(cds_start, cds_end);
            HgvsVariant::Cds(CdsVariant {
                accession: parse_accession(transcript_id),
                gene_symbol: gene_symbol.clone(),
                loc_edit: LocEdit::new(interval, c_edit.clone()),
            })
        } else {
            let tx_start = TxPos::new(cds_start.base);
            let tx_end = TxPos::new(cds_end.base);
            HgvsVariant::Tx(TxVariant {
                accession: parse_accession(transcript_id),
                gene_symbol: gene_symbol.clone(),
                loc_edit: LocEdit::new(TxInterval::new(tx_start, tx_end), c_edit.clone()),
            })
        };

        // Parallel "cache key" variant that stamps the projected g.
        // accession (NC_*.10 / NC_*.11) as `genomic_context`. Used only
        // for `cached_get_transcript_for_variant` and
        // `cached_ref_translation` so that:
        //   1. `parent_key_for` reads the build-bearing NC accession,
        //      partitioning the (transcript_id, parent) caches by
        //      build — NC_*.10 vs NC_*.11 inputs no longer collide
        //      under the same key.
        //   2. `MultiFastaProvider::get_transcript_for_variant` sees the
        //      NC parent and probes the matching cdot build first via
        //      `get_transcript_on_build`, so the cached `Transcript` and
        //      `RefProteinBundle` are built against the correct
        //      alignment.
        // The returned `coding` field is unaffected (#389 follow-up).
        let carrier = |context: Accession| {
            if is_coding {
                HgvsVariant::Cds(CdsVariant {
                    accession: parse_accession(transcript_id).with_genomic_context(context),
                    gene_symbol: gene_symbol.clone(),
                    loc_edit: LocEdit::new(CdsInterval::new(cds_start, cds_end), c_edit.clone()),
                })
            } else {
                HgvsVariant::Tx(TxVariant {
                    accession: parse_accession(transcript_id).with_genomic_context(context),
                    gene_symbol: gene_symbol.clone(),
                    loc_edit: LocEdit::new(
                        TxInterval::new(TxPos::new(cds_start.base), TxPos::new(cds_end.base)),
                        c_edit.clone(),
                    ),
                })
            }
        };
        let cache_variant = carrier(genome_variant.accession.clone());
        // Every sequence-derived axis, including protein, must fetch on the
        // build selected for this pivot. An NG/LRG parent does not itself encode
        // that build, so scope it to the selected placement's chromosome for
        // both transcript and translation cache keys.
        let axis_context =
            self.scope_context_to_build(genome_variant.accession.clone(), build_hint);
        let axis_carrier = if axis_context == genome_variant.accession {
            cache_variant.clone()
        } else {
            carrier(axis_context)
        };

        // Derive per-position flags from MappingInfo.
        let is_intronic = info_start.is_intronic || info_end.is_intronic;
        let is_utr = !is_intronic
            && (info_start.in_5utr || info_start.in_3utr || info_end.in_5utr || info_end.in_3utr);

        // Predict protein consequence for CDS variants. Shared with the
        // direct bare-NM_ c.→p. path (`project_coding_direct`) so both entry
        // points use identical CDS→protein logic (#498).
        let protein = self.predict_protein_consequence(
            transcript_id,
            cdot_protein,
            is_coding,
            is_intronic,
            is_utr,
            &c_edit,
            &cds_start,
            &cds_end,
            &axis_carrier,
            build_hint,
            protein_allowed,
        )?;

        let frameshift = frameshift_flag_from_consequence(&protein, &coding, || {
            crate::python_helpers::get_indel_length(&projected_genome)
        });

        // c↔n axis. For a coding transcript derive the n. form genome-free from
        // the resolved CDS positions (same edit, reframed coordinates);
        // best-effort — never fail the whole projection on an n.-derivation
        // edge. For a non-coding transcript `coding` already IS the n. (Tx)
        // form, so reuse it (forward-compatible: the non-coding full-projection
        // path is currently pinned unsupported — see
        // `tests/issue_328_projector_accepts_cnr.rs` — so this arm is not yet
        // reached, but carries the correct semantics for when it is).
        let (noncoding, noncoding_decline) = if is_coding {
            self.noncoding_axis_with_reason(
                &axis_carrier,
                build_hint,
                transcript_id,
                &cds_start,
                &cds_end,
                &c_edit,
                gene_symbol.clone(),
            )
        } else {
            (Some(coding.clone()), None)
        };

        // `.genomic` is the canonical g. *output*. For a g. input it is the
        // (normalized) input itself, emitted as-is. For a c./n./r. input it is
        // the chromosome-frame pivot re-anchored into an `NG_`/`LRG_` parent's
        // own frame (#480) — the derivation above already ran on the `NC_` pivot
        // (`genome_variant`), which must stay in the chromosome frame for cdot.
        // When the parent frame cannot be resolved (no placement, an endpoint
        // outside the placed span, or an uncertain endpoint) the genomic axis is
        // dropped to `None` rather than stamping the parent accession on a
        // chromosome coordinate (invalid HGVS): unlike the g.-only
        // `project_to_genomic`, this path returns a multi-axis projection, so
        // dropping the unframable genomic axis preserves the still-valid
        // coding/noncoding/protein axes (#655/#702, mirroring `frame_projection_owned`).
        let genomic = match normalized {
            HgvsVariant::Genome(_) => Some(projected_genome),
            _ => match projected_genome {
                // Re-anchor + genomic-frame renormalize (#737); decline degrades the
                // genomic axis to `None` so the other axes survive (#655/#702).
                HgvsVariant::Genome(gv) => self
                    .reanchor_and_normalize_genomic(gv, self.build_hint_for_variant(normalized))
                    .ok(),
                other => Some(other),
            },
        };

        // Predicted RNA consequence (#485): derived best-effort from the c. form
        // and the transcript sequence; `None` when not representable, or when
        // the record the lookup returns is from another build than this
        // projection ran on (the same check the `n.` axis makes above).
        let rna = self
            .cached_get_transcript_for_variant(&axis_carrier, transcript_id)
            .ok()
            .filter(|tx| {
                Self::require_transcript_on_build(build_hint, tx, transcript_id, "predict r.")
                    .map_err(|e| log::trace!("predicted r. withheld: {e}"))
                    .is_ok()
            })
            .and_then(|tx| crate::project::rna::predict_rna(&coding, &tx));
        // `coding` carries the bare transcript accession plus a synthesized gene
        // symbol; re-frame the predicted `r.` under the input's parent (the
        // `NG_(NM_)` genomic context) so the RNA axis matches the input framing
        // rather than dropping the parent and substituting a gene symbol (#693).
        let rna = Self::reframe_rna_from_input(rna, normalized);

        // #972: a transcript with an incomplete 5' CDS (Ensembl `cds_start_NF`)
        // has no confirmed ATG initiation codon, so `c.1`/`p.1` are undefined —
        // HGVS does not recommend describing a variant on the coding/protein
        // axis for such a transcript (only genomic/`n.` positions are
        // well-defined). `rna` numbering is CDS-relative for a coding
        // transcript (identical to `c.`, per `project::rna`'s module doc), so
        // the `r.` prediction derived from `coding` a few lines up inherits the
        // same problem and is gated alongside `coding`/`protein`. Decline all
        // three here, after every other axis (including the `noncoding`
        // derivation above, which legitimately still needs the
        // internally-computed `coding` value) has already been derived —
        // `.genomic`/`.noncoding` are untouched.
        let (coding, protein, rna) = if is_coding && cdot_tx.cds_start_incomplete {
            (None, None, None)
        } else {
            (Some(coding), protein, rna)
        };

        // #1086: `coding`/`noncoding` were built on the bare transcript
        // accession, dropping any `NC_`/`NG_` parent the input supplied — which
        // for an intronic position yields the spec's literal "not correct" form
        // (`refseq.md:47-49`). Carry the input's framing onto both axes.
        let coding = Self::reframe_transcript_axis_from_input(coding, normalized);
        let noncoding = Self::reframe_transcript_axis_from_input(noncoding, normalized);

        Ok(VariantProjection {
            normalization_warnings: Vec::new(),
            axis_decline_reasons: AxisDeclineReasons {
                noncoding: noncoding_decline,
                ..Default::default()
            },
            genomic,
            coding,
            noncoding,
            protein,
            rna,
            transcript_id: transcript_id.to_string(),
            gene_symbol,
            is_frameshift: frameshift,
            is_intronic,
            is_utr,
            affects_init: edit_reaches_initiation_codon(&c_edit, &cds_start, &cds_end, is_intronic),
        })
    }

    /// Build the multi-axis projection for a `c.*` poly-A input whose genome
    /// pivot lands outside the cdot exon span (#797).
    ///
    /// The post-transcriptional poly-A tail has no genomic alignment, so the
    /// synthetic genome coordinate produced by `project_to_genomic_nc`'s
    /// contiguous downstream walk cannot be re-derived back to a CDS position via
    /// the normal genome→CDS path (it would be rejected as
    /// `TranscriptNotOverlapping`). The coding axis is therefore the input's own
    /// form (retaining the input's framing, #1086), and the genomic axis is the
    /// re-anchored walked coordinate. A `c.*` 3'UTR/poly-A position has no protein consequence, so
    /// `protein`/`rna`/`noncoding` are `None` (best-effort: nothing to derive
    /// from a position with no genomic exon context).
    ///
    /// Returns `None` (so the caller falls through to the normal path, which
    /// raises the canonical decline) when the input is not a `c.*` (CDS)
    /// variant or when the genomic axis cannot be re-anchored into the
    /// parent frame — never stamping a chromosome coordinate under a parent
    /// accession (invalid HGVS).
    ///
    /// `cds_start_incomplete` (#972): the caller already knows whether this
    /// transcript has an incomplete 5' CDS (Ensembl `cds_start_NF`) from the
    /// `cdot_tx` it resolved before reaching the poly-A short-circuit, so it
    /// is passed in rather than re-derived here. A `c.*` position is (by
    /// definition) downstream of the CDS, but the "no confirmed ATG" problem
    /// is a property of the transcript's coding frame as a whole, not of
    /// where in it a given position falls — so `coding` (the input's own `c.`
    /// form, echoed below) is gated to `None` exactly like the three other
    /// "build coding" sites in this file. `protein`/`rna`/`noncoding` are
    /// already `None` on this path regardless (a poly-A position has no
    /// protein consequence and no genomic exon context to predict `r.` from).
    fn polya_multiaxis_projection(
        &self,
        normalized: &HgvsVariant,
        transcript_id: &str,
        projected_genome: &HgvsVariant,
        gene_symbol: Option<String>,
        cds_start_incomplete: bool,
    ) -> Option<VariantProjection> {
        // The coding axis is the input's own form, carrying the input's own
        // framing — matching how `coding` is reported on the normal path
        // (#1086: that path used to render bare and now preserves the caller's
        // `NC_`/`NG_` parent, so this echo follows it). Retaining the parent
        // also keeps this axis in the same reference frame as the `genomic`
        // axis reported alongside it below. Only `c.*` (CDS) inputs qualify for
        // the poly-A fallback (the caller gates on `HgvsVariant::Cds`);
        // `n.`/`r.` inputs have no poly-A 3'UTR endpoint and must fall through
        // to the canonical `TranscriptNotOverlapping` decline.
        let coding = match normalized {
            HgvsVariant::Cds(c) if !cds_start_incomplete => {
                Self::reframe_transcript_axis_from_input(
                    Some(HgvsVariant::Cds(c.clone())),
                    normalized,
                )
            }
            HgvsVariant::Cds(_) => None,
            _ => return None,
        };

        // Re-anchor the walked genome coordinate into the parent's own frame, or
        // drop the genomic axis if it cannot be framed (rather than emit a
        // chromosome coordinate under the parent accession; mirrors the normal
        // path's #655/#702 handling).
        let genomic = match projected_genome {
            HgvsVariant::Genome(gv) => self
                .reanchor_and_normalize_genomic(gv.clone(), self.build_hint_for_variant(normalized))
                .ok(),
            _ => return None,
        };

        Some(VariantProjection {
            normalization_warnings: Vec::new(),
            axis_decline_reasons: AxisDeclineReasons::default(),
            genomic,
            coding,
            noncoding: None,
            protein: None,
            rna: None,
            transcript_id: transcript_id.to_string(),
            gene_symbol,
            is_frameshift: false,
            is_intronic: false,
            // A `c.*` poly-A position is in the 3'UTR (its post-transcriptional
            // extension), so flag the UTR axis.
            is_utr: true,
            affects_init: false,
        })
    }

    /// Genomic-only projection for a whole-arm terminus (pter/qter) `c.` input
    /// whose parent genome frame IS resolvable (#887). Mirrors
    /// `polya_multiaxis_projection`'s shape: echo the input's own coding form
    /// (framing included, #1086), no protein/noncoding/rna axis (a whole-arm
    /// marker does not round-trip through cdot). `genomic` is the
    /// already-normalized parent-frame
    /// (NG_/LRG_) coordinate.
    ///
    /// #972: this site is reached from the top of `project_single_inner`,
    /// *before* that function resolves its own `cdot_tx` (the special-terminus
    /// branch runs ahead of the normal cdot fetch), so — unlike
    /// `polya_multiaxis_projection`, whose caller already has a `cdot_tx` to
    /// hand — `cds_start_incomplete` is looked up here directly, cdot-first
    /// with a provider fallback (the same two-tier lookup
    /// `project_coding_direct`/`project_noncoding_direct` use). A whole-arm
    /// terminus is a `c.` (CDS) input, so the same "no confirmed ATG" gate
    /// applies: `coding` is declined for a `cds_start_NF` transcript exactly
    /// like the other three "build coding" sites. `gene_symbol` is read
    /// straight from the input regardless of the gate (mirrors the other
    /// sites, which report gene metadata independent of whether `coding` is
    /// declined).
    fn terminus_multiaxis_projection(
        &self,
        normalized: &HgvsVariant,
        transcript_id: &str,
        genomic: HgvsVariant,
    ) -> VariantProjection {
        let cds_start_incomplete =
            match self.projector.mapper().cdot().get_transcript(transcript_id) {
                Some(t) => t.cds_start_incomplete,
                None => self
                    .cached_get_transcript_for_variant(normalized, transcript_id)
                    .map(|tx| tx.cds_start_incomplete)
                    .unwrap_or(false),
            };

        let gene_symbol = match normalized {
            HgvsVariant::Cds(c) => c.gene_symbol.clone(),
            _ => None,
        };
        // As on the poly-A echo above, the coding axis carries the input's own
        // framing (#1086). A whole-arm terminus makes that mandatory rather
        // than merely consistent: `pter`/`qter` are genomic-frame landmarks
        // that `project_cds_terminus_to_parent` can only resolve *because* a
        // parent reference was supplied, so a bare `NM_…:c.pterdel` would name
        // a position its own stated reference cannot locate.
        let coding = match normalized {
            HgvsVariant::Cds(c) if !cds_start_incomplete => {
                Self::reframe_transcript_axis_from_input(
                    Some(HgvsVariant::Cds(c.clone())),
                    normalized,
                )
            }
            _ => None,
        };
        VariantProjection {
            normalization_warnings: Vec::new(),
            axis_decline_reasons: AxisDeclineReasons::default(),
            genomic: Some(genomic),
            coding,
            noncoding: None,
            protein: None,
            rna: None,
            transcript_id: transcript_id.to_string(),
            gene_symbol,
            is_frameshift: false,
            is_intronic: false,
            // A whole-arm terminus is not a canonical UTR position.
            is_utr: false,
            affects_init: false,
        }
    }
}

/// The part of a declining error that explains the **user's variant**, ready to
/// be recorded as an axis decline reason — or `None` when the error explains
/// something else and the generic wording is the more honest answer.
///
/// Two filters, both about not misleading the reader of a
/// `status: unavailable` record (#1198):
///
/// 1. **The `FerroError` class label is dropped.** `Display` prefixes a class
///    (`Invalid coordinates: …`). That label is right when the error is reported
///    as a failure, but wrong here: `NM_004006.3:c.-238` is a perfectly valid
///    `c.` coordinate, and calling it invalid beside `status: unavailable`
///    asserts two contradictory things about one record. Only the message body
///    — the part that actually describes the variant — is kept.
/// 2. **Errors about the reference data are not recorded at all.**
///    `ConversionError { msg: "Transcript has no CDS" }` (reachable when cdot
///    calls a transcript coding but the provider's record carries no
///    `cds_start`) is a fact about the reference installation, not the variant —
///    the same rule that excludes a transcript-fetch failure. Answering "why is
///    there no `n.` form?" with internal conversion jargon would replace one
///    unhelpful string with a differently unhelpful one.
///
/// Anything not matched falls back to the generic wording, which is the safe
/// default: a new derivation error is not surfaced until someone has judged its
/// message fit for a user to read.
fn variant_decline_explanation(e: &FerroError) -> Option<String> {
    match e {
        // The #1193 out-of-transcript refusal: names the refused position, the
        // transcript, and the rule. The one message here written for a user.
        FerroError::InvalidCoordinates { msg } => Some(msg.clone()),
        _ => None,
    }
}

/// Compute a representative 1-based genomic position for a non-coding
/// (n.) or RNA (r.) transcript coordinate, suitable for seeding
/// `Projector::project`'s stab query.
///
/// - For "simple" exonic positions (`offset.is_none() && !star_marker &&
///   base >= 1`), the exact `tx_to_genome` mapping is returned.
/// - For intronic (`offset.is_some()`), `*`-marked (`star_marker`), or
///   non-positive `base`, the conversion is best-effort: the
///   transcript's first-exon genome_start is returned. The stab query
///   at that position still lands inside the transcript, and the
///   per-transcript projection downstream re-derives the precise
///   coordinate. Falling back here keeps the fan-out path lenient for
///   inputs the precise tx-to-genome path can't resolve (which is also
///   what `project_to_genomic` itself rejects elsewhere for intronic
///   non-coding offsets).
///
/// `star_marker` is deliberately axis-neutral: it is `RnaPos.utr3` on the `r.`
/// axis and `TxPos.downstream` on the `n.` axis. The two mean different things
/// about the sequence — `r.*N` is the 3'UTR, `n.*N` is past the transcript end —
/// but they answer this function's only question identically, namely "is this a
/// position `tx_to_genome` can resolve directly?", to which both say no. Naming
/// the parameter `utr3` was how the `n.` caller came to pass a hard-coded
/// `false` and seed `n.*5` at the coordinate of `n.5`.
fn nr_representative_genome_pos(
    cdot_tx: &CdotTranscript,
    base: i64,
    offset: Option<i64>,
    star_marker: bool,
) -> Result<u64, FerroError> {
    if offset.is_some() || star_marker || base < 1 {
        return cdot_tx
            .exons
            .first()
            .map(|e| e[0])
            .ok_or_else(|| FerroError::InvalidCoordinates {
                msg: "transcript has no exons; cannot derive stab position".to_string(),
            });
    }
    let tx_pos_0based = (base - 1) as u64;
    cdot_tx
        .tx_to_genome(tx_pos_0based)
        .ok_or_else(|| FerroError::InvalidCoordinates {
            msg: format!(
                "tx position {} not in any exon of {} (cannot derive stab position)",
                base, cdot_tx.contig
            ),
        })
}

/// Why `variant`'s genomic form cannot be reported: it is an insertion whose
/// anchor positions are not a flanking pair (#1264). `None` when it is fine.
///
/// Wraps the well-formedness predicate
/// [`crate::hgvs::variant::non_flanking_genomic_insertion_anchor`] with the
/// explanation that fits *this* caller: on the projection path the anchors were
/// adjacent on the transcript and stopped being adjacent when they were mapped.
///
/// There is no repair, which is why callers decline rather than adjust: the
/// insertion could attach to the 3' end of the upstream exon or the 5' end of
/// the downstream one, and those are two *different* genomic variants. HGVS has
/// no spelling for "at the junction".
fn non_flanking_insertion_reason(variant: &HgvsVariant) -> Option<String> {
    let (start, end) = crate::hgvs::variant::non_flanking_genomic_insertion_anchor(variant)?;
    Some(format!(
        "the insertion's anchor positions are adjacent on the transcript but map to \
         non-adjacent genomic positions {start} and {end} (they straddle an intron), and an \
         insertion anchor MUST be two flanking positions per DNA/insertion.md:15, so this \
         variant has no genomic representation"
    ))
}

/// Resolve an [`UncertainBoundary<T>`] to an owned `T`, distinguishing the two
/// `None` returns of [`UncertainBoundary::inner`]:
///   - `Single(Mu::Unknown)` (parsed `?` sentinel) → [`FerroError::UnsupportedProjection`]
///   - `Range { .. }`        (parsed `(a_b)` range) → [`FerroError::InvalidCoordinates`]
///
/// Without this split, a parsed `c.?` slips through as `InvalidCoordinates` and
/// contradicts the documented projection contract. Shared by both projection
/// entry points — `project_to_genomic` (genome-pivot path) and
/// `project_coding_direct` (direct bare-NM_ path) — so they classify `?` vs.
/// ranges identically.
fn resolve_uncertain_boundary<T: Copy>(
    boundary: &crate::hgvs::interval::UncertainBoundary<T>,
    coord_label: &str,
    end_label: &str,
) -> Result<T, FerroError> {
    use crate::hgvs::interval::UncertainBoundary;
    use crate::hgvs::uncertainty::Mu;
    match boundary {
        UncertainBoundary::Single(Mu::Certain(t) | Mu::Uncertain(t)) => Ok(*t),
        UncertainBoundary::Single(Mu::Unknown) => Err(FerroError::UnsupportedProjection {
            reason: format!("cannot resolve unknown position (`?`) at {coord_label} {end_label}"),
        }),
        UncertainBoundary::Range { .. } => Err(FerroError::InvalidCoordinates {
            msg: format!("{coord_label} interval {end_label} is a range"),
        }),
    }
}

/// Split a transcript accession into its version-stripped base and version:
/// `"NM_000532.5" → ("NM_000532", Some(5))`, `"NM_000532" → ("NM_000532", None)`.
fn split_accession_version(id: &str) -> (AccessionIdentity<'_>, Option<u32>) {
    if let Some(parts) = ensembl_par_y_base_version(id) {
        return parts;
    }
    match id.rsplit_once('.') {
        Some((base, ver)) if !ver.is_empty() && ver.bytes().all(|b| b.is_ascii_digit()) => {
            (AccessionIdentity::Legacy(base), ver.parse::<u32>().ok())
        }
        _ => (AccessionIdentity::Legacy(id), None),
    }
}

/// Whether a transcript id is a *predicted* RefSeq model (`XM_`/`XR_`), as
/// opposed to a curated `NM_`/`NR_` transcript.
fn is_predicted_model(id: &str) -> bool {
    id.starts_with("XM_") || id.starts_with("XR_")
}

/// Whether `id` names a transcript reading frame (RefSeq `NM_`/`NR_`/`XM_`/`XR_`
/// or Ensembl `ENST`), gating the #785 silent version-substitution refusal to
/// genuine transcript versions. Mirrors the normalizer's predicate of the same
/// name: a genomic/gene reference (`NG_`/`NC_`/`NW_`, `ENSG`) is *not* a
/// transcript version and must not be gated as one (e.g. an unrewritten
/// `NG_(GENE):c.…` selector).
fn is_transcript_accession(id: &str) -> bool {
    id.starts_with("NM_")
        || id.starts_with("NR_")
        || id.starts_with("XM_")
        || id.starts_with("XR_")
        || id.starts_with("ENST")
}

/// The source database an accession comes from, used to scope transcript-set
/// enumeration to the input's own source (#933).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ReferenceSource {
    /// RefSeq / GenBank (`NC_`, `NG_`, `NM_`, `NR_`, `XM_`, `XR_`, …).
    RefSeq,
    /// Ensembl (`ENSG`, `ENST`, `ENSP`, and species-qualified variants).
    Ensembl,
}

impl ReferenceSource {
    /// Classify a rendered accession/transcript id by its prefix, using the
    /// **same** predicate the input path applies (`Accession::is_ensembl_prefix`)
    /// so the two classifications cannot drift: extract the id's leading
    /// ASCII-letter run (`ENST00000375549.8` → `ENST`, `NM_000249.4` → `NM`) and
    /// test it against the strict Ensembl `ENS<species><feature>` stable-id shape.
    /// Everything else is RefSeq.
    fn of(id: &str) -> Self {
        let prefix: String = id.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
        if crate::hgvs::variant::Accession::is_ensembl_prefix(&prefix) {
            ReferenceSource::Ensembl
        } else {
            ReferenceSource::RefSeq
        }
    }
}

/// Apply the `project_*_all` enumeration policy (#656) to a priority-ordered
/// list of overlapping transcript ids:
///
/// 0. **Source scoping (#933)** — enumerate only transcripts from the *input's
///    own* source database (`input_source`). A RefSeq/genomic input never fans
///    out onto Ensembl transcripts, and an Ensembl input never fans out onto
///    RefSeq. This extends the #656 "enumerate the oracle's set" principle to
///    the source dimension: provisioning Ensembl into the reference must not
///    make a RefSeq-anchored input suddenly gain `ENST`/`ENSP` consequences the
///    RefSeq-centric comparator can never produce (and vice-versa). Before any
///    Ensembl transcripts exist in the reference this filter is a no-op.
/// 1. **Collapse superseded versions** — keep only the highest version per base
///    accession (drop `NM_000532.4` when `NM_000532.5` overlaps the same locus).
/// 2. **Prefer curated transcripts** — drop predicted `XM_`/`XR_` models when a
///    curated `NM_`/`NR_` transcript also covers the locus (matching mutalyzer's
///    curated set), but keep predicted models when they are the *sole* coverage,
///    so a locus a predicted model would have covered never returns empty.
///
/// Input order (clinical priority) is preserved among the kept ids.
pub(crate) fn select_enumerated_transcript_ids<'a>(
    ids: &[&'a str],
    input_source: ReferenceSource,
) -> Vec<&'a str> {
    use std::collections::HashMap;
    // 0. Source scoping: keep only ids from the input's own source database.
    let ids: Vec<&'a str> = ids
        .iter()
        .copied()
        .filter(|id| ReferenceSource::of(id) == input_source)
        .collect();
    let ids = ids.as_slice();
    // 1. Highest version seen per base accession.
    let mut max_ver: HashMap<AccessionIdentity<'_>, u32> = HashMap::new();
    for id in ids {
        let (base, ver) = split_accession_version(id);
        if let Some(v) = ver {
            max_ver
                .entry(base)
                .and_modify(|m| *m = (*m).max(v))
                .or_insert(v);
        }
    }
    let highest: Vec<&str> = ids
        .iter()
        .copied()
        .filter(|id| {
            let (base, ver) = split_accession_version(id);
            match ver {
                Some(v) => max_ver.get(&base) == Some(&v),
                // A bare (unversioned) accession is superseded by any versioned
                // form of the same base; keep it only when no versioned id for
                // that base was seen.
                None => !max_ver.contains_key(&base),
            }
        })
        .collect();
    // 2. Curated-preferred, never-empty.
    if highest.iter().any(|id| !is_predicted_model(id)) {
        highest
            .into_iter()
            .filter(|id| !is_predicted_model(id))
            .collect()
    } else {
        highest
    }
}

#[cfg(test)]
mod enumeration_policy_tests {
    use super::{select_enumerated_transcript_ids, ReferenceSource};

    #[test]
    fn issue_2352_par_y_enumeration_keeps_highest_numeric_version_per_twin() {
        let ids = [
            "ENST00000000001.2_PAR_Y",
            "ENST00000000001.1",
            "ENST00000000001_PAR_Y",
            "ENST00000000001.10_PAR_Y",
            "ENST00000000001.100",
            "ENST00000000001",
            "NM_000088.3",
        ];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::Ensembl),
            vec!["ENST00000000001.10_PAR_Y", "ENST00000000001.100"]
        );
    }

    #[test]
    fn issue_2352_par_y_phase3_enumeration_separates_recognized_and_opaque_identities() {
        let ids = [
            "ENST00000000001.2_PAR_Y",
            "ENST00000000001_PAR_Y.99",
            "ENST00000000001.1_PAR_Y",
            "ENST00000000001_PAR_Y.100",
            "ENST00000000001_PAR_Y",
        ];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::Ensembl),
            vec!["ENST00000000001.2_PAR_Y", "ENST00000000001_PAR_Y.100"]
        );
    }

    #[test]
    fn collapses_superseded_versions() {
        // The #656 example: both versions of two transcripts → keep the highest.
        let ids = [
            "NM_000532.4",
            "NM_000532.5",
            "NM_001178014.1",
            "NM_001178014.2",
        ];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::RefSeq),
            vec!["NM_000532.5", "NM_001178014.2"]
        );
    }

    #[test]
    fn drops_predicted_models_when_curated_present() {
        let ids = ["NM_000532.5", "XM_011512873.2", "XM_005247508.1"];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::RefSeq),
            vec!["NM_000532.5"]
        );
    }

    #[test]
    fn keeps_predicted_models_when_sole_coverage() {
        // No curated transcript overlaps → keep predicted models (never empty).
        let ids = ["XM_005247508.1", "XM_011512873.2"];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::RefSeq),
            vec!["XM_005247508.1", "XM_011512873.2"]
        );
    }

    #[test]
    fn collapses_predicted_versions_then_drops_when_curated_present() {
        let ids = ["NM_000532.5", "XM_011512873.1", "XM_011512873.2"];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::RefSeq),
            vec!["NM_000532.5"]
        );
    }

    #[test]
    fn preserves_priority_order_among_kept() {
        let ids = ["NM_B.1", "NM_A.2", "NM_A.1"];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::RefSeq),
            vec!["NM_B.1", "NM_A.2"]
        );
    }

    // #933 source scoping: a RefSeq/genomic input never fans out onto Ensembl
    // transcripts that overlap the same locus — the ENST/ENSP ids are dropped
    // before the version/curated policy.
    #[test]
    fn refseq_input_drops_overlapping_ensembl_transcripts() {
        let ids = [
            "NM_000249.4",
            "ENST00000231790.8",
            "NR_999999.1",
            "ENSP00000231790.3",
        ];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::RefSeq),
            vec!["NM_000249.4", "NR_999999.1"]
        );
    }

    // #933 source scoping: an Ensembl input enumerates only Ensembl transcripts;
    // the co-located RefSeq ids are dropped.
    #[test]
    fn ensembl_input_drops_overlapping_refseq_transcripts() {
        let ids = ["NM_000249.4", "ENST00000231790.8", "ENST00000375549.8"];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::Ensembl),
            vec!["ENST00000231790.8", "ENST00000375549.8"]
        );
    }

    // #933: source scoping composes with the version-collapse policy within the
    // kept source (highest Ensembl version wins; RefSeq dropped for an Ensembl
    // input).
    #[test]
    fn source_scoping_composes_with_version_collapse() {
        let ids = ["ENST00000375549.7", "ENST00000375549.8", "NM_000249.4"];
        assert_eq!(
            select_enumerated_transcript_ids(&ids, ReferenceSource::Ensembl),
            vec!["ENST00000375549.8"]
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::cdot::{CdotMapper, CdotTranscript};
    use crate::data::projection::Projector;
    use crate::hgvs::variant::{Accession, AllelePhase, AlleleVariant};
    use crate::reference::mock::MockProvider;
    use crate::reference::transcript::{Exon, ManeStatus, Strand as TxStrand, Transcript};
    use crate::reference::Strand as ProvStrand;
    use std::sync::OnceLock;

    mod issue_2352_review_regressions {
        use super::*;
        use crate::reference::provider::GenomicPlacement;
        use crate::reference::transcript::GenomeBuild;

        const BARE: &str = "ENST00000000001_PAR_Y";
        const TX: &str = "ENST00000000001.2_PAR_Y";
        const RAW_TX: &str = "ENST00000000001.02_PAR_Y";
        const PROTEIN: &str = "ENSP00000000001.2_PAR_Y";
        const RAW_PROTEIN: &str = "ENSP00000000001.02_PAR_Y";
        const PARENT: &str = "NG_000999.1";

        fn transcript(protein: Option<&str>) -> Transcript {
            let mut tx = Transcript::new(
                TX.to_string(),
                None,
                TxStrand::Plus,
                Some("ATGCGCTAA".to_string()),
                Some(1),
                Some(9),
                vec![Exon::with_genomic(1, 1, 9, 1000, 1008)],
                Some("NC_000001.10".to_string()),
                Some(1000),
                Some(1008),
                GenomeBuild::GRCh37,
                ManeStatus::None,
                None,
                None,
            );
            tx.protein_id = protein.map(str::to_string);
            tx
        }

        fn ng_projector(unsafe_primary: bool) -> VariantProjector<MockProvider> {
            let mut records = serde_json::Map::new();
            for (build, contig, start, id) in [
                (
                    "GRCh38",
                    "NC_000001.11",
                    1999,
                    if unsafe_primary { RAW_TX } else { TX },
                ),
                (
                    "GRCh37",
                    "NC_000001.10",
                    999,
                    if unsafe_primary { TX } else { RAW_TX },
                ),
            ] {
                records.insert(
                    id.to_string(),
                    serde_json::json!({
                        "start_codon": 0, "stop_codon": 9, "protein": PROTEIN,
                        "genome_builds": {
                            (build): {
                                "contig": contig, "strand": "+",
                                "exons": [[start, start + 9, 1, 1, 9, "M9"]]
                            }
                        }
                    }),
                );
            }
            let json = serde_json::json!({"transcripts": records}).to_string();
            let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
            for (build, expected) in [
                ("GRCh38", if unsafe_primary { RAW_TX } else { TX }),
                ("GRCh37", if unsafe_primary { TX } else { RAW_TX }),
            ] {
                let (key, _) = cdot.get_transcript_on_build_with_key(BARE, build).unwrap();
                assert_eq!(key, expected, "fixture must distinguish {build}'s raw key");
            }
            let mut provider = MockProvider::new();
            provider.add_transcript(transcript(Some(PROTEIN)));
            provider.add_genomic_placement(
                PARENT,
                GenomicPlacement {
                    nc: parse_accession("NC_000001.10"),
                    parent_start: 1,
                    nc_start: 1000,
                    nc_end: 1008,
                    strand: TxStrand::Plus,
                    gaps: Vec::new(),
                },
            );
            provider.add_genomic_sequence(PARENT, "ATGCGCTAA");
            provider.add_genomic_sequence("NC_000001.10", format!("{}ATGCGCTAA", "N".repeat(999)));
            VariantProjector::new(Projector::new(cdot), provider)
        }

        /// `ng_projector(false)` (GRCh37's key is padded) plus a safely named
        /// transcript overlapping the same GRCh37 locus.
        fn ng_projector_with_neighbour() -> VariantProjector<MockProvider> {
            const NEIGHBOUR: &str = "ENST00000000002.1";
            let base = ng_projector(false);
            let mut records = serde_json::Map::new();
            for (build, contig, start, id) in [
                ("GRCh38", "NC_000001.11", 1999, TX),
                ("GRCh37", "NC_000001.10", 999, RAW_TX),
                ("GRCh37", "NC_000001.10", 999, NEIGHBOUR),
            ] {
                records.insert(
                    id.to_string(),
                    serde_json::json!({
                        "start_codon": 0, "stop_codon": 9, "protein": PROTEIN,
                        "genome_builds": {
                            (build): {
                                "contig": contig, "strand": "+",
                                "exons": [[start, start + 9, 1, 1, 9, "M9"]]
                            }
                        }
                    }),
                );
            }
            let json = serde_json::json!({"transcripts": records}).to_string();
            let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
            VariantProjector::new(Projector::new(cdot), base.provider.clone())
        }

        /// The source transcript's identity refusal from the c.→g. pivot is the
        /// fan-out's answer, not an empty result after another candidate fails.
        #[test]
        fn ng_fanout_returns_the_source_identity_refusal() {
            let vp = ng_projector_with_neighbour();
            let input = crate::parse_hgvs(&format!("{PARENT}({BARE}):c.4C>A")).unwrap();
            assert_transcript_decline(vp.project_variant_all(&input).unwrap_err());
        }

        fn assert_transcript_decline(error: FerroError) {
            let FerroError::UnsupportedProjection { reason } = error else {
                panic!("expected transcript identity refusal, got {error:?}");
            };
            assert!(
                reason.starts_with(PAR_Y_IDENTITY_DECLINE_PREFIX),
                "{reason}"
            );
            assert!(reason.contains(RAW_TX), "{reason}");
            assert!(reason.contains(TX), "{reason}");
        }

        #[rstest::rstest]
        fn ng_preflight_validates_the_placement_selected_build(
            #[values(false, true)] unsafe_primary: bool,
        ) {
            let vp = ng_projector(unsafe_primary);
            let input = crate::parse_hgvs(&format!("{PARENT}({BARE}):c.4C>A")).unwrap();
            // Only GRCh37 is placed. No assembly override or accession build can
            // explain the alternate-build choice: it must come from the placement.
            assert_eq!(vp.assembly_override, None);
            assert_eq!(vp.infer_input_build(&input), None);
            let preflight = vp.projection_identity_preflight(&input, BARE);
            if unsafe_primary {
                assert_eq!(preflight.unwrap(), None);
            } else {
                assert_transcript_decline(preflight.unwrap_err());
            }
        }

        #[rstest::rstest]
        fn review_round2_genomic_only_validates_selected_raw_cdot_identity(
            #[values(false, true)] unsafe_primary: bool,
            #[values(false, true)] normalize: bool,
            #[values("c.4C>A", "n.4C>A", "r.4c>a")] edit: &str,
            #[values(PARENT, "NC_000001.10")] parent: &str,
        ) {
            let vp = ng_projector(unsafe_primary);
            let input = crate::parse_hgvs(&format!("{parent}({BARE}):{edit}")).unwrap();
            let result = if normalize {
                vp.project_to_genomic_normalized(&input)
            } else {
                vp.project_to_genomic(&input)
            };
            if unsafe_primary {
                let position = if parent == PARENT { 4 } else { 1003 };
                assert_eq!(
                    result.unwrap().to_string(),
                    format!("{parent}:g.{position}C>A")
                );
            } else {
                assert_transcript_decline(result.unwrap_err());
            }
        }

        #[rstest::rstest]
        fn ng_public_projection_uses_the_placement_selected_build(
            #[values(false, true)] unsafe_primary: bool,
        ) {
            let vp = ng_projector(unsafe_primary);
            let input = crate::parse_hgvs(&format!("{PARENT}({BARE}):c.4C>A")).unwrap();
            if unsafe_primary {
                let result = vp.project_normalized(&input, BARE).unwrap();
                assert_eq!(result.transcript_id, BARE);
                for (axis, expected) in [
                    (&result.genomic, format!("{PARENT}:g.4C>A")),
                    (&result.coding, format!("{PARENT}({BARE}):c.4C>A")),
                    (&result.noncoding, format!("{PARENT}({BARE}):n.4C>A")),
                    (&result.rna, format!("{PARENT}({BARE}):r.(4c>a)")),
                    (&result.protein, format!("{PROTEIN}:p.(Arg2Ser)")),
                ] {
                    assert_eq!(axis.as_ref().map(ToString::to_string), Some(expected));
                }
                assert!(!result.is_frameshift);
                assert!(!result.is_intronic);
                assert!(!result.is_utr);
                assert!(!result.affects_init);
            } else {
                assert_transcript_decline(vp.project_normalized(&input, BARE).unwrap_err());
            }
        }

        #[rstest::rstest]
        fn ng_preflight_keeps_bare_and_explicit_assembly_build_contracts(
            #[values(false, true)] unsafe_primary: bool,
            #[values(false, true)] bare: bool,
        ) {
            let assembly = if bare { "GRCh37" } else { "GRCh38" };
            let vp = ng_projector(unsafe_primary).with_assembly(Some(assembly));
            let text = if bare {
                format!("{BARE}:c.4C>A")
            } else {
                format!("{PARENT}({BARE}):c.4C>A")
            };
            let input = crate::parse_hgvs(&text).unwrap();
            let result = vp.projection_identity_preflight(&input, BARE);
            if unsafe_primary {
                assert_transcript_decline(result.unwrap_err());
            } else {
                assert_eq!(result.unwrap(), None);
            }
        }

        mod source_build {
            use super::*;

            const SEQ37: &str = "ATGCGCAAAGGGTAA";
            const SEQ38: &str = "ATGCCTAAAGGGTAA";
            const NC37: &str = "NC_000001.10";
            const NC38: &str = "NC_000001.11";
            const P37: &str = "ENSP00000000001.37_PAR_Y";
            const P38: &str = "ENSP00000000001.38_PAR_Y";
            // Net-zero indels produce Ala-Asn on 37 but Leu-Asn on 38. Keeping
            // them in different codons avoids the one-codon re-normalization arm.
            const CIS: &str = "[4del;9_10insC]";

            #[derive(Clone, Copy)]
            struct SourceFixture<'a> {
                sequence37: &'a str,
                sequence38: &'a str,
                provider37_key: &'a str,
                provider38_key: &'a str,
                provider37_build: Option<GenomeBuild>,
                protein37: Option<&'a str>,
                protein38: Option<&'a str>,
                /// Ids the provider reports as not version-exact.
                non_exact: &'a [&'a str],
                /// The GRCh37 cdot record's key.
                cdot37_key: &'a str,
            }

            impl Default for SourceFixture<'_> {
                fn default() -> Self {
                    Self {
                        sequence37: SEQ37,
                        sequence38: SEQ38,
                        provider37_key: TX,
                        provider38_key: TX,
                        provider37_build: Some(GenomeBuild::GRCh37),
                        protein37: Some(P37),
                        protein38: Some(P38),
                        non_exact: &[],
                        cdot37_key: TX,
                    }
                }
            }

            fn provider_record(
                id: &str,
                sequence: &str,
                build: GenomeBuild,
                contig: &str,
                start: u64,
                protein: &str,
            ) -> Transcript {
                let len = sequence.len() as u64;
                let mut tx = Transcript::new(
                    id.to_string(),
                    None,
                    TxStrand::Plus,
                    Some(sequence.to_string()),
                    Some(1),
                    Some(len),
                    vec![Exon::with_genomic(1, 1, len, start, start + len - 1)],
                    Some(contig.to_string()),
                    Some(start),
                    Some(start + len - 1),
                    build,
                    ManeStatus::None,
                    None,
                    None,
                );
                tx.protein_id = Some(protein.to_string());
                tx
            }

            fn projector(fixture: SourceFixture<'_>) -> VariantProjector<MockProvider> {
                assert_eq!(fixture.sequence37.len(), fixture.sequence38.len());
                assert_ne!(fixture.sequence37, fixture.sequence38);
                let len = fixture.sequence37.len() as u64;
                let json =
                    |key: &str, build: &str, contig: &str, start: u64, protein: Option<&str>| {
                        serde_json::json!({"transcripts": {(key): {
                        "start_codon": 0, "stop_codon": len, "protein": protein,
                        "genome_builds": {(build): {
                            "contig": contig, "strand": "+",
                            "exons": [[start - 1, start - 1 + len, 1, 1, len, format!("M{len}")]]
                        }}
                    }}})
                    .to_string()
                    };
                let primary = json(TX, "GRCh38", NC38, 2000, fixture.protein38);
                let alternate = json(fixture.cdot37_key, "GRCh37", NC37, 1000, fixture.protein37);
                let mut cdot =
                    CdotMapper::from_reader_with_build(primary.as_bytes(), "GRCh38").unwrap();
                assert_eq!(
                    cdot.load_secondary_build_from_reader(alternate.as_bytes(), "GRCh37")
                        .unwrap(),
                    1
                );
                for (build, protein, start, expected_key) in [
                    ("GRCh37", fixture.protein37, 1000, fixture.cdot37_key),
                    ("GRCh38", fixture.protein38, 2000, TX),
                ] {
                    let (key, metadata) = cdot.get_transcript_on_build_with_key(TX, build).unwrap();
                    assert_eq!(key, expected_key);
                    assert_eq!(metadata.protein.as_deref(), protein);
                    assert_eq!(metadata.exons, vec![[start, start + len, 0, len]]);
                }
                let primary = provider_record(
                    fixture.provider38_key,
                    fixture.sequence38,
                    GenomeBuild::GRCh38,
                    NC38,
                    2000,
                    P38,
                );
                let mut provider = MockProvider::new();
                provider.add_transcript(primary.clone());
                provider.add_transcript_on_build("GRCh38", primary);
                if let Some(build) = fixture.provider37_build {
                    provider.add_transcript_on_build(
                        "GRCh37",
                        provider_record(
                            fixture.provider37_key,
                            fixture.sequence37,
                            build,
                            NC37,
                            1000,
                            P37,
                        ),
                    );
                }
                let global = provider.get_transcript(BARE).unwrap();
                assert_eq!(global.id, fixture.provider38_key);
                assert_eq!(global.sequence.as_deref(), Some(fixture.sequence38));
                assert_eq!(global.genome_build, GenomeBuild::GRCh38);
                let selected = provider.get_transcript_for_accession(
                    &parse_accession(BARE).with_genomic_context(parse_accession(NC37)),
                );
                if let Some(build) = fixture.provider37_build {
                    let selected = selected.unwrap();
                    assert_eq!(selected.id, fixture.provider37_key);
                    assert_eq!(selected.sequence.as_deref(), Some(fixture.sequence37));
                    assert_eq!(selected.genome_build, build);
                } else {
                    assert!(matches!(
                        selected,
                        Err(FerroError::ReferenceNotFound { .. })
                    ));
                }
                provider.add_genomic_placement(
                    PARENT,
                    GenomicPlacement {
                        nc: parse_accession(NC37),
                        parent_start: 1,
                        nc_start: 1000,
                        nc_end: 999 + len,
                        strand: TxStrand::Plus,
                        gaps: Vec::new(),
                    },
                );
                provider.add_genomic_sequence(PARENT, fixture.sequence37);
                for (contig, start, sequence) in [
                    (NC37, 1000, fixture.sequence37),
                    (NC38, 2000, fixture.sequence38),
                ] {
                    provider.add_genomic_sequence(
                        contig,
                        format!("{}{}", "N".repeat(start - 1), sequence,),
                    );
                }
                for id in fixture.non_exact {
                    provider.mark_non_version_exact(*id);
                }
                VariantProjector::new(Projector::new(cdot), provider)
            }

            fn input(parent: Option<&str>, target: &str, edits: &str) -> HgvsVariant {
                let accession = parent.map_or_else(
                    || target.to_string(),
                    |parent| format!("{parent}({target})"),
                );
                crate::parse_hgvs(&format!("{accession}:c.{edits}")).unwrap()
            }

            fn assert_flags(result: &VariantProjection, frameshift: bool) {
                assert_eq!(result.is_frameshift, frameshift);
                assert!(!result.is_intronic);
                assert!(!result.is_utr);
                assert!(!result.affects_init);
            }

            fn assert_single(result: &VariantProjection, target: &str) {
                assert_eq!(result.transcript_id, target);
                for (axis, expected) in [
                    (&result.genomic, format!("{PARENT}:g.4C>A")),
                    (&result.coding, format!("{PARENT}({target}):c.4C>A")),
                    (&result.noncoding, format!("{PARENT}({target}):n.4C>A")),
                    (&result.rna, format!("{PARENT}({target}):r.(4c>a)")),
                    (&result.protein, format!("{P37}:p.(Arg2Ser)")),
                ] {
                    assert_eq!(axis.as_ref().map(ToString::to_string), Some(expected));
                }
                assert_flags(result, false);
                assert!(result.axis_decline_reasons.protein.is_none());
            }

            #[rstest::rstest]
            fn ng_single_protein_reads_selected_bases(
                #[values(GenomeBuild::GRCh37, GenomeBuild::Unknown)] provider_build: GenomeBuild,
            ) {
                let vp = projector(SourceFixture {
                    provider37_build: Some(provider_build),
                    ..Default::default()
                });
                let result = vp
                    .project_normalized(&input(Some(PARENT), TX, "4C>A"), TX)
                    .unwrap();
                assert_single(&result, TX);
            }

            #[rstest::rstest]
            fn ng_cis_combined_protein_reads_selected_translation_bundle(
                #[values(GenomeBuild::GRCh37, GenomeBuild::Unknown)] provider_build: GenomeBuild,
            ) {
                let vp = projector(SourceFixture {
                    provider37_build: Some(provider_build),
                    ..Default::default()
                });
                let result = vp
                    .project_normalized(&input(Some(PARENT), TX, CIS), TX)
                    .unwrap();
                for (axis, expected) in [
                    (&result.genomic, format!("{PARENT}:g.{CIS}")),
                    (&result.coding, format!("{PARENT}({TX}):c.{CIS}")),
                    (&result.noncoding, format!("{PARENT}({TX}):n.{CIS}")),
                    (&result.rna, format!("{PARENT}({TX}):r.[(4del;9_10insc)]")),
                    (&result.protein, format!("{P37}:p.(Arg2_Lys3delinsAlaAsn)")),
                ] {
                    assert_eq!(axis.as_ref().map(ToString::to_string), Some(expected));
                }
                assert_flags(&result, false);
            }

            #[rstest::rstest]
            #[case::canonical(Some(P37))]
            #[case::absent(None)]
            #[case::padded(Some(RAW_PROTEIN))]
            fn ng_protein_metadata_uses_selected_build_and_preserves_none_authority(
                #[case] selected_protein: Option<&str>,
                #[values(false, true)] cis: bool,
            ) {
                let vp = projector(SourceFixture {
                    protein37: selected_protein,
                    protein38: Some(RAW_PROTEIN),
                    ..Default::default()
                });
                let edits = if cis { CIS } else { "4C>A" };
                let result = vp
                    .project_normalized(&input(Some(PARENT), TX, edits), TX)
                    .unwrap();
                assert!(result.genomic.is_some());
                assert!(result.coding.is_some());
                assert!(result.noncoding.is_some());
                assert!(result.rna.is_some());
                assert_flags(&result, false);
                if selected_protein == Some(RAW_PROTEIN) {
                    assert!(result.protein.is_none());
                    assert_eq!(
                        result.axis_decline_reasons.protein,
                        par_y_identity_decline(RAW_PROTEIN)
                    );
                } else {
                    let protein = selected_protein.unwrap_or(TX);
                    let consequence = if cis {
                        "Arg2_Lys3delinsAlaAsn"
                    } else {
                        "Arg2Ser"
                    };
                    assert_eq!(
                        result.protein.as_ref().unwrap().to_string(),
                        format!("{protein}:p.({consequence})")
                    );
                    assert!(result.axis_decline_reasons.protein.is_none());
                }
            }

            #[test]
            fn ng_cis_does_not_consume_unrelated_unsafe_primary_cdot() {
                let vp = ng_projector(true);
                for (edit, protein) in [("4C>A", "Arg2Ser"), ("5G>A", "Arg2His")] {
                    let leaf = vp
                        .project_normalized(&input(Some(PARENT), BARE, edit), BARE)
                        .unwrap();
                    assert_eq!(
                        leaf.protein.unwrap().to_string(),
                        format!("{PROTEIN}:p.({protein})")
                    );
                }
                let result = vp
                    .project_normalized(&input(Some(PARENT), BARE, "[4C>A;5G>A]"), BARE)
                    .unwrap();
                assert_eq!(
                    result.protein.unwrap().to_string(),
                    format!("{PROTEIN}:p.(Arg2Asn)")
                );
                assert!(result.coding.is_some());
                assert!(result.genomic.is_some());
                assert!(!result.is_frameshift);
                assert!(!result.is_intronic);
                assert!(!result.is_utr);
                assert!(!result.affects_init);
            }

            const SIBLING: &str = "ENST00000000001.3_PAR_Y";

            /// A view pinned to a selected-build record answers presence probes
            /// for its own id from that record when the wrapped provider's probe
            /// answers for another build's record (here GRCh38's, reported not
            /// version-exact); another version's record is present but not
            /// exact, and other ids are delegated.
            #[rstest::rstest]
            fn pinned_record_answers_its_own_presence_probes(
                #[values(false, true)] sibling_only: bool,
            ) {
                let selected = if sibling_only { SIBLING } else { TX };
                let vp = projector(SourceFixture {
                    provider37_key: selected,
                    cdot37_key: selected,
                    non_exact: &[TX],
                    ..Default::default()
                });
                let provider = vp.normalizer.provider();
                assert!(!provider.has_transcript_version_exact(TX));
                let carrier = parse_accession(selected).with_genomic_context(parse_accession(NC37));
                let record = vp.provider.get_transcript_for_accession(&carrier).unwrap();
                assert_eq!(record.id, selected);
                let view = provider.pinned_to(TX, record);
                assert!(view.has_transcript(TX));
                assert_eq!(view.has_transcript_version_exact(TX), !sibling_only);
                // Other ids are the provider's answer.
                assert_eq!(
                    view.has_transcript_version_exact(RAW_TX),
                    provider.has_transcript_version_exact(RAW_TX)
                );
                assert_eq!(
                    view.has_transcript(SIBLING),
                    provider.has_transcript(SIBLING)
                );
                // An unversioned request is exact for any pinned record.
                let bare = provider.pinned_to(BARE, view.get_transcript(TX).unwrap());
                assert!(bare.has_transcript_version_exact(BARE));
            }

            /// An allele's members read the selected build's bases: `c.4del` in
            /// GRCh37's `CG` stays at `c.4`, where GRCh38's `CC` would shift it
            /// to `c.5`.
            #[rstest::rstest]
            fn allele_members_normalize_on_the_selected_build(
                #[values(NC37, PARENT)] parent: &str,
            ) {
                let vp = projector(SourceFixture::default());
                let result = vp
                    .project_variant(&input(Some(parent), TX, "[4del;10G>A]"), TX)
                    .unwrap();
                assert_eq!(
                    result.coding.as_ref().map(ToString::to_string),
                    Some(format!("{parent}({TX}):c.[4del;10G>A]"))
                );
                // The single-edit path agrees.
                let single = vp
                    .project_variant(&input(Some(parent), TX, "4del"), TX)
                    .unwrap();
                assert_eq!(
                    single.coding.as_ref().map(ToString::to_string),
                    Some(format!("{parent}({TX}):c.4del"))
                );
            }

            /// A cis allele on GRCh37's genome (`c.[4del;9_10insC]` there)
            /// gets no protein under the requested version when GRCh37 holds
            /// only another version; the exact record gives its protein with
            /// the net in-frame flag. (This provider does not serve the
            /// sibling record for the requested id, so the refusal here comes
            /// from the wrong-build fetch; the manifest-backed Python test
            /// `test_review_selected_build_sibling_version_withholds_cis_protein`
            /// reads the sibling record.) A c. input is refused by the version
            /// preflight first.
            #[rstest::rstest]
            fn selected_build_sibling_record_withholds_the_cis_protein(
                #[values(false, true)] sibling_only: bool,
            ) {
                let selected = if sibling_only { SIBLING } else { TX };
                let vp = projector(SourceFixture {
                    provider37_key: selected,
                    cdot37_key: selected,
                    ..Default::default()
                });
                let genomic =
                    crate::parse_hgvs(&format!("{NC37}:g.[1003del;1008_1009insC]")).unwrap();
                let projection = vp.project_normalized(&genomic, TX).unwrap();
                assert_eq!(
                    projection.protein.is_some(),
                    !sibling_only,
                    "{projection:?}"
                );
                if !sibling_only {
                    assert!(!projection.is_frameshift, "{projection:?}");
                }
            }

            /// An allele whose member selects a build cannot also carry a member
            /// of the same transcript that selects none: one transcript pin
            /// cannot keep the bare member on the primary build.
            #[rstest::rstest]
            fn a_bare_member_beside_a_placed_member_of_its_transcript_is_refused(
                #[values(NC37, PARENT)] parent: &str,
                #[values(false, true)] bare_first: bool,
            ) {
                let vp = projector(SourceFixture::default());
                let placed = format!("{parent}({TX}):c.4del");
                let bare = format!("{TX}:c.10G>A");
                let (first, second) = if bare_first {
                    (&bare, &placed)
                } else {
                    (&placed, &bare)
                };
                let variant = crate::parse_hgvs(&format!("[{first};{second}]")).unwrap();
                let error = vp.project_variant(&variant, TX).unwrap_err();
                assert!(
                    matches!(&error, FerroError::ConversionError { msg } if msg.contains("without a build")),
                    "{error:?}"
                );
            }

            /// A protein read from the selected build's record of another
            /// version is not reported under the requested version.
            #[test]
            fn selected_build_sibling_record_withholds_the_requested_protein() {
                let vp = projector(SourceFixture {
                    provider37_key: SIBLING,
                    cdot37_key: SIBLING,
                    ..Default::default()
                });
                let result = vp.project_normalized(&input(Some(NC37), TX, "4C>A"), TX);
                if let Ok(projection) = &result {
                    assert!(projection.protein.is_none(), "{projection:?}");
                }
            }

            #[rstest::rstest]
            fn ng_provider_preflight_checks_selected_not_unused_identity(
                #[values(false, true)] unsafe_selected: bool,
            ) {
                let vp = projector(SourceFixture {
                    provider37_key: if unsafe_selected { RAW_TX } else { TX },
                    provider38_key: if unsafe_selected { TX } else { RAW_TX },
                    ..Default::default()
                });
                let result =
                    vp.projection_identity_preflight(&input(Some(PARENT), BARE, "4C>A"), BARE);
                if unsafe_selected {
                    assert_transcript_decline(result.unwrap_err());
                } else {
                    assert_eq!(result.unwrap(), None);
                }
            }

            #[rstest::rstest]
            fn ng_provider_public_identity_refusal_cannot_be_swallowed_by_optional_axes(
                #[values(false, true)] unsafe_selected: bool,
                #[values(false, true)] warm: bool,
            ) {
                let vp = projector(SourceFixture {
                    provider37_key: if unsafe_selected { RAW_TX } else { TX },
                    provider38_key: if unsafe_selected { TX } else { RAW_TX },
                    ..Default::default()
                });
                if warm {
                    let primed = vp.project_normalized(&input(Some(NC37), BARE, "4C>A"), BARE);
                    if unsafe_selected {
                        assert_transcript_decline(primed.unwrap_err());
                    } else {
                        assert_eq!(
                            primed.unwrap().protein.unwrap().to_string(),
                            format!("{P37}:p.(Arg2Ser)")
                        );
                    }
                }
                let result = vp.project_normalized(&input(Some(PARENT), BARE, "4C>A"), BARE);
                if unsafe_selected {
                    assert_transcript_decline(result.unwrap_err());
                } else {
                    assert_single(&result.unwrap(), BARE);
                }
            }

            #[rstest::rstest]
            fn ng_sequence_consumers_keep_scoped_transcript_and_translation_caches(
                #[values(false, true)] alternate_first: bool,
            ) {
                let vp = projector(SourceFixture::default());
                let bare = vp.project_normalized(&input(None, TX, "4C>A"), TX).unwrap();
                assert_eq!(
                    bare.protein.unwrap().to_string(),
                    format!("{P38}:p.(Pro2Thr)")
                );
                let parents = if alternate_first {
                    [PARENT, NC38, NC37, PARENT]
                } else {
                    [NC38, PARENT, NC37, PARENT]
                };
                for parent in parents {
                    let primary = parent == NC38;
                    let protein = if primary { P38 } else { P37 };
                    let single = vp
                        .project_normalized(&input(Some(parent), TX, "4C>A"), TX)
                        .unwrap();
                    let consequence = if primary { "Pro2Thr" } else { "Arg2Ser" };
                    assert_eq!(
                        single.protein.unwrap().to_string(),
                        format!("{protein}:p.({consequence})")
                    );
                    let cis = vp
                        .project_normalized(&input(Some(parent), TX, CIS), TX)
                        .unwrap();
                    let consequence = if primary {
                        "Pro2_Lys3delinsLeuAsn"
                    } else {
                        "Arg2_Lys3delinsAlaAsn"
                    };
                    assert_eq!(
                        cis.protein.as_ref().unwrap().to_string(),
                        format!("{protein}:p.({consequence})")
                    );
                    assert_flags(&cis, false);
                }
                for (parent, sequence) in [(NC37, SEQ37), (NC38, SEQ38)] {
                    let key = (TX.to_string(), Some(parent.to_string()));
                    let txs = vp.transcript_cache.read().unwrap();
                    assert_eq!(txs.get(&key).unwrap().sequence.as_deref(), Some(sequence));
                    let bundles = vp.ref_protein_cache.read().unwrap();
                    assert_eq!(bundles.get(&key).unwrap().ref_cds, sequence);
                }
            }

            #[rstest::rstest]
            fn review_round2_genome_pivot_checks_provider_build_before_optional_identity(
                #[values(GenomeBuild::GRCh37, GenomeBuild::GRCh38, GenomeBuild::Unknown)]
                provider_build: GenomeBuild,
                #[values(false, true)] padded_provider: bool,
                #[values(false, true)] warm: bool,
                #[values(false, true)] normalize: bool,
                #[values(PARENT, NC37)] parent: &str,
            ) {
                let provider_key = if padded_provider { RAW_TX } else { TX };
                let vp = projector(SourceFixture {
                    provider37_key: provider_key,
                    provider37_build: Some(provider_build),
                    ..Default::default()
                });
                let request = input(Some(parent), BARE, "4C>A");
                let carrier = parse_accession(BARE).with_genomic_context(parse_accession(NC37));
                let selected = vp.provider.get_transcript_for_accession(&carrier).unwrap();
                assert_eq!(selected.id, provider_key);
                assert_eq!(selected.genome_build, provider_build);
                assert_eq!(selected.sequence.as_deref(), Some(SEQ37));
                assert!(vp.provider.has_transcript_version_exact(BARE));

                // Collect both calls before asserting so the warm case reaches
                // the cached record even when the first call exposes the bug.
                let mut results = Vec::new();
                let attempts = if warm { 2 } else { 1 };
                for _ in 0..attempts {
                    results.push(if normalize {
                        vp.project_variant(&request, BARE)
                    } else {
                        vp.project_normalized(&request, BARE)
                    });
                }
                for result in results {
                    if padded_provider && provider_build != GenomeBuild::GRCh38 {
                        assert_transcript_decline(result.unwrap_err());
                        continue;
                    }
                    let result = result.unwrap();
                    assert_eq!(result.transcript_id, BARE);
                    let position = if parent == PARENT { 4 } else { 1003 };
                    assert_eq!(
                        result.genomic.as_ref().unwrap().to_string(),
                        format!("{parent}:g.{position}C>A")
                    );
                    assert_eq!(
                        result.coding.as_ref().unwrap().to_string(),
                        format!("{parent}({BARE}):c.4C>A")
                    );
                    if provider_build == GenomeBuild::GRCh38 {
                        assert!(result.protein.is_none());
                        assert!(result.noncoding.is_none());
                        assert!(result.rna.is_none());
                    } else {
                        assert_eq!(
                            result.protein.as_ref().unwrap().to_string(),
                            format!("{P37}:p.(Arg2Ser)")
                        );
                        assert_eq!(
                            result.noncoding.as_ref().unwrap().to_string(),
                            format!("{parent}({BARE}):n.4C>A")
                        );
                        assert_eq!(
                            result.rna.as_ref().unwrap().to_string(),
                            format!("{parent}({BARE}):r.(4c>a)")
                        );
                    }
                }
            }

            #[rstest::rstest]
            fn review_round2_normalizing_deletion_cannot_escape_wrong_build_shuffle(
                #[values(false, true)] selected_available: bool,
                #[values(false, true)] normalize: bool,
                #[values(false, true)] warm: bool,
                #[values(PARENT, NC37)] parent: &str,
            ) {
                let vp = projector(SourceFixture {
                    provider38_key: RAW_TX,
                    provider37_build: selected_available.then_some(GenomeBuild::GRCh37),
                    ..Default::default()
                });
                let request = input(Some(parent), BARE, "4del");
                assert_eq!(request.to_string(), format!("{parent}({BARE}):c.4del"));
                assert_eq!(crate::python_helpers::get_indel_length(&request), Some(-1));
                assert_eq!(&SEQ37.as_bytes()[3..5], b"CG");
                assert_eq!(&SEQ38.as_bytes()[3..6], b"CCT");
                assert_eq!(
                    vp.provider.get_genomic_sequence(NC37, 1002, 1004).unwrap(),
                    "CG"
                );
                assert_eq!(
                    vp.provider.get_genomic_sequence(NC38, 2002, 2004).unwrap(),
                    "CC"
                );
                let primary = vp.provider.get_transcript(BARE).unwrap();
                assert_eq!(primary.id, RAW_TX);
                assert_eq!(primary.genome_build, GenomeBuild::GRCh38);
                assert_eq!(primary.sequence.as_deref(), Some(SEQ38));
                assert!(vp.provider.has_transcript_version_exact(BARE));
                let carrier = parse_accession(BARE).with_genomic_context(parse_accession(NC37));
                let selected = vp.provider.get_transcript_for_accession(&carrier);
                if selected_available {
                    let selected = selected.unwrap();
                    assert_eq!(selected.id, TX);
                    assert_eq!(selected.genome_build, GenomeBuild::GRCh37);
                    assert_eq!(selected.sequence.as_deref(), Some(SEQ37));
                } else {
                    assert!(matches!(
                        selected,
                        Err(FerroError::ReferenceNotFound { .. })
                    ));
                }

                // Only the primary's CC permits shifting 4del to 5del. On the
                // selected CG sequence those deletions produce different alleles.
                let requested_alt = format!("{}{}", &SEQ37[..3], &SEQ37[4..]);
                let shifted_alt = format!("{}{}", &SEQ37[..4], &SEQ37[5..]);
                assert_eq!(requested_alt, "ATGGCAAAGGGTAA");
                assert_eq!(shifted_alt, "ATGCCAAAGGGTAA");
                assert_ne!(requested_alt, shifted_alt);

                let mut results = Vec::new();
                let attempts = if warm { 2 } else { 1 };
                for _ in 0..attempts {
                    results.push(if normalize {
                        vp.project_variant(&request, BARE)
                    } else {
                        vp.project_normalized(&request, BARE)
                    });
                }
                for result in results {
                    let result = match result {
                        Ok(result) => result,
                        Err(error) if normalize && !selected_available => {
                            // A missing usable normalization source may decline;
                            // do not prescribe refusal over a sound exact result.
                            match error {
                                error @ FerroError::UnsupportedProjection { .. } => {
                                    assert_transcript_decline(error);
                                }
                                FerroError::ReferenceNotFound { id } => {
                                    assert!(id.contains(BARE), "{id}");
                                    assert!(id.contains("GRCh37"), "{id}");
                                }
                                other => {
                                    panic!("expected a source/identity decline, got {other:?}")
                                }
                            }
                            continue;
                        }
                        Err(error) => panic!("usable exact projection must survive: {error:?}"),
                    };
                    let position = if parent == PARENT { 4 } else { 1003 };
                    assert_eq!(
                        result.genomic.as_ref().unwrap().to_string(),
                        format!("{parent}:g.{position}del"),
                        "normalization must not replace the selected C deletion with a G deletion"
                    );
                    assert_eq!(
                        result.coding.as_ref().unwrap().to_string(),
                        format!("{parent}({BARE}):c.4del")
                    );
                    if !selected_available {
                        assert!(result.protein.is_none());
                        assert!(result.noncoding.is_none());
                        assert!(result.rna.is_none());
                    }
                }
            }

            /// A view pinned to a missing selected-build record refuses every
            /// read of that transcript and leaves every other id to the provider.
            #[test]
            fn missing_selected_source_refuses_every_transcript_read() {
                let vp = projector(SourceFixture {
                    provider37_build: None,
                    ..Default::default()
                });
                let view = vp
                    .normalizer
                    .provider()
                    .pinned_missing(BARE, format!("{BARE} on build GRCh37"));
                let carrier = parse_accession(BARE).with_genomic_context(parse_accession(NC37));
                for error in [
                    view.get_transcript(BARE).unwrap_err(),
                    view.get_transcript_for_accession(&carrier).unwrap_err(),
                    view.get_transcript_for_variant(&input(Some(NC37), BARE, "4del"))
                        .unwrap_err(),
                    view.get_sequence(BARE, 0, 3).unwrap_err(),
                    view.get_sequence_length(BARE).unwrap_err(),
                ] {
                    assert!(
                        matches!(&error, FerroError::ReferenceNotFound { id } if id.contains("GRCh37")),
                        "{error:?}"
                    );
                }
                assert!(!view.has_transcript(BARE));
                assert!(!view.has_transcript_version_exact(BARE));
                assert!(vp.normalizer.provider().has_transcript(BARE));
                assert_eq!(view.get_transcript(TX).unwrap().id, TX);
            }

            #[rstest::rstest]
            fn ng_known_wrong_or_missing_selected_provider_does_not_supply_single_protein(
                #[values(None, Some(GenomeBuild::GRCh38))] selected_build: Option<GenomeBuild>,
            ) {
                let vp = projector(SourceFixture {
                    provider37_build: selected_build,
                    ..Default::default()
                });
                let result = vp
                    .project_normalized(&input(Some(PARENT), TX, "4C>A"), TX)
                    .unwrap();
                assert_eq!(
                    result.genomic.as_ref().unwrap().to_string(),
                    format!("{PARENT}:g.4C>A")
                );
                assert_eq!(
                    result.coding.as_ref().unwrap().to_string(),
                    format!("{PARENT}({TX}):c.4C>A")
                );
                assert!(result.noncoding.is_none());
                assert!(result.rna.is_none());
                assert!(result.protein.is_none());
                assert_flags(&result, false);
            }

            #[rstest::rstest]
            fn ng_known_wrong_or_missing_selected_provider_does_not_supply_cis_bundle(
                #[values(None, Some(GenomeBuild::GRCh38))] selected_build: Option<GenomeBuild>,
            ) {
                let vp = projector(SourceFixture {
                    provider37_build: selected_build,
                    ..Default::default()
                });
                let result = vp
                    .project_normalized(&input(Some(PARENT), TX, CIS), TX)
                    .unwrap();
                assert!(result.genomic.is_some());
                assert!(result.coding.is_some());
                assert!(result.noncoding.is_none());
                assert!(result.rna.is_none());
                assert!(result.protein.is_none());
                // No usable bundle: preserve the existing fetch-failure OR of
                // member flags rather than classifying a net against wrong bases.
                assert_flags(&result, true);
            }

            #[rstest::rstest]
            fn ng_bare_and_explicit_parent_build_precedence_remain_distinct(
                #[values(None, Some("GRCh37"), Some("GRCh38"))] assembly: Option<&'static str>,
            ) {
                let vp = projector(SourceFixture::default()).with_assembly(assembly);
                for (parent, protein, consequence) in [
                    (None, P38, "Pro2Thr"),
                    (Some(NC37), P37, "Arg2Ser"),
                    (Some(NC38), P38, "Pro2Thr"),
                ] {
                    let result = vp
                        .project_normalized(&input(parent, TX, "4C>A"), TX)
                        .unwrap();
                    assert_eq!(
                        result.protein.as_ref().unwrap().to_string(),
                        format!("{protein}:p.({consequence})")
                    );
                    assert_flags(&result, false);
                }
            }

            fn rna_sequences() -> (String, String) {
                // Both delete A at c.5; only the 37 run ends at c.7 (38: c.9).
                (
                    format!("ATGGAAACT{}TAA", "T".repeat(18)),
                    format!("ATGGAAAAAC{}TAA", "T".repeat(17)),
                )
            }

            fn rna_input(phase: AllelePhase, axis: &str, first: &str) -> HgvsVariant {
                let members = [first, "20T>C"].map(|edit| {
                    crate::parse_hgvs(&format!("{PARENT}({TX}):{axis}.{edit}")).unwrap()
                });
                HgvsVariant::Allele(AlleleVariant::new(members.to_vec(), phase))
            }

            #[rstest::rstest]
            fn ng_aggregate_rna_reads_selected_sequence_for_every_phase(
                #[values(AllelePhase::Cis, AllelePhase::Trans, AllelePhase::Unknown)]
                phase: AllelePhase,
                #[values(false, true)] warm: bool,
            ) {
                let (sequence37, sequence38) = rna_sequences();
                let vp = projector(SourceFixture {
                    sequence37: &sequence37,
                    sequence38: &sequence38,
                    ..Default::default()
                });
                if warm {
                    let bare = vp.project_normalized(&input(None, TX, "5del"), TX).unwrap();
                    assert_eq!(bare.rna.unwrap().to_string(), format!("{TX}:r.(9del)"));
                }
                let leaf = vp
                    .project_normalized(&input(Some(PARENT), TX, "5del"), TX)
                    .unwrap();
                assert_eq!(
                    leaf.rna.unwrap().to_string(),
                    format!("{PARENT}({TX}):r.(7del)")
                );
                let result = vp
                    .project_normalized(&rna_input(phase, "c", "5del"), TX)
                    .unwrap();
                let expected = HgvsVariant::Allele(AlleleVariant::new_uncertain(
                    vec![
                        crate::parse_hgvs(&format!("{PARENT}({TX}):r.7del")).unwrap(),
                        crate::parse_hgvs(&format!("{PARENT}({TX}):r.20u>c")).unwrap(),
                    ],
                    phase,
                ));
                assert_eq!(
                    result.rna.as_ref().unwrap().to_string(),
                    expected.to_string()
                );
                assert!(result.coding.is_some());
                assert!(result.genomic.is_some());
                assert!(result.noncoding.is_some());
                assert_flags(&result, true);
            }

            #[rstest::rstest]
            fn ng_aggregate_rna_does_not_read_known_wrong_build_fallback(
                #[values(AllelePhase::Cis, AllelePhase::Trans, AllelePhase::Unknown)]
                phase: AllelePhase,
                #[values(None, Some(GenomeBuild::GRCh38))] selected_build: Option<GenomeBuild>,
            ) {
                let (sequence37, sequence38) = rna_sequences();
                let vp = projector(SourceFixture {
                    sequence37: &sequence37,
                    sequence38: &sequence38,
                    provider37_build: selected_build,
                    ..Default::default()
                });
                let result = vp
                    .project_normalized(&rna_input(phase, "c", "5del"), TX)
                    .unwrap();
                assert!(result.coding.is_some());
                assert!(result.genomic.is_some());
                assert!(result.rna.is_none());
                assert_flags(&result, true);
            }

            #[rstest::rstest]
            fn ng_whole_arm_retains_intentional_primary_metadata(
                #[values(false, true)] unsafe_primary: bool,
            ) {
                let vp = ng_projector(unsafe_primary);
                let result = vp.project_normalized(&input(Some(PARENT), BARE, "pterdel"), BARE);
                if unsafe_primary {
                    assert_transcript_decline(result.unwrap_err());
                } else {
                    let result = result.unwrap();
                    assert_eq!(
                        result.genomic.as_ref().unwrap().to_string(),
                        format!("{PARENT}:g.1del")
                    );
                    assert_eq!(
                        result.coding.as_ref().unwrap().to_string(),
                        format!("{PARENT}({BARE}):c.pterdel")
                    );
                    assert!(result.noncoding.is_none());
                    assert!(result.rna.is_none());
                    assert!(result.protein.is_none());
                    assert_flags(&result, false);
                }
            }
        }

        fn cis_projector(
            cdot_source: bool,
            protein: Option<&str>,
        ) -> VariantProjector<MockProvider> {
            let mut provider = MockProvider::new();
            // Give the other source a different, safe key so the test cannot
            // accidentally pass by resolving the wrong metadata source.
            let tx = transcript(if cdot_source && protein.is_some() {
                Some("NP_CONTROL.1")
            } else {
                protein
            });
            let cdot = if cdot_source {
                CdotMapper::from_transcripts(std::iter::once(&transcript(protein)))
            } else {
                CdotMapper::new()
            };
            if cdot_source {
                let (key, metadata) = cdot.get_transcript_with_key(TX).unwrap();
                assert_eq!(key, TX);
                assert_eq!(metadata.protein.as_deref(), protein);
            } else {
                assert!(cdot.get_transcript_with_key(TX).is_none());
                assert_eq!(tx.protein_id.as_deref(), protein);
            }
            provider.add_transcript(tx);
            VariantProjector::new(Projector::new(cdot), provider)
        }

        fn assert_rna_effect_aggregate(result: &VariantProjection) {
            assert_eq!(result.transcript_id, TX);
            assert!(result.genomic.is_none());
            assert!(result.coding.is_none());
            assert!(result.noncoding.is_none());
            assert!(result.rna.is_none());
            assert!(!result.is_frameshift);
            assert!(!result.is_intronic);
            assert!(!result.is_utr);
            assert!(!result.affects_init);
        }

        #[rstest::rstest]
        #[case::absent(None)]
        #[case::ordinary(Some("NP_SAFE.1"))]
        #[case::canonical_par_y(Some(PROTEIN))]
        #[case::padded_par_y(Some(RAW_PROTEIN))]
        fn cis_public_projection_preserves_protein_identity_for_both_sources(
            #[case] protein: Option<&str>,
            #[values(false, true)] cdot_source: bool,
            #[values(false, true)] normalize: bool,
        ) {
            let vp = cis_projector(cdot_source, protein);
            let input = crate::parse_hgvs(&format!("{TX}:r.[spl;0]")).unwrap();
            let HgvsVariant::Allele(allele) = &input else {
                panic!("expected cis allele")
            };
            assert_eq!(allele.phase, AllelePhase::Cis);
            assert_eq!(allele.variants.len(), 2);
            let result = if normalize {
                vp.project_variant(&input, TX)
            } else {
                vp.project_normalized(&input, TX)
            }
            .unwrap();
            assert_rna_effect_aggregate(&result);
            if protein == Some(RAW_PROTEIN) {
                assert!(result.protein.is_none());
                assert_eq!(
                    result.axis_decline_reasons.protein,
                    Some(format!(
                        concat!(
                            "cannot project raw PAR-Y reference {}: HGVS renders it as {}; ",
                            "distinct loaded reference keys cannot be silently renamed"
                        ),
                        RAW_PROTEIN, PROTEIN
                    ))
                );
            } else {
                assert_eq!(
                    result.protein.as_ref().map(ToString::to_string),
                    Some(format!("{}:p.?", protein.unwrap_or(TX)))
                );
                assert!(result.axis_decline_reasons.protein.is_none());
            }
        }
    }

    mod issue_2352_par_y_phase8 {
        use super::*;

        #[test]
        fn metadata_shortcuts_do_not_apply_vacuously_or_to_unsupported_members() {
            let target = "ENST00000000001.2_PAR_Y";
            let empty = HgvsVariant::Allele(AlleleVariant::cis(Vec::new()));
            assert_eq!(
                VariantProjector::<MockProvider>::projection_metadata_use(&empty, target),
                ProjectionMetadataUse::Normal
            );
            for suffix in ["r.?", "r.=", "r.[spl;13a>c]", "c.pterdel"] {
                let input = crate::parse_hgvs(&format!("{target}:{suffix}")).unwrap();
                assert_eq!(
                    VariantProjector::<MockProvider>::projection_metadata_use(&input, target),
                    ProjectionMetadataUse::Normal,
                    "{input}"
                );
            }
            let effect = crate::parse_hgvs(&format!("{target}:r.spl")).unwrap();
            assert_eq!(
                VariantProjector::<MockProvider>::projection_metadata_use(
                    &effect,
                    "ENST00000000001_PAR_Y"
                ),
                ProjectionMetadataUse::Normal
            );
        }
    }

    mod issue_2352_par_y_phase5 {
        use super::*;

        const BARE: &str = "ENST00000000001_PAR_Y";
        const RAW: &str = "ENST00000000001.02_PAR_Y";
        const CANONICAL: &str = "ENST00000000001.2_PAR_Y";

        fn padded_record() -> Transcript {
            Transcript::new(
                RAW.to_string(),
                None,
                TxStrand::Plus,
                Some("ATGCCCTAA".to_string()),
                Some(1),
                Some(9),
                vec![Exon::new(1, 1, 9)],
                None,
                None,
                None,
                crate::reference::transcript::GenomeBuild::GRCh38,
                ManeStatus::None,
                None,
                None,
            )
        }

        #[rstest::rstest]
        fn cached_returned_record_identity_is_checked(
            #[values(false, true)] variant_aware: bool,
            #[values(false, true)] seeded_hit: bool,
        ) {
            let mut provider = MockProvider::new();
            if !seeded_hit {
                provider.add_transcript(padded_record());
            }
            let vp = VariantProjector::new(Projector::new(CdotMapper::new()), provider);
            let input = crate::parse_hgvs(&format!("{BARE}:n.4C>A")).unwrap();
            if seeded_hit {
                // Empty provider proves this reaches the hit check, not a
                // provider lookup or a padded requested-selector guard.
                vp.transcript_cache
                    .write()
                    .unwrap()
                    .insert((BARE.to_string(), None), Arc::new(padded_record()));
            } else {
                assert!(vp.transcript_cache.read().unwrap().is_empty());
            }
            let error = if variant_aware {
                vp.cached_get_transcript_for_variant(&input, BARE)
            } else {
                vp.cached_get_transcript(BARE)
            }
            .unwrap_err();
            match error {
                FerroError::UnsupportedProjection { reason } => {
                    assert!(reason.contains(RAW), "{reason}");
                    assert!(reason.contains(CANONICAL), "{reason}");
                }
                other => panic!("expected returned-record identity refusal, got {other:?}"),
            }
        }
    }

    #[test]
    fn lrg_protein_accession_swaps_t_to_p() {
        assert_eq!(lrg_protein_accession("LRG_1t1").as_deref(), Some("LRG_1p1"));
        assert_eq!(
            lrg_protein_accession("LRG_24t2").as_deref(),
            Some("LRG_24p2")
        );
        assert_eq!(
            lrg_protein_accession("LRG_1t10").as_deref(),
            Some("LRG_1p10")
        );
        // Not an LRG transcript accession:
        assert_eq!(lrg_protein_accession("NM_000077.4"), None);
        assert_eq!(lrg_protein_accession("LRG_24"), None); // bare genomic LRG
        assert_eq!(lrg_protein_accession("LRG_1p1"), None); // already a protein
        assert_eq!(lrg_protein_accession("NP_000068.1"), None);
    }

    fn make_test_provider_and_projector() -> (Projector, MockProvider) {
        // A single coding transcript on chr1, plus strand.
        //
        // Genomic layout (cdot 0-based coords):
        //   Exon: genome [1000, 1009), tx [0, 9), so 9 bases total.
        //   cds_start = 0 (0-based, no 5'UTR), cds_end = 9.
        //
        // Sequence: "ATGCGCTAA" = Met-Arg-Stop (3 codons).
        //
        // Coordinate mapping (cdot genome 0-based → HGVS c. 1-based):
        //   g.1000 → tx_pos=0 → c.1 (A = first base of Met)
        //   g.1001 → tx_pos=1 → c.2 (T)
        //   g.1002 → tx_pos=2 → c.3 (G)
        //   g.1003 → tx_pos=3 → c.4 (C ← ref base for test substitution)
        //   g.1004 → tx_pos=4 → c.5 (G)
        //   ...
        //
        // c.4C>A: codon 2 CGC (Arg) → AGC (Ser), missense.
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_TEST.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TESTGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                // [genome_start(0-based), genome_end(0-based excl), tx_start(1-based), tx_end(1-based)]
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: Some(0), // 0-based: CDS starts at tx_pos 0 (no 5'UTR)
                cds_end: Some(9),   // 0-based exclusive: CDS ends at tx_pos 9
                gene_id: None,
                protein: Some("NP_TEST.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        // A second transcript with a NON-ATG start codon ("CTG…"), for the #771
        // initiation-codon-on-a-non-AUG-transcript path. Bare-NM_ direct
        // projection needs only the provider transcript + cdot version check.
        cdot.add_transcript(
            "NM_NOATG.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("NOATGGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[2000, 2009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: Some("NP_NOATG.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        // A third transcript with a genuine off-the-start drift codon ("AGT…",
        // not a recognized near-cognate initiator), for the #625/#780 boundary:
        // a downstream variant on this must STILL decline.
        cdot.add_transcript(
            "NM_DRIFT.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("DRIFTGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[3000, 3009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: Some("NP_DRIFT.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        // A fourth transcript whose CDS start codon is UNREADABLE: the provider
        // copy carries no sequence (`sequence: None`), so `read_cds_start_codon`
        // returns an error rather than three bases. Used to pin the #780/#771
        // strict-form-choice default: an init-codon edit on an unreadable start
        // must fall to the conservative `p.?`, not `p.(Met1?)`.
        cdot.add_transcript(
            "NM_NOSEQ.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("NOSEQGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[4000, 4009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: Some("NP_NOSEQ.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        // Unreadable start codon: a transcript whose sequence is absent
        // (`sequence: None`), so `read_cds_start_codon` returns
        // `ProteinSequenceUnavailable` and the start codon cannot be observed.
        // The CDS coords are otherwise well-formed (matching the cdot copy).
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_NOSEQ.1".to_string(),
            gene_symbol: Some("NOSEQGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: None,
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::new(1, 1, 9)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(4000),
            genomic_end: Some(4008),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // Non-ATG transcript: "CTGCGCTAA" (CTG start), cds_start=1.
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_NOATG.1".to_string(),
            gene_symbol: Some("NOATGGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("CTGCGCTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::new(1, 1, 9)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(2000),
            genomic_end: Some(2008),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // Genuine off-the-start drift: "AGTCGCTAA" (AGT start — not ATG and not a
        // recognized near-cognate initiator), cds_start=1. A downstream variant
        // on this must still decline under #780 (the #625 protection).
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_DRIFT.1".to_string(),
            gene_symbol: Some("DRIFTGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("AGTCGCTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::new(1, 1, 9)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(3000),
            genomic_end: Some(3008),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // Transcript: sequence "ATGCGCTAA", cds_start=1 (1-based, first base).
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_TEST.1".to_string(),
            gene_symbol: Some("TESTGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ATGCGCTAA".to_string()),
            cds_start: Some(1), // 1-based inclusive per Transcript convention
            cds_end: Some(9),
            exons: vec![Exon::new(1, 1, 9)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1008),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // Genomic sequence: 999 N's + "ATGCGCTAA" + 100 N's.
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{}{}{}", prefix, "ATGCGCTAA", suffix));
        (projector, provider)
    }

    /// Fixture for the #1070 B2 case: a CDS where a −1 frameshift creates an
    /// *early* stop in the shifted frame. CDS `ATGGTAAAAGGGCCCTAA` =
    /// Met-Val-Lys-Gly-Pro-Ter (in-frame, no internal stop). Deleting `c.4` (the
    /// first G of codon 2) shifts the frame so it reads `ATG|TAA…` → an immediate
    /// stop at codon 2. Used to verify that a net-in-frame cis pair whose shifted
    /// interior terminates before reconvergence is classified a frameshift.
    fn make_frameshift_stop_provider_and_projector() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_FSSTOP.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("FSSTOPGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[3000, 3018, 0, 18]],
                cds_start: Some(0),
                cds_end: Some(18),
                gene_id: None,
                protein: Some("NP_FSSTOP.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);
        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_FSSTOP.1".to_string(),
            gene_symbol: Some("FSSTOPGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ATGGTAAAAGGGCCCTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(18),
            exons: vec![Exon::new(1, 1, 18)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(3000),
            genomic_end: Some(3017),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let mut genome = String::new();
        genome.push_str(&"N".repeat(3000));
        genome.push_str("ATGGTAAAAGGGCCCTAA"); // [3000, 3018)
        genome.push_str(&"N".repeat(100));
        provider.add_genomic_sequence("chr1", genome);
        (projector, provider)
    }

    /// Fixture for the #1070 three-member reconvergence case. CDS
    /// `ATGGATTATAAACCCGGGTAA` = Met-Asp-Tyr-Lys-Pro-Gly-Ter (21 nt, 7 codons).
    /// Used to verify that two frame-restoring members (`c.4del` + `c.6_7insT`,
    /// −1 then +1) followed by an in-frame nonsense delins (`c.10_12delinsTGA`,
    /// codon 4 → stop) yield a bounded in-frame stop-delins, not a frameshift.
    fn make_three_member_provider_and_projector() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_TRIP.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TRIPGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[4000, 4021, 0, 21]],
                cds_start: Some(0),
                cds_end: Some(21),
                gene_id: None,
                protein: Some("NP_TRIP.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);
        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_TRIP.1".to_string(),
            gene_symbol: Some("TRIPGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ATGGATTATAAACCCGGGTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(21),
            exons: vec![Exon::new(1, 1, 21)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(4000),
            genomic_end: Some(4020),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let mut genome = String::new();
        genome.push_str(&"N".repeat(4000));
        genome.push_str("ATGGATTATAAACCCGGGTAA"); // [4000, 4021)
        genome.push_str(&"N".repeat(100));
        provider.add_genomic_sequence("chr1", genome);
        (projector, provider)
    }

    /// Provider with two longer plus-strand CDS transcripts for the #855 in-cis
    /// protein-combination tests:
    /// - `NM_DELINS.1` = "ATGGATTATTAA" (Met-Asp-Tyr-Stop) — adjacent-codon subs
    ///   and an in-cis frameshift.
    /// - `NM_SEP.1` = "ATGGATTATTGCTAA" (Met-Asp-Tyr-Cys-Stop) — subs separated by
    ///   an unchanged residue.
    fn make_multicodon_provider_and_projector() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_DELINS.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("DELINSGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1012, 0, 12]],
                cds_start: Some(0),
                cds_end: Some(12),
                gene_id: None,
                protein: Some("NP_DELINS.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        cdot.add_transcript(
            "NM_SEP.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("SEPGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[2000, 2015, 0, 15]],
                cds_start: Some(0),
                cds_end: Some(15),
                gene_id: None,
                protein: Some("NP_SEP.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_DELINS.1".to_string(),
            gene_symbol: Some("DELINSGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ATGGATTATTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(12),
            exons: vec![Exon::new(1, 1, 12)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1011),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_SEP.1".to_string(),
            gene_symbol: Some("SEPGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ATGGATTATTGCTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(15),
            exons: vec![Exon::new(1, 1, 15)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(2000),
            genomic_end: Some(2014),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // Genomic sequence so the genomic-projection step of each member resolves.
        provider.add_genomic_sequence("chr1", multicodon_genome());
        (projector, provider)
    }

    /// The `chr1` contig backing [`make_multicodon_provider_and_projector`]:
    /// N*1000 + DELINS CDS + filler + SEP CDS + tail (plus strand → genomic
    /// bases equal the transcript bases at each exon offset).
    fn multicodon_genome() -> String {
        let mut genome = String::new();
        genome.push_str(&"N".repeat(1000));
        genome.push_str("ATGGATTATTAA"); // [1000, 1012)
        genome.push_str(&"N".repeat(2000 - 1012));
        genome.push_str("ATGGATTATTGCTAA"); // [2000, 2015)
        genome.push_str(&"N".repeat(100));
        genome
    }

    /// Register the multicodon fixture's `chr1` contig as a **CDS-less
    /// transcript record**, which is what a
    /// real `MultiFastaProvider` serves when asked for a chromosome accession:
    /// `get_transcript` resolves the contig out of the genome FASTA index, finds
    /// no cdot record and no supplemental CDS for it, and returns
    /// `TranscriptMetadata::default()` — an `Ok` carrying `cds_start: None` and
    /// an empty exon table (`multi_fasta.rs`'s `get_supplemental_cds_info`).
    ///
    /// Without this the mock answers `ReferenceNotFound` for a bare contig, so
    /// `cached_get_transcript_for_variant`'s fallback to `get_transcript` fires
    /// and resolves the *right* transcript anyway — which makes #2127
    /// structurally unreachable on a `JsonProvider` and any guard against it
    /// vacuous. Only `cds_start: None` is load-bearing (the codon-frame exon
    /// guard returns `false` on it before reading the exon table); the sequence
    /// and empty exons are carried so the record matches what the real provider
    /// builds.
    fn register_multicodon_contig_as_cds_less_transcript(provider: &mut MockProvider) {
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "chr1".to_string(),
            gene_symbol: None,
            strand: TxStrand::Plus,
            sequence: Some(multicodon_genome()),
            cds_start: None,
            cds_end: None,
            exons: Vec::new(),
            chromosome: None,
            genomic_start: None,
            genomic_end: None,
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
    }

    /// Provider for the #1076 intron-split-codon test: `NM_SPLIT.1`, a two-exon
    /// plus-strand transcript whose CDS is `ATGGATTATTAA` (Met-Asp-Tyr-Stop) but
    /// whose codon 2 (`GAT`, `c.4_6`) is split across an intron — `c.4` is the
    /// last base of exon 1 and `c.5_6` open exon 2, ~100 bp away on the genome.
    /// Two same-codon substitutions (`c.4` + `c.6`) are therefore far apart on the
    /// genome and never coalesce, yet must still combine at the codon level.
    ///
    /// cdot 0-based exons: exon 1 = genome `[1000,1004)` ↔ tx `[0,4)` (c.1-4);
    /// exon 2 = genome `[1100,1108)` ↔ tx `[4,12)` (c.5-12). In this fixture
    /// `c.4` maps to `g.1003` (last exonic base of exon 1) and `c.6` to `g.1102`.
    fn make_intron_split_codon_provider_and_projector() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_SPLIT.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("SPLITGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1004, 0, 4], [1100, 1108, 4, 12]],
                cds_start: Some(0),
                cds_end: Some(12),
                gene_id: None,
                protein: Some("NP_SPLIT.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_SPLIT.1".to_string(),
            gene_symbol: Some("SPLITGENE".to_string()),
            strand: TxStrand::Plus,
            // Spliced CDS (introns removed): Met-Asp-Tyr-Stop.
            sequence: Some("ATGGATTATTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(12),
            exons: vec![
                Exon::with_genomic(1, 1, 4, 1001, 1004),
                Exon::with_genomic(2, 5, 12, 1101, 1108),
            ],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1001),
            genomic_end: Some(1108),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // Genome: exon-1 bases at [1000,1004), exon-2 bases at [1100,1108), so the
        // genomic base at each exonic position equals the spliced transcript base.
        let mut genome = String::new();
        genome.push_str(&"N".repeat(1000));
        genome.push_str("ATGG"); // exon 1, genome [1000,1004) = c.1-4
        genome.push_str(&"N".repeat(1100 - 1004)); // intron
        genome.push_str("ATTATTAA"); // exon 2, genome [1100,1108) = c.5-12
        genome.push_str(&"N".repeat(100));
        provider.add_genomic_sequence("chr1", genome);
        (projector, provider)
    }

    /// Provider for the two-candidate-pair exon guard: `NM_SPLIT2.1`, a
    /// two-exon plus-strand transcript whose CDS is
    /// `ATGGATTATGATTATTATTAA` (Met-Asp-Tyr-Asp-Tyr-Tyr-Stop).
    ///
    /// Codon 2 (`c.4_6`) sits wholly inside exon 1, while codon 4 (`c.10_12`)
    /// is split by the intron — `c.10` ends exon 1 and `c.11_12` open exon 2.
    /// So a four-member allele can carry **two** gap-of-one same-codon pairs
    /// whose exon verdicts differ, which is the shape
    /// [`super::codon_exception::coding_codon_pairs`] has to surface in full:
    /// answering only for the first pair guards one and leaves the other to be
    /// merged unchecked by the normalizer, which merges every qualifying pair.
    ///
    /// cdot exons: exon 1 = genome `[1000,1010)` ↔ tx `[0,10)` (c.1-10); exon 2
    /// = genome `[1100,1111)` ↔ tx `[10,21)` (c.11-21). Read the same way
    /// [`make_intron_split_codon_provider_and_projector`] is — its `c.4` is
    /// `g.1003` — so `c.4` is `g.1003`, `c.6` is `g.1005`, `c.10` is `g.1009`
    /// (the last base of exon 1) and `c.12` is `g.1101`.
    fn make_two_pair_split_codon_provider_and_projector() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_SPLIT2.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("SPLITGENE2".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1010, 0, 10], [1100, 1111, 10, 21]],
                cds_start: Some(0),
                cds_end: Some(21),
                gene_id: None,
                protein: Some("NP_SPLIT2.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_SPLIT2.1".to_string(),
            gene_symbol: Some("SPLITGENE2".to_string()),
            strand: TxStrand::Plus,
            // Spliced CDS (introns removed).
            sequence: Some("ATGGATTATGATTATTATTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(21),
            exons: vec![
                Exon::with_genomic(1, 1, 10, 1000, 1009),
                Exon::with_genomic(2, 11, 21, 1100, 1110),
            ],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1110),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // The exonic bases sit where the cdot entries above place them, so the
        // genomic base at each exonic position equals the spliced transcript
        // base and no alignment gap is inferred: exon 1 at `g.1000-1009`, exon 2
        // at `g.1100-1110` (1-based).
        let mut genome = String::new();
        genome.push_str(&"N".repeat(999));
        genome.push_str("ATGGATTATG"); // exon 1, g.1000-1009 = c.1-10
        genome.push_str(&"N".repeat(1099 - 1009)); // intron
        genome.push_str("ATTATTATTAA"); // exon 2, g.1100-1110 = c.11-21
        genome.push_str(&"N".repeat(100));
        provider.add_genomic_sequence("chr1", genome);
        (projector, provider)
    }

    fn make_minus_strand_provider_and_projector() -> (Projector, MockProvider) {
        // Same 9bp CDS on chr1, but transcript is on the minus strand.
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_TEST_MINUS.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TESTGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Minus,
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: Some("NP_TEST_MINUS.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_TEST_MINUS.1".to_string(),
            gene_symbol: Some("TESTGENE".to_string()),
            strand: TxStrand::Minus,
            sequence: Some("ATGCGCTAA".to_string()), // CDS as the transcript reads it
            cds_start: Some(1),                      // 1-based inclusive per Transcript convention
            cds_end: Some(9),
            exons: vec![Exon::new(1, 1, 9)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1008),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{}TTAGCGCAT{}", prefix, suffix));
        (projector, provider)
    }

    /// Build a two-transcript setup for project_all tests.
    ///
    /// NM_TX1.1: chr1 [1000,1009), plus strand, 9bp CDS "ATGCGCTAA"
    /// NM_TX2.1: chr1 [1000,1009), plus strand, 9bp CDS "ATGCGCTAA" (same region)
    ///           NM_TX2.1 is registered as MANE Select so it sorts first.
    fn make_two_transcript_setup() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_TX1.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("GENE1".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: Some("NP_TX1.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        cdot.add_transcript(
            "NM_TX2.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("GENE1".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: Some("NP_TX2.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot)
            // Make NM_TX2.1 the MANE Select so it sorts first.
            .with_mane(vec!["NM_TX2.1".to_string()], vec![]);

        let mut provider = MockProvider::new();
        for id in ["NM_TX1.1", "NM_TX2.1"] {
            provider.add_transcript(Transcript {
                cds_start_incomplete: false,
                id: id.to_string(),
                gene_symbol: Some("GENE1".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("ATGCGCTAA".to_string()),
                cds_start: Some(1),
                cds_end: Some(9),
                exons: vec![Exon::new(1, 1, 9)],
                chromosome: Some("chr1".to_string()),
                genomic_start: Some(1000),
                genomic_end: Some(1008),
                genome_build: Default::default(),
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            });
        }
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{}{}{}", prefix, "ATGCGCTAA", suffix));
        (projector, provider)
    }

    /// Like [`make_two_transcript_setup`] but seeds three transcripts on the
    /// *same* locus to exercise the #656 enumeration policy end-to-end through
    /// the `project_*_all` fan-out:
    /// - `NM_TX1.1` and `NM_TX1.2` — superseded/current versions of one curated
    ///   base accession (only `.2` should survive the version collapse);
    /// - `XM_TX9.1` — a predicted model that should be dropped because a curated
    ///   transcript covers the same locus.
    ///
    /// So a curated set of exactly `{NM_TX1.2}` is expected, versus the three
    /// overlapping records cdot reports.
    #[cfg(test)]
    fn make_curated_enumeration_setup() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        for id in ["NM_TX1.1", "NM_TX1.2", "XM_TX9.1"] {
            cdot.add_transcript(
                id.to_string(),
                CdotTranscript {
                    cds_start_incomplete: false,
                    gene_name: Some("GENE1".to_string()),
                    contig: "chr1".to_string(),
                    strand: ProvStrand::Plus,
                    exons: vec![[1000, 1009, 0, 9]],
                    cds_start: Some(0),
                    cds_end: Some(9),
                    gene_id: None,
                    protein: None,
                    exon_cigars: Vec::new(),
                },
            );
        }
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        for id in ["NM_TX1.1", "NM_TX1.2", "XM_TX9.1"] {
            provider.add_transcript(Transcript {
                cds_start_incomplete: false,
                id: id.to_string(),
                gene_symbol: Some("GENE1".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("ATGCGCTAA".to_string()),
                cds_start: Some(1),
                cds_end: Some(9),
                exons: vec![Exon::new(1, 1, 9)],
                chromosome: Some("chr1".to_string()),
                genomic_start: Some(1000),
                genomic_end: Some(1008),
                genome_build: Default::default(),
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            });
        }
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{}{}{}", prefix, "ATGCGCTAA", suffix));
        (projector, provider)
    }

    /// Like [`make_two_transcript_setup`] but with the transcripts placed on an
    /// `NC_` accession contig (`NC_000001.11`) rather than the `chr1` alias, so
    /// an `NG_` `GenomicPlacement` (whose `nc` field is an `NC_` accession) maps
    /// onto the same contig the projector indexes. Used to exercise the
    /// NG_-genomic-input fan-out path (#480 inverse).
    #[cfg(test)]
    fn make_nc_two_transcript_setup() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        for (id, np) in [("NM_TX1.1", "NP_TX1.1"), ("NM_TX2.1", "NP_TX2.1")] {
            cdot.add_transcript(
                id.to_string(),
                CdotTranscript {
                    cds_start_incomplete: false,
                    gene_name: Some("GENE1".to_string()),
                    contig: "NC_000001.11".to_string(),
                    strand: ProvStrand::Plus,
                    exons: vec![[1000, 1009, 0, 9]],
                    cds_start: Some(0),
                    cds_end: Some(9),
                    gene_id: None,
                    protein: Some(np.to_string()),
                    exon_cigars: Vec::new(),
                },
            );
        }
        let projector = Projector::new(cdot).with_mane(vec!["NM_TX2.1".to_string()], vec![]);

        let mut provider = MockProvider::new();
        for id in ["NM_TX1.1", "NM_TX2.1"] {
            provider.add_transcript(Transcript {
                cds_start_incomplete: false,
                id: id.to_string(),
                gene_symbol: Some("GENE1".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("ATGCGCTAA".to_string()),
                cds_start: Some(1),
                cds_end: Some(9),
                exons: vec![Exon::new(1, 1, 9)],
                chromosome: Some("NC_000001.11".to_string()),
                genomic_start: Some(1000),
                genomic_end: Some(1008),
                genome_build: Default::default(),
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            });
        }
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence(
            "NC_000001.11",
            format!("{}{}{}", prefix, "ATGCGCTAA", suffix),
        );
        // The NG_ parent's own sequence (NG_900.1 base 1..9 == NC 1000..1008),
        // so normalization of an NG_-relative input resolves its reference.
        provider.add_genomic_sequence("NG_900.1", "ATGCGCTAA".to_string());
        (projector, provider)
    }

    /// A bare `NG_<n>:g.` input must enumerate the transcripts overlapping that
    /// NG_ position by translating the NG_-relative coordinate into the
    /// chromosome frame via the parent's [`GenomicPlacement`] (#480 inverse),
    /// then projecting onto each overlapping transcript. Pre-fix
    /// `extract_contig_and_pos` used the bare NG_ accession as the contig, which
    /// the projector cannot map, so `project_variant_all` returned `[]`.
    #[test]
    fn project_variant_all_enumerates_transcripts_for_ng_genomic_input() {
        let (projector, mut provider) = make_nc_two_transcript_setup();
        // NG_900.1 placed on NC_000001.11, plus strand, NG_ base 1 == nc 1000.
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 1008,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        let vp = VariantProjector::new(projector, provider);

        // NG_900.1:g.4C>A — NG_ base 4 == nc 1003 == c.4 of the CDS.
        let results = vp
            .project_all("NG_900.1:g.4C>A")
            .expect("project_all should enumerate transcripts for an NG_ genomic input");

        assert_eq!(
            results.len(),
            2,
            "expected both transcripts overlapping the NG_ position, got {:?}",
            results.iter().map(|p| &p.transcript_id).collect::<Vec<_>>()
        );
    }

    /// #637: a legacy gene-model selector on a genomic reference
    /// (`NG_900.1(GENE1_v001):c.…`) resolves to the gene's transcript via the
    /// normalize-first step in projection, so it no longer fails with
    /// "Reference not found: NG_900.1" — it projects onto the resolved `NM_`.
    #[test]
    fn legacy_gene_model_selector_projects_via_normalize_rewrite() {
        let (projector, mut provider) = make_nc_two_transcript_setup();
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 1008,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        provider.add_legacy_gene_model("GENE1", "NM_TX2.1");
        let vp = VariantProjector::new(projector, provider);

        let proj = vp
            .project("NG_900.1(GENE1_v001):c.4C>A", "NM_TX2.1")
            .expect("legacy gene-model selector must resolve and project, not error on NG_");
        let coding = proj
            .coding
            .as_ref()
            .expect("coding axis present")
            .to_string();
        assert!(
            coding.contains("NM_TX2.1"),
            "the GENE1_v001 selector must resolve to the transcript: {coding}"
        );
    }

    #[test]
    fn legacy_gene_model_selector_projects_against_self_derived_target() {
        // Realistic CLI / conformance-harness path (#783): the projection target
        // is derived from the *raw* input accession via `transcript_accession()`.
        // For an `NG_(GENE_v001)` legacy selector the transcript slot is the
        // genomic ref itself (`NG_900.1`), not a transcript — unlike `NG_(NM_)`,
        // whose `transcript_accession()` already returns the inner `NM_`.
        // Normalization resolves the selector to `NM_TX2.1` (#637); without
        // reconciling the target against the resolved transcript, this
        // self-projection tripped the transcript_id-mismatch guard.
        let (projector, mut provider) = make_nc_two_transcript_setup();
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 1008,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        provider.add_legacy_gene_model("GENE1", "NM_TX2.1");
        let vp = VariantProjector::new(projector, provider);

        let variant = crate::parse_hgvs("NG_900.1(GENE1_v001):c.4C>A").unwrap();
        // Derive the target exactly as the CLI and conformance harness do.
        let target = variant.accession().unwrap().transcript_accession();
        assert_eq!(
            target, "NG_900.1",
            "the raw LOVD selector form's transcript slot is the genomic ref"
        );

        let proj = vp
            .project_variant(&variant, &target)
            .expect("self-projection of a legacy selector must resolve, not mismatch");
        let coding = proj
            .coding
            .as_ref()
            .expect("coding axis present")
            .to_string();
        assert!(
            coding.contains("NM_TX2.1"),
            "the GENE1_v001 selector must resolve to the transcript: {coding}"
        );
    }

    /// #652: a range-reference insertion (`ins<start>_<end>`) on an `NG_`
    /// genomic input must resolve to the literal parent bases — the range-ref
    /// endpoints are in the `NG_` parent frame and, if left unresolved through
    /// the de-anchor into the `NC_` frame, would be fetched against the `NC_`
    /// accession and come back as `insNNN…`.
    #[test]
    fn deanchor_resolves_ng_range_reference_insertion_to_literal() {
        let mut provider = MockProvider::new();
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 30000,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        // NG_900.1 parent sequence: bases 4300..=4320 (1-based) are the insert.
        let insert = "GTCCTGTGCTCATTATCTGGC"; // 21 bases
        let mut seq = vec![b'A'; 4299];
        seq.extend_from_slice(insert.as_bytes());
        provider.add_genomic_sequence("NG_900.1", String::from_utf8(seq).unwrap());

        let vp = VariantProjector::new(Projector::new(CdotMapper::new()), provider);
        let variant = crate::parse_hgvs("NG_900.1:g.5207_5208ins4300_4320").unwrap();
        let (deanchored, parent) = vp.deanchor_genomic_parent_input(&variant).unwrap();

        assert_eq!(
            parent.as_ref().map(|a| a.full()),
            Some("NG_900.1".to_string())
        );
        let rendered = deanchored.to_string();
        assert!(
            rendered.contains(&format!("ins{insert}")),
            "expected the literal parent bases, got: {rendered}"
        );
        assert!(
            !rendered.contains("insN"),
            "must not emit insNNN (unresolved range reference): {rendered}"
        );
    }

    /// #652, minus-strand placement: the range reference is resolved to the
    /// literal parent bases in the parent frame, then the existing strand
    /// transform reverse-complements that literal for the `NC_` frame (the same
    /// path a literal `insACGT` already takes), never `insNNN`.
    #[test]
    fn deanchor_resolves_ng_range_reference_insertion_minus_strand() {
        let mut provider = MockProvider::new();
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 30000,
                strand: crate::reference::Strand::Minus,
                gaps: Vec::new(),
            },
        );
        let insert = "GTCCTGTGCTCATTATCTGGC"; // parent bases 4300..=4320
        let revcomp = "GCCAGATAATGAGCACAGGAC"; // reverse-complement of `insert`
        let mut seq = vec![b'A'; 4299];
        seq.extend_from_slice(insert.as_bytes());
        provider.add_genomic_sequence("NG_900.1", String::from_utf8(seq).unwrap());

        let vp = VariantProjector::new(Projector::new(CdotMapper::new()), provider);
        let variant = crate::parse_hgvs("NG_900.1:g.5207_5208ins4300_4320").unwrap();
        let (deanchored, _) = vp.deanchor_genomic_parent_input(&variant).unwrap();
        let rendered = deanchored.to_string();
        assert!(
            rendered.contains(&format!("ins{revcomp}")),
            "expected the reverse-complemented literal, got: {rendered}"
        );
        assert!(
            !rendered.contains("insN"),
            "must not emit insNNN: {rendered}"
        );
    }

    /// #652, `delins` range reference: `canonicalize_insertion_expand` and the
    /// production doc-comment explicitly handle `delins<start>_<end>`, so a
    /// `delins`-shaped range-ref input must also resolve to the literal parent
    /// bases (never `insNNN…`), exercising the named-but-otherwise-untested edit
    /// kind alongside the plain `Insertion` cases above.
    #[test]
    fn deanchor_resolves_ng_range_reference_delins_to_literal() {
        let mut provider = MockProvider::new();
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 30000,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        // NG_900.1 parent sequence: bases 4300..=4320 (1-based) are the insert.
        let insert = "GTCCTGTGCTCATTATCTGGC"; // 21 bases
        let mut seq = vec![b'A'; 4299];
        seq.extend_from_slice(insert.as_bytes());
        provider.add_genomic_sequence("NG_900.1", String::from_utf8(seq).unwrap());

        let vp = VariantProjector::new(Projector::new(CdotMapper::new()), provider);
        let variant = crate::parse_hgvs("NG_900.1:g.5207_5208delins4300_4320").unwrap();
        let (deanchored, parent) = vp.deanchor_genomic_parent_input(&variant).unwrap();

        assert_eq!(
            parent.as_ref().map(|a| a.full()),
            Some("NG_900.1".to_string())
        );
        let rendered = deanchored.to_string();
        assert!(
            rendered.contains(&format!("delins{insert}")),
            "expected the literal parent bases, got: {rendered}"
        );
        assert!(
            !rendered.contains("insN"),
            "must not emit insNNN (unresolved range reference): {rendered}"
        );
    }

    /// For an `NG_`-genomic input, each per-transcript coding and protein
    /// description must be framed under the original `NG_` parent
    /// (`NG_900.1(NM_TX1.1):c.…` / `NG_900.1(NP_TX1.1):p.…`), matching the
    /// mutalyzer corpus, rather than the bare transcript or the de-anchored
    /// `NC_` accession used internally for projection.
    #[test]
    fn project_variant_all_frames_coding_protein_under_ng_parent() {
        let (projector, mut provider) = make_nc_two_transcript_setup();
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 1008,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        let vp = VariantProjector::new(projector, provider);

        let results = vp
            .project_all("NG_900.1:g.4C>A")
            .expect("project_all should succeed for an NG_ genomic input");

        let coding_strings: Vec<String> = results
            .iter()
            .filter_map(|r| r.coding.as_ref().map(|c| c.to_string()))
            .collect();
        assert!(
            !coding_strings.is_empty(),
            "expected at least one coding description"
        );
        for c in &coding_strings {
            assert!(
                c.starts_with("NG_900.1("),
                "coding description should be framed under the NG_ parent, got {c:?}"
            );
        }
        for r in &results {
            if let Some(p) = r.protein.as_ref().map(|p| p.to_string()) {
                assert!(
                    p.starts_with("NG_900.1("),
                    "protein description should be framed under the NG_ parent, got {p:?}"
                );
            }
            // The genomic description is re-anchored back into the NG_ frame
            // (NG_ base 4 == nc 1003), so it reads `NG_900.1:g.4…`.
            if let Some(g) = r.genomic.as_ref().map(|g| g.to_string()) {
                assert!(
                    g.starts_with("NG_900.1:g.4"),
                    "genomic description should be in the NG_ frame, got {g:?}"
                );
            }
        }
    }

    /// A transcript-coordinate input carrying an `NG_` `genomic_context`
    /// (`NG_900.1(NM_TX1.1):c.4C>A`) must, like a bare `NG_:g.` input, enumerate
    /// the overlapping transcripts and frame each description under the `NG_`
    /// parent — not return only the input transcript, bare (#646 / Mode A).
    #[test]
    fn project_variant_all_frames_coding_input_with_ng_context() {
        let (projector, mut provider) = make_nc_two_transcript_setup();
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 1008,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        let vp = VariantProjector::new(projector, provider);

        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::CdsInterval;
        use crate::hgvs::location::CdsPos;
        use crate::hgvs::variant::CdsVariant;
        // NG_900.1(NM_TX1.1):c.4C>A — c. input carrying an NG_ genomic_context.
        let cds = CdsVariant {
            accession: parse_accession("NM_TX1.1").with_genomic_context(Accession::new(
                "NG",
                "900",
                Some(1),
            )),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let v = HgvsVariant::Cds(cds);
        let results = vp
            .project_variant_all(&v)
            .expect("project_all should succeed for a c. input with NG_ context");

        // Both overlapping transcripts are enumerated.
        let txs: Vec<&str> = results.iter().map(|r| r.transcript_id.as_str()).collect();
        assert!(
            txs.contains(&"NM_TX1.1") && txs.contains(&"NM_TX2.1"),
            "expected both transcripts enumerated, got {txs:?}"
        );
        // Every coding description is framed under the NG_ parent.
        for r in &results {
            if let Some(c) = r.coding.as_ref().map(|c| c.to_string()) {
                assert!(
                    c.starts_with("NG_900.1("),
                    "coding should be framed under the NG_ parent, got {c:?}"
                );
            }
        }
    }

    /// The same fan-out with an edit the `n.` axis splits (#1712): codon 2 is
    /// `CGC`, and `c.4_6delinsAGA` changes its first and third bases. `c.`
    /// keeps the one-codon merge, while `n.` is re-derived on its frameless
    /// reference into a two-member allele. Every member of that allele must be
    /// framed under the requested `NG_` parent, like the `c.` axis beside it.
    #[test]
    fn project_variant_all_frames_a_split_noncoding_axis_under_ng_context() {
        let (projector, mut provider) = make_nc_two_transcript_setup();
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 1008,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        let vp = VariantProjector::new(projector, provider);

        let v = crate::hgvs::parser::parse_hgvs("NG_900.1(NM_TX1.1):c.4_6delinsAGA")
            .expect("input parses");
        let results = vp
            .project_variant_all(&v)
            .expect("project_all should succeed for a c. input with NG_ context");
        let tx1 = results
            .iter()
            .find(|r| r.transcript_id == "NM_TX1.1")
            .expect("NM_TX1.1 enumerated");

        assert_eq!(
            tx1.coding.as_ref().map(|c| c.to_string()).as_deref(),
            Some("NG_900.1(NM_TX1.1):c.4_6delinsAGA"),
            "the c. axis keeps the one-codon merge, framed under the NG_ parent"
        );
        assert_eq!(
            tx1.noncoding.as_ref().map(|n| n.to_string()).as_deref(),
            Some("NG_900.1(NM_TX1.1):n.[4C>A;6C>A]"),
            "the split n. axis is framed under the NG_ parent on every member"
        );
    }

    /// An allele member whose `n.` axis is re-derived into several edits (#1712)
    /// must not leave a bracket inside the allele's bracket. Codon 2 is `CGC`,
    /// so `c.4_6delinsAGA` re-derives to `n.[4C>A;6C>A]`; beside `c.8A>G` in cis
    /// the three edits are on one molecule and form one flat allele, the shape a
    /// `g.` input's own genomic axis already takes. Unfolded it rendered
    /// `[NC_000001.11(NM_TX1.1):n.[4C>A;6C>A];NC_000001.11(NM_TX1.1):n.8A>G]`.
    #[test]
    fn a_split_member_folds_into_its_cis_allele_on_the_noncoding_axis() {
        let (projector, provider) = make_nc_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);
        let expected = "NC_000001.11(NM_TX1.1):n.[4C>A;6C>A;8A>G]";
        for input in [
            "NC_000001.11(NM_TX1.1):c.[4_6delinsAGA;8A>G]",
            "NC_000001.11:g.[1003_1005delinsAGA;1007A>G]",
        ] {
            let v = crate::hgvs::parser::parse_hgvs(input).expect("input parses");
            let noncoding = vp
                .project_variant(&v, "NM_TX1.1")
                .expect("the allele projects")
                .noncoding
                .expect("every member carries an n. form")
                .to_string();
            assert_eq!(noncoding, expected, "{input}");
            assert_eq!(
                crate::hgvs::parser::parse_hgvs(&noncoding)
                    .expect("the folded allele reads back")
                    .to_string(),
                expected
            );
        }
    }

    /// In trans the members are separate haplotypes, and a haplotype of two
    /// edits is exactly what a cis allele nested in a trans allele denotes
    /// (`DNA/alleles.md`), so the split member is kept whole.
    #[test]
    fn a_split_member_stays_one_haplotype_in_a_trans_allele_on_the_noncoding_axis() {
        let (projector, provider) = make_nc_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);
        let v = crate::hgvs::parser::parse_hgvs("NC_000001.11(NM_TX1.1):c.[4_6delinsAGA];[8A>G]")
            .expect("input parses");
        assert_eq!(
            vp.project_variant(&v, "NM_TX1.1")
                .expect("the allele projects")
                .noncoding
                .expect("every member carries an n. form")
                .to_string(),
            "NC_000001.11(NM_TX1.1):n.[4C>A;6C>A];[8A>G]"
        );
    }

    /// Under any other phase a member of several edits has no flat form —
    /// `n.[4C>A;6C>A](;)8A>G` does not parse, and what does read back nests one
    /// allele in another — so the `n.` axis is declined with that reason. The
    /// `c.` axis is unaffected.
    #[test]
    fn a_split_member_declines_the_noncoding_axis_of_a_phase_unknown_allele() {
        let (projector, provider) = make_nc_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);
        let v = crate::hgvs::parser::parse_hgvs("NC_000001.11(NM_TX1.1):c.[4_6delinsAGA(;)8A>G]")
            .expect("input parses");
        let projection = vp
            .project_variant(&v, "NM_TX1.1")
            .expect("the allele projects");
        assert!(projection.coding.is_some(), "the c. axis is unaffected");
        assert!(
            projection.noncoding.is_none(),
            "got {:?}",
            projection.noncoding.as_ref().map(|n| n.to_string())
        );
        let reason = projection
            .axis_decline_reasons
            .noncoding
            .expect("the decline carries its reason");
        assert!(reason.contains("several edits"), "reason: {reason}");
    }

    /// Coexistence of the #646 cross-isoform enumeration with the #655 graceful
    /// decline. A `c.` input carrying an `NG_` `genomic_context` is de-anchored
    /// into the chromosome frame and enumerated against the overlapping
    /// transcripts, each re-framed under the parent (#646). Here the registered
    /// placement spans a region disjoint from where the transcripts actually map
    /// (chr 1003), so the genomic axis cannot be re-anchored into the parent
    /// frame. Rather than failing the whole projection (the #646 enumerate path)
    /// or stamping the parent accession on an out-of-frame chromosome coordinate
    /// (invalid HGVS, #655), `project_variant_all` returns the transcript-relative
    /// coding/protein forms framed under the parent and drops only the genomic
    /// axis (`None`). This locks in that #646 (enumerate) and #655 (graceful
    /// decline) coexist: `frame_projection_owned` degrades the unframable axis
    /// via `reanchor_genome_to_parent` instead of hard-erroring.
    #[test]
    fn project_variant_all_drops_genomic_axis_but_still_enumerates_under_ng_parent() {
        let (projector, mut provider) = make_nc_two_transcript_setup();
        // Placement exists (so de-anchor enumerates) but its span [2000, 2010]
        // is disjoint from chr 1003 where the transcripts map, so the genomic
        // re-anchor `nc_to_parent(1003)` declines and the axis is dropped.
        provider.add_genomic_placement(
            "NG_900.1",
            crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 2000,
                nc_end: 2010,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            },
        );
        let vp = VariantProjector::new(projector, provider);

        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::CdsInterval;
        use crate::hgvs::location::CdsPos;
        use crate::hgvs::variant::CdsVariant;
        let cds = CdsVariant {
            accession: parse_accession("NM_TX1.1").with_genomic_context(Accession::new(
                "NG",
                "900",
                Some(1),
            )),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let v = HgvsVariant::Cds(cds);
        let results = vp
            .project_variant_all(&v)
            .expect("enumerate path must degrade the unframable genomic axis, not hard-error");

        // Enumeration still finds the overlapping transcripts (#646 path alive).
        let txs: Vec<&str> = results.iter().map(|r| r.transcript_id.as_str()).collect();
        assert!(
            txs.contains(&"NM_TX1.1") && txs.contains(&"NM_TX2.1"),
            "expected both transcripts enumerated, got {txs:?}"
        );
        for r in &results {
            // The genomic axis is dropped — it cannot be expressed in the parent
            // frame — rather than emitting a chromosome coordinate under NG_900.1.
            assert!(
                r.genomic.is_none(),
                "genomic axis should be dropped when it cannot be re-anchored, got: {:?}",
                r.genomic
            );
            // The coding axis survives, re-framed under the NG_ parent.
            if let Some(c) = r.coding.as_ref().map(|c| c.to_string()) {
                assert!(
                    c.starts_with("NG_900.1("),
                    "coding should be framed under the NG_ parent, got {c:?}"
                );
            }
        }
    }

    // -------------------------------------------------------------------------
    // Cache identity tests
    // -------------------------------------------------------------------------

    /// Build a minimal coding HgvsVariant pointing at `transcript_id` for use
    /// in `cached_ref_translation` tests. The variant's `accession` carries
    /// `genomic_context = ctx`, so `parent_key_for` returns the same string
    /// the production code would derive at projection time.
    #[cfg(test)]
    fn make_coding_variant(transcript_id: &str, ctx: Option<Accession>) -> HgvsVariant {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};

        let mut accession = parse_accession(transcript_id);
        if let Some(parent) = ctx {
            accession = accession.with_genomic_context(parent);
        }
        HgvsVariant::Cds(CdsVariant {
            accession,
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        })
    }

    /// Two consecutive `cached_ref_translation` calls for the same
    /// `(transcript_id, parent_accession)` pair must return the same
    /// `Arc<RefProteinBundle>` (pointer-equal). Catches any future
    /// regression that accidentally rebuilds the bundle per call.
    #[test]
    fn cached_ref_translation_returns_same_arc() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let tx = vp
            .cached_get_transcript("NM_TEST.1")
            .expect("transcript fetch");
        let variant = make_coding_variant("NM_TEST.1", None);
        let a = vp
            .cached_ref_translation(&variant, "NM_TEST.1", &tx)
            .expect("first translation");
        let b = vp
            .cached_ref_translation(&variant, "NM_TEST.1", &tx)
            .expect("second translation");
        assert!(
            Arc::ptr_eq(&a, &b),
            "ref-protein cache must return the same Arc for repeated lookups"
        );
        // ATGCGCTAA = Met-Arg-Ter; translate_full_cds stops before the Ter.
        assert_eq!(a.ref_protein.len(), 2);
        assert_eq!(a.ref_protein_with_stop.len(), 3);
    }

    /// Two `cached_ref_translation` lookups for the same `transcript_id`
    /// but different parent `genomic_context` accessions must produce
    /// distinct cache entries (different `Arc`s). Without parent-aware
    /// keying the second call would reuse the bundle built for the first
    /// parent, which can poison indel protein predictions once the
    /// underlying transcript resolves to a different cdot build under
    /// each parent (issue #332).
    #[test]
    fn cached_ref_translation_is_parent_aware() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let tx = vp
            .cached_get_transcript("NM_TEST.1")
            .expect("transcript fetch");

        let v_none = make_coding_variant("NM_TEST.1", None);
        let v_ng1 = make_coding_variant("NM_TEST.1", Some(Accession::new("NG", "TEST", Some(1))));
        let v_ng2 = make_coding_variant("NM_TEST.1", Some(Accession::new("NG", "TEST", Some(2))));

        let b_none = vp
            .cached_ref_translation(&v_none, "NM_TEST.1", &tx)
            .expect("no-parent bundle");
        let b_ng1 = vp
            .cached_ref_translation(&v_ng1, "NM_TEST.1", &tx)
            .expect("NG_TEST.1 bundle");
        let b_ng2 = vp
            .cached_ref_translation(&v_ng2, "NM_TEST.1", &tx)
            .expect("NG_TEST.2 bundle");

        // Each parent identity must occupy its own cache slot.
        assert!(
            !Arc::ptr_eq(&b_none, &b_ng1),
            "no-parent and NG-parented entries must not collide"
        );
        assert!(
            !Arc::ptr_eq(&b_ng1, &b_ng2),
            "two distinct NG parents must produce distinct cache entries"
        );

        // Re-querying with the same parent must still hit the cache.
        let b_ng1_again = vp
            .cached_ref_translation(&v_ng1, "NM_TEST.1", &tx)
            .expect("NG_TEST.1 bundle (repeat)");
        assert!(
            Arc::ptr_eq(&b_ng1, &b_ng1_again),
            "repeated lookup with the same parent must hit the cache"
        );
    }

    // -------------------------------------------------------------------------
    // Existing tests (preserved)
    // -------------------------------------------------------------------------

    #[test]
    fn project_substitution_minus_strand_revcomps_ref_alt() {
        let (projector, provider) = make_minus_strand_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("chr1:g.1005G>A", "NM_TEST_MINUS.1")
            .expect("minus-strand projection should succeed");
        let c = result
            .coding
            .as_ref()
            .expect("c. should be present")
            .to_string();
        assert!(
            c.contains(":c.4C>T"),
            "expected revcomp c.4C>T for minus strand, got: {}",
            c
        );
        let p = result
            .protein
            .as_ref()
            .expect("p. should be present")
            .to_string();
        assert_eq!(p, "NP_TEST_MINUS.1:p.(Arg2Cys)");
        assert!(!result.is_frameshift);
        assert!(!result.is_intronic);
        assert!(!result.is_utr);
    }

    fn make_intronic_test_data() -> (Projector, MockProvider) {
        make_intronic_test_data_with_incomplete_start(false, false)
    }

    fn make_intronic_test_data_with_incomplete_start(
        incomplete: bool,
        provider_incomplete: bool,
    ) -> (Projector, MockProvider) {
        // Two-exon coding transcript on chr1, plus strand.
        //
        //   Exon 1: genome [1000, 1010), tx [0, 10)  — 10 bp
        //   Intron: genome [1010, 2000)               — 990 bp
        //   Exon 2: genome [2000, 2010), tx [10, 20) — 10 bp (last 2 are pad)
        //
        // CDS: tx [0, 18) → 18 bp → 6 codons: ATG-CGC-AAA-GGG-TAA-CCC
        //   (Met-Arg-Lys-Gly-Stop-Pro)
        //
        // Test position g.1015 is in the intron, 6 bases after the end of exon 1
        // (exon 1 ends at genome 1010, exclusive; last exonic base is g.1009;
        //  distance = 1015-1010+1 = 6).  Maps to c.9+6 or c.10+6 depending on
        // whether tx_end is inclusive or exclusive in the boundary calculation.
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_INTR.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: incomplete,
                gene_name: Some("INTRGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1010, 0, 10], [2000, 2010, 10, 20]],
                cds_start: Some(0),
                cds_end: Some(18),
                gene_id: None,
                protein: Some("NP_INTR.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: provider_incomplete,
            id: "NM_INTR.1".to_string(),
            gene_symbol: Some("INTRGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ATGCGCAAAGGGTAACCC".to_string()), // 18 bp
            cds_start: Some(1),
            cds_end: Some(18),
            exons: vec![Exon::new(1, 1, 10), Exon::new(2, 11, 20)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(2009),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let exon1 = "ATGCGCAAAG"; // 10 bp (genomic positions 1000..1009)
        let intron = "N".repeat(990); // genomic positions 1010..1999 (990 bp)
        let exon2 = "GGTAACCCNN"; // 10 bp pad (genomic positions 2000..2009)
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{prefix}{exon1}{intron}{exon2}{suffix}"));
        (projector, provider)
    }

    #[test]
    fn project_intronic_substitution_no_protein() {
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("NC_000001.11:g.1015A>G", "NM_INTR.1")
            .expect("intronic substitution should project to c. with offset");
        assert!(result.is_intronic, "expected is_intronic=true");
        assert!(result.protein.is_none(), "no p. for intronic substitutions");
        let c = result.coding.as_ref().expect("c. expected").to_string();
        assert!(
            c.contains('+'),
            "expected intronic offset notation (e.g. c.9+6 or c.10+6), got: {}",
            c
        );
    }

    #[test]
    fn project_bare_minus_offset_underflow_declines_length() {
        let (projector, provider) = make_minus_strand_provider_and_projector();
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_MINUS.1".to_string(),
            projector
                .mapper()
                .cdot()
                .get_transcript("NM_TEST_MINUS.1")
                .unwrap()
                .clone(),
        );
        let mut transcript_only = MockProvider::new();
        let mut tx = (*provider.get_transcript("NM_TEST_MINUS.1").unwrap()).clone();
        tx.id = "NM_MINUS.1".to_string();
        transcript_only.add_transcript(tx);
        let vp = VariantProjector::new(Projector::new(cdot), transcript_only);
        for (input, span, frameshift) in [
            ("NM_MINUS.1:c.4_5+2000del", None, false),
            ("NM_MINUS.1:c.4_5+3del", Some(5), true),
            ("NM_MINUS.1:c.4_5+4del", Some(6), false),
        ] {
            let variant = crate::parse_hgvs(input).unwrap();
            assert_eq!(
                vp.bare_transcript_genome_span(&variant, "NM_MINUS.1"),
                span,
                "{input}"
            );
            let result = vp.project_normalized(&variant, "NM_MINUS.1").expect(input);
            assert!(
                result.genomic.is_none(),
                "{input}: bare inputs have no g. axis"
            );
            assert!(
                result.protein.is_none(),
                "{input}: boundary span has no protein"
            );
            assert_eq!(result.is_frameshift, frameshift, "{input}");
        }
    }

    #[test]
    fn project_bare_genomic_span_checks_signed_length() {
        for (second_exon_start, span, frameshift) in [
            (i64::MAX as u64 + 2, Some(i64::MAX), true),
            (i64::MAX as u64 + 3, None, false),
            (u64::MAX - 3, None, false),
        ] {
            let (projector, provider) = make_intronic_test_data();
            let mut tx = projector
                .mapper()
                .cdot()
                .get_transcript("NM_INTR.1")
                .unwrap()
                .clone();
            tx.exons = vec![
                [1, 4, 0, 3],
                [second_exon_start, second_exon_start + 3, 3, 6],
            ];
            tx.cds_end = Some(6);
            let mut cdot = CdotMapper::new();
            cdot.add_transcript("NM_INTR.1".to_string(), tx);
            let mut transcript_only = MockProvider::new();
            transcript_only
                .add_transcript((*provider.get_transcript("NM_INTR.1").unwrap()).clone());
            let vp = VariantProjector::new(Projector::new(cdot), transcript_only);
            let variant = crate::parse_hgvs("NM_INTR.1:c.2_4-1del").unwrap();
            assert_eq!(
                vp.bare_transcript_genome_span(&variant, "NM_INTR.1"),
                span,
                "second exon {second_exon_start}"
            );
            // The genome-frame consumer must not treat a wrapped negative span as a length.
            assert_eq!(
                vp.genome_frame_indel_length(&variant, None, "NM_INTR.1"),
                span.map(|n| -n)
            );
            assert_eq!(
                vp.genome_frame_indel_length(&variant, None, "NM_INTR.1")
                    .is_some_and(|n| n % 3 != 0),
                frameshift
            );
        }
    }

    #[test]
    fn project_genomic_length_fallback_keeps_extreme_endpoints() {
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        let coding = crate::parse_hgvs("NM_INTR.1:c.8_10+3del").unwrap();
        for (location, expected, frameshift) in [
            ("9223372036854775806_9223372036854775809", Some(-4), true),
            ("9223372036854775817_9223372036854775819", Some(-3), false),
            ("1_9223372036854775808", None, false),
        ] {
            let genomic = crate::parse_hgvs(&format!("NC_000001.11:g.{location}del")).unwrap();
            let length = vp.genome_frame_indel_length(&coding, Some(&genomic), "NM_INTR.1");
            assert_eq!(length, expected, "{location}");
            assert_eq!(length.is_some_and(|n| n % 3 != 0), frameshift, "{location}");
        }
    }

    /// #2317: with no protein consequence, `is_frameshift` falls back to the
    /// indel length, which used to drop the intronic offsets and read every
    /// one of these as -1. The lengths are the offset spans.
    #[test]
    fn project_intronic_deletion_frameshift_uses_offset_span() {
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        for (g, c, fs) in [
            (
                "NC_000001.11:g.1015_1016del",
                "NC_000001.11(NM_INTR.1):c.10+6_10+7del",
                true,
            ),
            (
                "NC_000001.11:g.1015_1017del",
                "NC_000001.11(NM_INTR.1):c.10+6_10+8del",
                false,
            ),
            (
                "NC_000001.11:g.1015_1019del",
                "NC_000001.11(NM_INTR.1):c.10+6_10+10del",
                true,
            ),
        ] {
            let result = vp.project(g, "NM_INTR.1").expect(g);
            assert_eq!(result.coding.as_ref().expect(g).to_string(), c);
            assert!(result.protein.is_none(), "{g}: no protein expected");
            assert_eq!(result.is_frameshift, fs, "{g}");
        }
    }

    /// #2317, single projections whose `c.` span needs the transcript
    /// structure. `get_indel_length` is `None` for these (an offset across two
    /// bases, or a CDS→3'UTR range), so with no protein the flag falls back to
    /// the length of the projection's own `g.` form. Through the genome pivot
    /// that form exists: `c.9_10+3del` is `g.1008_1012del`, 5 nucleotides, so
    /// `true`; `c.8_10+3del` is 6, so `false`. A bare `NM_` input exposes no
    /// `g.` axis, but the flag reads the same pivot internally and agrees.
    #[test]
    fn project_boundary_deletion_frameshift_falls_back_to_genomic_length() {
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        for (input, c, fs) in [
            (
                "NC_000001.11:g.1008_1012del",
                "NC_000001.11(NM_INTR.1):c.9_10+3del",
                true,
            ),
            (
                "NC_000001.11:g.1007_1012del",
                "NC_000001.11(NM_INTR.1):c.8_10+3del",
                false,
            ),
            (
                "NC_000001.11:g.1008_1010del",
                "NC_000001.11(NM_INTR.1):c.9_10+1del",
                false,
            ),
        ] {
            let v = crate::parse_hgvs(input).expect(input);
            let proj = vp.project_variant(&v, "NM_INTR.1").expect(input);
            assert_eq!(proj.coding.as_ref().expect(input).to_string(), c);
            assert!(proj.protein.is_none(), "{input}: no protein expected");
            let g = proj.genomic.as_ref().expect(input);
            assert_eq!(
                crate::python_helpers::get_indel_length(proj.coding.as_ref().unwrap()),
                None,
                "{input}: the c. span needs the exon structure"
            );
            assert_eq!(
                proj.is_frameshift,
                crate::python_helpers::get_indel_length(g).is_some_and(|n| n % 3 != 0),
                "{input}: flag follows the g. length of {g}"
            );
            assert_eq!(proj.is_frameshift, fs, "{input}");
        }
        // The bare-`NM_` path exposes no `g.` axis, but reads the same length
        // from the genome pivot, so the flag does not depend on the spelling.
        for (input, fs) in [
            ("NM_INTR.1:c.9_10+3del", true),
            ("NM_INTR.1:c.8_10+3del", false),
            ("NM_INTR.1:c.9_10+1del", false),
            ("NM_INTR.1:c.11-2_12del", true),
            ("NM_INTR.1:c.16_*1del", true),
        ] {
            let v = crate::parse_hgvs(input).unwrap();
            let proj = vp.project_variant(&v, "NM_INTR.1").unwrap();
            assert!(proj.genomic.is_none(), "{input}");
            assert!(proj.protein.is_none(), "{input}");
            assert_eq!(proj.is_frameshift, fs, "{input}");
        }
    }

    /// #2317, cis side. An exon-boundary or CDS→3'UTR member is `Opaque` and
    /// predicts no protein of its own, so the allele is `p.?` whatever the
    /// members' flags say. Before #2317 that hung on the member's (wrong)
    /// offset-dropping length: an odd one made the allele a frameshift and
    /// `p.?`, an even one left it with no protein at all, so siblings
    /// disagreed (`c.10_10+1del` `p.?`, `c.9_10+1del` nothing). Once the length
    /// counted the offsets, members whose span needs the exon structure read
    /// `None`, and the allele lost its `p.?` (`c.[4_6del;9_10+3del]`). The flag
    /// is the per-member OR: the member's own `c.` length where it is known
    /// (`c.10_10+2del` removes 3, so `false`; `c.10_10+1del` removes 2, so
    /// `true`), and its `g.` length where it is not (`c.9_10+3del` removes 5).
    #[test]
    fn project_cis_opaque_member_without_protein_forces_unknown() {
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        for (member, fs) in [
            ("10_10+1del", true),
            ("10_10+2del", false),
            ("10_10+3del", true),
            ("11-1_11del", true),
            ("11-2_11del", false),
            ("9_10+1del", false),
            ("9_10+3del", true),
            ("8_10+3del", false),
            ("10_10+1delinsT", true),
            ("16_*1del", true),
        ] {
            let input = format!("NM_INTR.1:c.[4_6del;{member}]");
            let v = crate::parse_hgvs(&input).expect(&input);
            let proj = vp.project_variant(&v, "NM_INTR.1").expect(&input);
            assert_eq!(proj.is_frameshift, fs, "{input}");
            assert_eq!(
                proj.protein.map(|p| p.to_string()).as_deref(),
                Some("NP_INTR.1:p.?"),
                "{input}"
            );
        }
    }

    /// #2317: when every member is an `Opaque` member without a protein, no
    /// member supplies the accession for `p.?`, so it comes from the
    /// transcript's own protein accession instead of the allele losing its
    /// protein.
    #[test]
    fn project_cis_all_opaque_members_without_protein_still_unknown() {
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        for input in [
            "NM_INTR.1:c.[8_10+3del;11-2_11del]",
            "NM_INTR.1:c.[9_10+1del;16_*1del]",
        ] {
            let v = crate::parse_hgvs(input).expect(input);
            let proj = vp.project_variant(&v, "NM_INTR.1").expect(input);
            assert_eq!(
                proj.protein.map(|p| p.to_string()).as_deref(),
                Some("NP_INTR.1:p.?"),
                "{input}"
            );
        }
    }

    /// Non-coding cdot metadata wins even if the sequence provider has a CDS.
    #[test]
    fn project_cis_noncoding_opaque_members_have_no_protein() {
        for provider_coding in [false, true] {
            let (projector, mut provider) = make_intronic_test_data();
            let mut cdot_tx = projector
                .mapper()
                .cdot()
                .get_transcript("NM_INTR.1")
                .unwrap()
                .clone();
            cdot_tx.cds_start = None;
            cdot_tx.cds_end = None;
            cdot_tx.protein = None;
            let mut cdot = CdotMapper::new();
            cdot.add_transcript("NM_INTR.1".to_string(), cdot_tx);
            let mut tx = (*provider.get_transcript("NM_INTR.1").unwrap()).clone();
            tx.exons = vec![
                Exon::with_genomic(1, 1, 10, 1000, 1009),
                Exon::with_genomic(2, 11, 20, 2000, 2009),
            ];
            if !provider_coding {
                tx.cds_start = None;
                tx.cds_end = None;
                tx.protein_id = None;
            }
            provider.add_transcript(tx);
            let vp = VariantProjector::new(Projector::new(cdot), provider);
            for input in [
                "NM_INTR.1:n.8_10+3del",
                "NM_INTR.1:n.[8_10+3del;11-2_11del]",
            ] {
                let result = vp.project(input, "NM_INTR.1").expect(input);
                assert!(result.noncoding.is_some(), "{input}");
                assert!(result.coding.is_none(), "{input}");
                assert!(
                    result.protein.is_none(),
                    "{input}, provider_coding={provider_coding}: {:?}",
                    result.protein
                );
                assert!(!result.is_frameshift, "{input}");
            }
        }
    }

    /// Two views of the intronic fixture with opposite CDS-start tags.
    /// Raw cdot exons use genomic 0-based and transcript 1-based bounds;
    /// provider exons use the normalized HGVS coordinates.
    fn make_intronic_multi_build_projector(
        primary_incomplete: bool,
        provider_incomplete: bool,
    ) -> VariantProjector<MockProvider> {
        make_intronic_multi_build_projector_with_metadata(
            primary_incomplete,
            !primary_incomplete,
            provider_incomplete,
            Some("NP_INTR.1"),
        )
    }

    /// The same build geometry with an optional cdot protein accession, so the
    /// provider-protein fallback can be exercised independently of cdot metadata.
    fn make_intronic_multi_build_projector_with_metadata(
        primary_incomplete: bool,
        alternate_incomplete: bool,
        provider_incomplete: bool,
        cdot_protein: Option<&str>,
    ) -> VariantProjector<MockProvider> {
        use crate::reference::transcript::GenomeBuild;

        let (_, mut provider) =
            make_intronic_test_data_with_incomplete_start(primary_incomplete, provider_incomplete);
        let build = |contig: &str, incomplete: bool| {
            serde_json::json!({
                "contig": contig,
                "strand": "+",
                "exons": [[999, 1009, 1, 1, 10, "M10"], [1999, 2009, 2, 11, 20, "M10"]],
                "tag": if incomplete { "cds_start_NF" } else { "" },
            })
        };
        let json = serde_json::json!({"transcripts": {"NM_INTR.1": {
            "gene_name": "INTRGENE",
            "protein": cdot_protein,
            "start_codon": 0,
            "stop_codon": 18,
            "genome_builds": {
                "GRCh37": build("NC_000001.10", alternate_incomplete),
                "GRCh38": build("NC_000001.11", primary_incomplete),
            },
        }}});
        let cdot = CdotMapper::from_reader_with_build(json.to_string().as_bytes(), "GRCh38")
            .expect("multi-build fixture parses");
        for (name, incomplete) in [
            ("GRCh37", alternate_incomplete),
            ("GRCh38", primary_incomplete),
        ] {
            assert_eq!(
                cdot.get_transcript_on_build("NM_INTR.1", name)
                    .unwrap()
                    .cds_start_incomplete,
                incomplete,
                "{name} metadata"
            );
            assert_eq!(
                cdot.get_transcript_on_build("NM_INTR.1", name)
                    .unwrap()
                    .exons,
                vec![[1000, 1010, 0, 10], [2000, 2010, 10, 20]],
                "{name} normalized exon geometry"
            );
            assert_eq!(
                cdot.transcript_genome_span_on_build("NM_INTR.1", name),
                Some((1000, 2010)),
                "{name} genomic span"
            );
        }
        let genome = format!(
            "{}ATGCGCAAAG{}GGTAACCCNN{}",
            "N".repeat(999),
            "N".repeat(990),
            "N".repeat(100)
        );
        for (name, contig, genome_build) in [
            ("GRCh37", "NC_000001.10", GenomeBuild::GRCh37),
            ("GRCh38", "NC_000001.11", GenomeBuild::GRCh38),
        ] {
            let mut tx = (*provider.get_transcript("NM_INTR.1").unwrap()).clone();
            tx.chromosome = Some(contig.to_string());
            tx.genome_build = genome_build;
            tx.exons = vec![
                Exon::with_genomic(1, 1, 10, 1000, 1009),
                Exon::with_genomic(2, 11, 20, 2000, 2009),
            ];
            provider.add_transcript_on_build(name, tx);
            provider.add_genomic_sequence(contig, genome.clone());
        }
        VariantProjector::new(Projector::new(cdot), provider).with_assembly(Some("GRCh37"))
    }

    #[test]
    fn project_cis_provider_protein_uses_selected_ng_build() {
        use crate::reference::provider::GenomicPlacement;
        use crate::reference::transcript::GenomeBuild;

        let mut vp = make_intronic_multi_build_projector_with_metadata(false, false, false, None);
        // This test isolates accession selection: both builds have complete CDS starts.
        let mut primary = (*vp.provider.get_transcript("NM_INTR.1").unwrap()).clone();
        primary.genome_build = GenomeBuild::GRCh38;
        primary.exons = vec![
            Exon::with_genomic(1, 1, 10, 1000, 1009),
            Exon::with_genomic(2, 11, 20, 2000, 2009),
        ];
        primary.protein_id = Some("NP_PRIMARY.1".to_string());
        vp.provider.add_transcript(primary.clone());
        for (build, nc, genome_build, protein) in [
            (
                "GRCh37",
                "NC_000001.10",
                GenomeBuild::GRCh37,
                "NP_ALTERNATE.1",
            ),
            (
                "GRCh38",
                "NC_000001.11",
                GenomeBuild::GRCh38,
                "NP_PRIMARY.1",
            ),
        ] {
            let mut tx = primary.clone();
            tx.cds_start_incomplete = false;
            tx.genome_build = genome_build;
            tx.protein_id = Some(protein.to_string());
            vp.provider.add_transcript_on_build(build, tx);
            vp.provider.add_genomic_placement(
                "NG_INTR.1",
                GenomicPlacement {
                    nc: parse_accession(nc),
                    parent_start: 1,
                    nc_start: 1,
                    nc_end: 2100,
                    strand: ProvStrand::Plus,
                    gaps: Vec::new(),
                },
            );
        }
        let vp = VariantProjector::new(vp.projector, vp.provider).with_assembly(Some("GRCh37"));
        for (input, protein) in [
            (
                "NG_INTR.1(NM_INTR.1):c.[8_10+3del;11-2_11del]",
                "NP_ALTERNATE.1:p.?",
            ),
            (
                "NC_000001.10(NM_INTR.1):c.[8_10+3del;11-2_11del]",
                "NP_ALTERNATE.1:p.?",
            ),
            (
                "NC_000001.11(NM_INTR.1):c.[8_10+3del;11-2_11del]",
                "NP_PRIMARY.1:p.?",
            ),
            ("NM_INTR.1:c.[8_10+3del;11-2_11del]", "NP_PRIMARY.1:p.?"),
        ] {
            let result = vp
                .project(input, "NM_INTR.1")
                .unwrap_or_else(|e| panic!("{input}: {e:?}"));
            assert_eq!(
                result.protein.map(|p| p.to_string()).as_deref(),
                Some(protein),
                "{input}"
            );
        }
        for unverified_build in [GenomeBuild::GRCh38, GenomeBuild::Unknown] {
            let mut provider = vp.provider.clone();
            let mut alternate = primary.clone();
            alternate.genome_build = unverified_build;
            alternate.protein_id = Some("NP_UNVERIFIED.1".to_string());
            provider.add_transcript_on_build("GRCh37", alternate);
            let guarded =
                VariantProjector::new(vp.projector.clone(), provider).with_assembly(Some("GRCh37"));
            let result = guarded
                .project("NG_INTR.1(NM_INTR.1):c.[8_10+3del;11-2_11del]", "NM_INTR.1")
                .unwrap();
            assert!(
                result.protein.is_none(),
                "unverified provider build {unverified_build:?}"
            );
        }
    }

    /// Check both build flags and provider disagreements, plus bare-input precedence.
    fn assert_cis_incomplete_metadata_uses_projection_build(primary_incomplete: bool) {
        for provider_incomplete in [false, true] {
            let vp = make_intronic_multi_build_projector(primary_incomplete, provider_incomplete);
            for (contig, incomplete) in [
                ("NC_000001.10", !primary_incomplete),
                ("NC_000001.11", primary_incomplete),
            ] {
                // The existing single-member gate is the independent build-selection control.
                let single = vp
                    .project(&format!("{contig}:g.1003_1005del"), "NM_INTR.1")
                    .unwrap();
                assert_eq!(single.coding.is_none(), incomplete, "{contig} single CDS");
                assert_eq!(
                    single.protein.is_none(),
                    incomplete,
                    "{contig} single protein"
                );
                for input in [
                    format!("{contig}:g.[1003_1005del;1008_1012del]"),
                    format!("{contig}(NM_INTR.1):c.[4_6del;9_10+3del]"),
                ] {
                    let result = vp
                        .project(&input, "NM_INTR.1")
                        .unwrap_or_else(|e| panic!("{input}: {e:?}"));
                    let expected = (!incomplete).then_some("NP_INTR.1:p.?");
                    assert_eq!(
                        result.protein.map(|p| p.to_string()).as_deref(),
                        expected,
                        "{input}, provider incomplete={provider_incomplete}"
                    );
                }
            }
            // An assembly override must not change bare transcript metadata precedence.
            let bare = vp
                .project("NM_INTR.1:c.[4_6del;9_10+3del]", "NM_INTR.1")
                .unwrap();
            assert_eq!(
                bare.protein.map(|p| p.to_string()).as_deref(),
                (!primary_incomplete).then_some("NP_INTR.1:p.?"),
                "bare transcript, provider incomplete={provider_incomplete}"
            );
        }
    }

    #[test]
    fn project_cis_complete_alternate_build_keeps_unknown_protein() {
        assert_cis_incomplete_metadata_uses_projection_build(true);
    }

    #[test]
    fn project_cis_incomplete_alternate_build_suppresses_unknown_protein() {
        assert_cis_incomplete_metadata_uses_projection_build(false);
    }

    #[test]
    fn project_cis_incomplete_cds_start_suppresses_unknown_protein() {
        // Match the single-variant path's cdot-first metadata precedence even
        // when the provider's record disagrees about the CDS start.
        for provider_incomplete in [false, true] {
            let (projector, provider) =
                make_intronic_test_data_with_incomplete_start(true, provider_incomplete);
            let vp = VariantProjector::new(projector, provider);
            for input in [
                "NM_INTR.1:c.8_10+3del",
                "NM_INTR.1:c.11-2_11del",
                "NM_INTR.1:c.[8_10+3del;11-2_11del]",
                "NM_INTR.1:c.[9_10+1del;16_*1del]",
                "NM_INTR.1:c.[4_6del;9_10+3del]",
            ] {
                let proj = vp.project(input, "NM_INTR.1").expect(input);
                assert!(proj.coding.is_none(), "{input}: no confirmed CDS start");
                assert!(
                    proj.protein.is_none(),
                    "{input}: incomplete CDS must suppress protein, got {:?}",
                    proj.protein
                );
            }
        }
    }

    /// #2317 guard for the rule above: it is narrow. An `Opaque` member that
    /// carries its own protein does not force `p.?`. On NM_INTR.1 the CDS is
    /// 18 bases, so the classifier treats c.16-c.18 as the terminal codon and
    /// `c.17C>A` is `Opaque` (rule 5), yet it predicts `p.(Pro6His)`. (The
    /// fixture's own in-frame stop is earlier, `TAA` at c.13-c.15; the
    /// classifier reads only the CDS length.)
    #[test]
    fn project_cis_opaque_member_with_protein_keeps_all_or_nothing() {
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        let v = crate::parse_hgvs("NM_INTR.1:c.[4C>G;17C>A]").unwrap();
        let proj = vp.project_variant(&v, "NM_INTR.1").unwrap();
        assert!(!proj.is_frameshift);
        assert_eq!(
            proj.protein.map(|p| p.to_string()).as_deref(),
            Some("NP_INTR.1:p.[(Arg2Gly);(Pro6His)]")
        );
    }

    #[test]
    fn project_no_overlap_returns_transcript_not_overlapping() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let err = vp
            .project("NC_000001.11:g.5000A>G", "NM_TEST.1")
            .expect_err("should fail to project outside the transcript");
        assert!(
            matches!(err, FerroError::TranscriptNotOverlapping { .. }),
            "expected TranscriptNotOverlapping, got: {:?}",
            err
        );
    }

    // ------------------------------------------------------------------
    // Sequence-aware exon-indel correction (issue #644)
    // ------------------------------------------------------------------

    /// Build a projector + provider for a plus-strand transcript whose cdot
    /// record is **ungapped** (`exon_cigars` empty) but whose transcript and
    /// genome sequences genuinely differ by an indel — the cdot 0.2.32 /
    /// `NM_000532.5` (PCCB) failure shape, reduced to a CI-runnable fixture.
    ///
    /// Single exon, genome HGVS `[1000, 1012)` (12 bp) ↔ tx `[0, 11)` (11 bp),
    /// `cds_start = 0`. The true alignment (recoverable from the sequences) is:
    /// 2 genome-only bases at the exon start, then 10 matched bases, then 1
    /// transcript-only base at the end (net genome − tx = +1). So a genomic
    /// position in the matched region maps to a transcript position 2 lower than
    /// the naive cdot arithmetic would give.
    fn make_ungapped_indel_provider_and_projector() -> (Projector, MockProvider) {
        let common = "ATGCGCTAAC"; // 10 bases, matched region
        let genome_exon = format!("CA{common}"); // 12 bp: 2 genome-only + 10 matched
        let tx_exon = format!("{common}T"); // 11 bp: 10 matched + 1 tx-only
        debug_assert_eq!(genome_exon.len(), 12);
        debug_assert_eq!(tx_exon.len(), 11);

        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_GAP644.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("GAPGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                // genome [1000, 1012) (HGVS-value), tx [0, 11) — lengths match
                // the FASTAs, but cdot records NO CIGAR (the bug shape).
                exons: vec![[1000, 1012, 0, 11]],
                cds_start: Some(0),
                cds_end: Some(11),
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_GAP644.1".to_string(),
            gene_symbol: Some("GAPGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some(tx_exon.clone()),
            cds_start: Some(1), // 1-based per Transcript convention
            cds_end: Some(11),
            exons: vec![Exon::new(1, 1, 11)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1011),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // Genomic contig: 999 N's (so HGVS g.1000 == 0-based index 999) + the
        // exon sequence + trailing N's.
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(50);
        provider.add_genomic_sequence("chr1", format!("{prefix}{genome_exon}{suffix}"));
        (projector, provider)
    }

    #[test]
    fn project_corrects_genome_to_cds_across_unmodelled_indel() {
        // The reproducer class: a g. SNV in the matched region must project to a
        // c. coordinate corrected by the 2-bp genome-only prefix.
        //
        // First matched genome base is HGVS g.1002 (0-based exon offset 2). It
        // maps to tx offset 0 → c.1. Without the correction the naive arithmetic
        // would give tx offset 2 → c.3.
        let (projector, provider) = make_ungapped_indel_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        // g.1006 is exon offset 6 → naive tx 6 (c.7); corrected tx 4 (c.5).
        let result = vp
            .project("chr1:g.1006A>T", "NM_GAP644.1")
            .expect("projection should succeed");
        let c = result.coding.as_ref().expect("c. present").to_string();
        assert!(
            c.contains(":c.5"),
            "expected corrected ':c.5' (not naive ':c.7') in '{c}'"
        );
    }

    #[test]
    fn project_first_matched_base_maps_to_c1() {
        let (projector, provider) = make_ungapped_indel_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // g.1002 is the first matched base → c.1.
        let result = vp
            .project("chr1:g.1002A>T", "NM_GAP644.1")
            .expect("projection should succeed");
        let c = result.coding.as_ref().expect("c. present").to_string();
        assert!(c.contains(":c.1A>T"), "expected ':c.1A>T' in '{c}'");
    }

    /// Non-coding (`cds_start`/`cds_end == None`) sibling of
    /// `make_ungapped_indel_provider_and_projector`: same 2-bp genome-only
    /// prefix + 10-bp matched + 1-bp tx-only exon shape, but the transcript
    /// carries no CDS so it projects on the `n.` axis.
    fn make_noncoding_ungapped_indel_provider_and_projector() -> (Projector, MockProvider) {
        let common = "ATGCGCTAAC"; // 10 bases, matched region
        let genome_exon = format!("CA{common}"); // 12 bp: 2 genome-only + 10 matched
        let tx_exon = format!("{common}T"); // 11 bp: 10 matched + 1 tx-only

        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NR_GAP644.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("GAPGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1012, 0, 11]],
                // Non-coding: no CDS bounds.
                cds_start: None,
                cds_end: None,
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NR_GAP644.1".to_string(),
            gene_symbol: Some("GAPGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some(tx_exon.clone()),
            cds_start: None,
            cds_end: None,
            exons: vec![Exon::new(1, 1, 11)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1011),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(50);
        provider.add_genomic_sequence("chr1", format!("{prefix}{genome_exon}{suffix}"));
        (projector, provider)
    }

    #[test]
    fn project_to_genomic_noncoding_corrects_across_unmodelled_indel() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::TxInterval;
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{Accession, TxVariant};

        // The outbound n.→g. path must apply the same #644 sequence-aware
        // correction the inbound g.→n. path (`correct_cds_for_exon_indel`, which
        // is coding-agnostic) applies, so the two round-trip. Without the
        // correction in the non-coding `else` branch of `map_pos`, n.5 would map
        // to the naive g.1004; with it, the 2-bp genome-only prefix shifts it to
        // g.1006 (tx offset 4 → tx-oriented genome offset 6 → HGVS g.1006).
        let (projector, provider) = make_noncoding_ungapped_indel_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        let n = TxVariant {
            accession: parse_accession("NR_GAP644.1").with_genomic_context(Accession::new(
                "NC",
                "000001",
                Some(11),
            )),
            gene_symbol: Some("GAPGENE".to_string()),
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(5)),
                NaEdit::Substitution {
                    reference: Base::G,
                    alternative: Base::T,
                },
            ),
        };
        let g = vp
            .project_to_genomic(&HgvsVariant::Tx(n))
            .expect("n. → g. projection should succeed");
        assert!(
            g.to_string().contains("g.1006"),
            "expected corrected 'g.1006' (not naive 'g.1004'), got '{g}'"
        );
    }

    #[test]
    fn project_to_genomic_rejects_out_of_transcript_noncoding_on_coding_tx() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::TxInterval;
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{Accession, TxVariant};

        // An `n.` (transcript-coordinate) position on a CODING transcript must be
        // converted into the CDS frame via `cds_pos_from_tx_pos` before the
        // CDS-aware genome mapping runs (#693). When that conversion has no answer
        // — here `n.100` is far past the single 9-base exon of `NM_TEST.1`, so
        // `cds_pos_from_tx_pos` returns `None` — the position must be REJECTED with
        // an `InvalidCoordinates` error rather than falling through unconverted and
        // being silently re-interpreted as a `c.` coordinate (which would emit a
        // wrong g. position or a less-specific downstream error). The `NM_TEST.1`
        // fixture is a coding transcript (`cds_start`/`cds_end` set) on chr1.
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        let n = TxVariant {
            // `project_to_genomic` requires an explicit NC/NG parent (#327); the
            // reject under test fires before any re-anchoring against that parent.
            accession: parse_accession("NM_TEST.1").with_genomic_context(Accession::new(
                "NC",
                "000001",
                Some(11),
            )),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(100)),
                NaEdit::Substitution {
                    reference: Base::A,
                    alternative: Base::G,
                },
            ),
        };
        let err = vp
            .project_to_genomic(&HgvsVariant::Tx(n))
            .expect_err("an out-of-transcript n. position on a coding transcript must error");
        // Pin the *early-reject* contract specifically: the error must be the
        // `to_cds_frame` rejection, identified by its message. The pre-#693
        // fallback (`None => p`) also eventually errored — but with a generic
        // downstream message — so asserting only `InvalidCoordinates` would not
        // distinguish the early-reject from the fall-through. The dedicated
        // phrase below is emitted only by `to_cds_frame`, so this assertion fails
        // if the fall-through is ever reintroduced.
        match err {
            FerroError::InvalidCoordinates { msg } => assert!(
                msg.contains("cannot be mapped as a CDS coordinate"),
                "expected the to_cds_frame early-reject message, got {msg:?}"
            ),
            other => panic!("expected InvalidCoordinates from to_cds_frame, got {other:?}"),
        }
    }

    /// Minus-strand sibling of `make_ungapped_indel_provider_and_projector`.
    /// The transcript-oriented exon is the same shape (2 genome-only prefix +
    /// 10 matched + 1 tx-only), but the transcript reads off the minus strand,
    /// so the genome FASTA stores the reverse complement of the
    /// transcript-oriented exon. This is the only fixture that drives the
    /// minus-strand axis-flip arithmetic in `correct_cds_for_exon_indel`
    /// (`genome_end - 1 - genome_pos.base`) and `correct_genome_for_exon_indel`
    /// (`naive - delta`).
    fn make_minus_ungapped_indel_provider_and_projector() -> (Projector, MockProvider) {
        // Transcript-oriented exon (5'→3' as the transcript reads it):
        let common = "ATGCGCTAAC"; // 10 matched bases
        let tx_oriented_genome_exon = format!("CA{common}"); // 12 bp: 2 genome-only + 10 matched
        let tx_exon = format!("{common}T"); // 11 bp: 10 matched + 1 tx-only
                                            // The genome FASTA stores the minus-strand (reference) orientation:
        let genome_fasta_exon = crate::sequence::reverse_complement(&tx_oriented_genome_exon);

        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_GAP644M.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("GAPGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Minus,
                // genome HGVS [1000, 1012); tx [0, 11). No CIGAR (the bug shape).
                exons: vec![[1000, 1012, 0, 11]],
                cds_start: Some(0),
                cds_end: Some(11),
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_GAP644M.1".to_string(),
            gene_symbol: Some("GAPGENE".to_string()),
            strand: TxStrand::Minus,
            sequence: Some(tx_exon.clone()),
            cds_start: Some(1),
            cds_end: Some(11),
            exons: vec![Exon::new(1, 1, 11)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1011),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(50);
        provider.add_genomic_sequence("chr1", format!("{prefix}{genome_fasta_exon}{suffix}"));
        (projector, provider)
    }

    #[test]
    fn project_minus_strand_corrects_and_roundtrips_across_unmodelled_indel() {
        use crate::hgvs::variant::Accession;

        // On minus strand the transcript-5' end is the exon's genome-3' end
        // (HGVS g.1011). The first matched base is tx-oriented genome offset 2
        // → HGVS g.1009 → c.1. A SNV at HGVS g.1005 is tx-oriented genome
        // offset 6 → naive tx 6 (c.7); the 2-bp genome-only prefix corrects it
        // to tx 4 (c.5).
        let (projector, provider) = make_minus_ungapped_indel_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        // g.→c. correction (drives the minus-strand `correct_cds_for_exon_indel`
        // axis flip). Base at g.1005 is 'C' in reference orientation.
        let result = vp
            .project("chr1:g.1005C>A", "NM_GAP644M.1")
            .expect("projection should succeed");
        let c = result.coding.as_ref().expect("c. present").clone();
        assert!(
            c.to_string().contains(":c.5"),
            "expected corrected ':c.5' (not naive ':c.7') in '{c}'"
        );

        // c.→g. round-trip (drives the minus-strand
        // `correct_genome_for_exon_indel` `naive - delta` branch).
        let c_with_parent = match c {
            HgvsVariant::Cds(mut cds) => {
                cds.accession =
                    cds.accession
                        .with_genomic_context(Accession::new("NC", "000001", Some(11)));
                HgvsVariant::Cds(cds)
            }
            other => panic!("expected a Cds (c.) variant, got {other:?}"),
        };
        let g = vp
            .project_to_genomic(&c_with_parent)
            .expect("c. → g. round-trip should succeed");
        assert!(
            g.to_string().contains("g.1005"),
            "expected round-trip back to 'g.1005', got '{g}'"
        );
    }

    #[test]
    fn project_inside_genome_only_gap_errors_alignment_gap() {
        // A variant on a genome-only base (the 2-bp prefix) has no transcript
        // counterpart and must surface as AlignmentGap, not a wrong coordinate.
        let (projector, provider) = make_ungapped_indel_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // g.1000 / g.1001 are the genome-only prefix bases.
        let err = vp
            .project("chr1:g.1000C>A", "NM_GAP644.1")
            .expect_err("expected AlignmentGap for a genome-only base");
        assert!(
            matches!(err, FerroError::AlignmentGap { .. }),
            "expected AlignmentGap, got {err:?}"
        );
    }

    #[test]
    fn project_identical_sequences_unaffected_by_correction() {
        // Control: the normal fixture (transcript == genome sequence) must be
        // byte-identical to its pre-#644 behavior — no spurious correction.
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("chr1:g.1003C>A", "NM_TEST.1")
            .expect("projection should succeed");
        let c = result.coding.as_ref().expect("c. present").to_string();
        assert!(
            c.contains(":c.4C>A"),
            "expected uncorrected ':c.4C>A' in '{c}'"
        );
    }

    #[test]
    fn project_substitution_plus_strand_missense() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        let result = vp
            .project("chr1:g.1003C>A", "NM_TEST.1")
            .expect("projection should succeed");

        assert_eq!(result.transcript_id, "NM_TEST.1");
        assert_eq!(result.gene_symbol.as_deref(), Some("TESTGENE"));

        let c = result
            .coding
            .as_ref()
            .expect("c. should be present")
            .to_string();
        assert!(c.contains(":c.4C>A"), "expected ':c.4C>A' in '{}' ", c);

        let p = result
            .protein
            .as_ref()
            .expect("p. should be present")
            .to_string();
        assert_eq!(p, "NP_TEST.1:p.(Arg2Ser)");

        assert!(!result.is_frameshift);
        assert!(!result.is_intronic);
        assert!(!result.is_utr);
    }

    // -------------------------------------------------------------------------
    // CDS-start sanity (issue #625)
    //
    // When a transcript's cdot CDS coordinates are inconsistent with its FASTA
    // (cds_start does not land on an ATG start codon), the reference CDS reads
    // the wrong frame. ferro must DECLINE protein prediction (Ok(None)) rather
    // than emit a fabricated consequence translated from the wrong frame.
    // -------------------------------------------------------------------------

    /// Build a single-transcript projector whose CDS sequence and length are
    /// chosen by the caller. The whole transcript is one plus-strand exon at
    /// genome `[1000, 1000+len)`, with `cds_start = 1` and `cds_end = len`
    /// (1-based, full-length CDS, no UTR). The genomic sequence mirrors the
    /// transcript so a `g.(1000+k)` SNV maps to `c.(k+1)`.
    ///
    /// `seq` is the transcript/CDS sequence; its first codon is what the
    /// CDS-start sanity guard inspects.
    #[cfg(test)]
    fn make_custom_cds_provider_and_projector(seq: &str) -> (Projector, MockProvider) {
        let len_u = seq.len() as u64;
        let genome_end_excl_u = 1000_u64 + len_u; // 0-based exclusive

        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_CUSTOM.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("CUSTOMGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                // [genome_start(0-based), genome_end(0-based excl), tx_start, tx_end]
                exons: vec![[1000, genome_end_excl_u, 0, len_u]],
                cds_start: Some(0),   // 0-based: CDS starts at tx_pos 0 (no 5'UTR)
                cds_end: Some(len_u), // 0-based exclusive
                gene_id: None,
                protein: Some("NP_CUSTOM.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_CUSTOM.1".to_string(),
            gene_symbol: Some("CUSTOMGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some(seq.to_string()),
            cds_start: Some(1), // 1-based inclusive per Transcript convention
            cds_end: Some(len_u),
            exons: vec![Exon::new(1, 1, len_u)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(genome_end_excl_u - 1),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        // cdot genome coords are HGVS-value-based (HGVS g.X == 0-based index
        // X-1), matching every other fixture here, so the exon's genome_start
        // 1000 lands the CDS at 0-based index 999 (999 N's of prefix). The
        // sequence-aware exon-indel correction (#644) reads the genome FASTA
        // through these cdot coords, so the FASTA must be placed consistently or
        // the realign would fabricate a phantom 1-bp indel against the identical
        // transcript sequence.
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{prefix}{seq}{suffix}"));
        (projector, provider)
    }

    /// (a) RED-FIRST: a transcript whose `cds_start` lands on a non-ATG codon
    /// ("AGG", not a start) is FASTA/CDS-inconsistent. A coding SNV must
    /// DECLINE protein prediction (no fabricated consequence from the wrong
    /// frame), even though c. and n. axes are still emitted.
    #[test]
    fn project_non_atg_start_declines_protein() {
        // CDS "AGGGGCGCTAA": first codon AGG (Arg) is NOT a start codon.
        // g.1003 → c.4 (4th base 'G'), a plainly coding position.
        let (projector, provider) = make_custom_cds_provider_and_projector("AGGGGCGCTAA");
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("chr1:g.1003G>A", "NM_CUSTOM.1")
            .expect("projection should still succeed at the c./n. level");

        // c. axis must still be present (the inconsistency is CDS-only).
        assert!(
            result.coding.is_some(),
            "c. axis should still be emitted for a coding SNV"
        );
        // Protein must be DECLINED: the CDS does not start with ATG, so any
        // translation would be from the wrong frame.
        assert!(
            result.protein.is_none(),
            "expected NO protein for a non-ATG-start (inconsistent) CDS, got: {:?}",
            result.protein
        );
    }

    /// (b) CONTROL: a normal ATG-start CDS predicts protein as before. This
    /// must stay green after the guard is added.
    #[test]
    fn project_atg_start_predicts_protein_control() {
        // CDS "ATGCGCTAA": Met-Arg-Ter, a valid ATG start.
        let (projector, provider) = make_custom_cds_provider_and_projector("ATGCGCTAA");
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("chr1:g.1003C>A", "NM_CUSTOM.1")
            .expect("projection should succeed");
        let p = result
            .protein
            .as_ref()
            .expect("p. should be present for a valid ATG-start CDS")
            .to_string();
        assert_eq!(p, "NP_CUSTOM.1:p.(Arg2Ser)");
    }

    /// (c) SELENOPROTEIN CONTROL: a valid ATG-start CDS that contains an
    /// in-frame internal TGA (recoded as selenocysteine in real selenoproteins
    /// such as SELENON / NM_020451.2) before the true stop. The guard MUST key
    /// on the START codon only — an internal stop is legitimate, so protein
    /// prediction must still succeed (NOT be declined).
    #[test]
    fn project_selenoprotein_internal_tga_predicts_protein() {
        // CDS "ATGAAATGAAAATAA":
        //   codon0 ATG (Met, start)  codon1 AAA (Lys)  codon2 TGA (internal,
        //   Sec in vivo / Ter for the naive translator)  codon3 AAA (Lys)
        //   codon4 TAA (true Ter).
        // A naive translator stops at the internal TGA, but the START is a
        // valid ATG, so the CDS-start guard must NOT decline.
        let (projector, provider) = make_custom_cds_provider_and_projector("ATGAAATGAAAATAA");
        let vp = VariantProjector::new(projector, provider);
        // g.1004 → c.5: 2nd base of codon1 (AAA, Lys) — squarely coding and
        // upstream of the internal TGA so prediction is well-defined.
        let result = vp
            .project("chr1:g.1004A>G", "NM_CUSTOM.1")
            .expect("projection should succeed");
        // Assert the concrete consequence, not just presence: codon1 AAA (Lys2)
        // → AGA (Arg2). A regression that declined selenoproteins — or emitted a
        // wrong-but-present protein — would slip past a bare is_some() check.
        let p = result
            .protein
            .as_ref()
            .expect(
                "selenoprotein-style internal TGA must NOT decline protein \
                 (guard keys on START codon, not internal stops)",
            )
            .to_string();
        assert_eq!(p, "NP_CUSTOM.1:p.(Lys2Arg)");
    }

    #[test]
    fn project_genome_pivot_coding_populates_noncoding_axis() {
        // c↔n axis: a g. SNV projected onto a coding transcript carries BOTH
        // the c. form and the n. form, in distinct coordinate frames.
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("chr1:g.1003C>A", "NM_TEST.1")
            .expect("projection should succeed");
        let c = result.coding.as_ref().expect("c. present");
        assert!(
            matches!(c, HgvsVariant::Cds(_)),
            "coding should be a c. (Cds) variant, got {c:?}"
        );
        let n = result
            .noncoding
            .as_ref()
            .expect("n. axis populated for coding tx");
        assert!(
            matches!(n, HgvsVariant::Tx(_)),
            "noncoding should be an n. (Tx) variant, got {n:?}"
        );
        // NM_TEST.1's CDS begins at transcript position 1, so c.4 → n.4.
        assert!(
            n.to_string().contains(":n.4C>A"),
            "expected n.4C>A, got {n}"
        );
    }

    #[test]
    fn project_single_base_deletion_is_frameshift() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("NC_000001.11:g.1004del", "NM_TEST.1")
            .expect("deletion should project");
        let c = result.coding.as_ref().expect("c. expected").to_string();
        assert!(c.contains(":c."), "expected c. variant, got: {}", c);
        assert!(c.contains("del"), "expected del notation in c., got: {}", c);
        let p = result
            .protein
            .as_ref()
            .expect("p. expected for CDS del")
            .to_string();
        assert!(p.contains("Arg2"), "expected Arg2 in p.: {}", p);
        assert!(p.contains("fs"), "expected fs in p.: {}", p);
        assert!(result.is_frameshift, "1-base del should be frameshift");
        assert!(!result.is_intronic);
    }

    #[test]
    fn project_three_base_deletion_in_frame() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("NC_000001.11:g.1003_1005del", "NM_TEST.1")
            .expect("3-base del should project");
        let c = result.coding.as_ref().expect("c. expected").to_string();
        assert!(c.contains("del"), "expected del notation, got: {}", c);
        let p = result
            .protein
            .as_ref()
            .expect("p. expected for in-frame del")
            .to_string();
        assert!(p.contains("Arg2del"), "expected Arg2del in p.: {}", p);
        assert!(!result.is_frameshift, "3-base deletion is in-frame");
    }

    #[test]
    fn project_single_base_insertion_is_frameshift() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("NC_000001.11:g.1003_1004insA", "NM_TEST.1")
            .expect("insertion should project");
        let c = result.coding.as_ref().expect("c. expected").to_string();
        assert!(c.contains("ins"), "expected ins notation, got: {}", c);
        assert!(result.protein.is_some(), "p. expected for CDS insertion");
        assert!(result.is_frameshift, "1-base insertion is frameshift");
    }

    #[test]
    fn project_duplication() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("NC_000001.11:g.1004dup", "NM_TEST.1")
            .expect("dup should project");
        let c = result.coding.as_ref().expect("c. expected").to_string();
        assert!(c.contains("dup"), "expected dup notation, got: {}", c);
        // `g.1004dup` 3'-normalizes onto the stop codon of "ATGCGCTAA"
        // (Met-Arg-Ter). The +1 shift is synonymous at codon 2 (CGC→CGG, both
        // Arg), so every sense residue is intact and the former stop now codes an
        // amino acid: a clean stop-loss C-terminal EXTENSION, `p.(Ter3LeuextTer?)`.
        // Per extension.md:18 (extension is prioritized over frameshift; a
        // duplication in the stop codon is an extension) this is NOT a frameshift,
        // even though the +1 length is not divisible by 3. `is_frameshift` follows
        // the predicted consequence, not a bare `net % 3`.
        let p = result
            .protein
            .as_ref()
            .expect("p. expected for CDS dup")
            .to_string();
        assert_eq!(p, "NP_TEST.1:p.(Ter3LeuextTer?)");
        assert!(
            !result.is_frameshift,
            "a stop-loss extension is not a frameshift (extension.md:18)"
        );
    }

    /// The `is_frameshift` flag follows the predicted protein **consequence**:
    /// only the frameshift protein forms count, an extension does not, and the
    /// length heuristic is used only when no protein was predicted.
    #[test]
    fn frameshift_flag_follows_protein_consequence() {
        let fs = crate::parse_hgvs("NP_X.1:p.(Arg97ProfsTer23)").expect("fs parse");
        let ext = crate::parse_hgvs("NP_X.1:p.(Ter110GlnextTer17)").expect("ext parse");
        let sub = crate::parse_hgvs("NP_X.1:p.(Arg2Ile)").expect("sub parse");
        assert!(protein_consequence_is_frameshift(&fs));
        assert!(!protein_consequence_is_frameshift(&ext));
        assert!(!protein_consequence_is_frameshift(&sub));

        // A frameshifting nucleotide edit (net -1) for the heuristic fallback.
        let del1 = crate::parse_hgvs("NM_X.1:c.5del").expect("del parse");
        assert!(is_frameshift(&del1), "sanity: bare heuristic true for -1");
        // With a protein present, the flag follows it — an extension is NOT a
        // frameshift even though the fallback heuristic would say true.
        assert!(!frameshift_flag_from_consequence(&Some(ext), &del1, || {
            None
        }));
        assert!(frameshift_flag_from_consequence(&Some(fs), &del1, || None));
        // No protein → heuristic fallback (true for -1, false for -3).
        assert!(frameshift_flag_from_consequence(&None, &del1, || None));
        let del3 = crate::parse_hgvs("NM_X.1:c.4_6del").expect("del3 parse");
        assert!(!frameshift_flag_from_consequence(&None, &del3, || None));
    }

    #[test]
    fn project_delins() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("NC_000001.11:g.1003_1004delinsAT", "NM_TEST.1")
            .expect("delins should project");
        let c = result.coding.as_ref().expect("c. expected").to_string();
        assert!(c.contains("delins"), "expected delins notation, got: {}", c);
        let p = result
            .protein
            .as_ref()
            .expect("p. expected for delins")
            .to_string();
        // c.4_5delinsAT changes codon 2 CGC→ATC, i.e. Arg2→Ile (1 AA → 1 AA).
        // Per delins.md that is a SUBSTITUTION on the protein level, not a delins,
        // even though the DNA-level edit stays a delins (#855).
        assert_eq!(p, "NP_TEST.1:p.(Arg2Ile)");
        assert!(
            !result.is_frameshift,
            "delins of equal length is not a frameshift"
        );
    }

    #[test]
    fn project_inversion() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("NC_000001.11:g.1003_1005inv", "NM_TEST.1")
            .expect("inv should project");
        let c = result.coding.as_ref().expect("c. expected").to_string();
        assert!(c.contains("inv"), "expected inv notation, got: {}", c);
        let p = result
            .protein
            .as_ref()
            .expect("p. expected for inv")
            .to_string();
        // c.4_6inv inverts codon 2 CGC→GCG, i.e. Arg2→Ala (1 AA → 1 AA). A
        // single-residue whole-codon inversion is a SUBSTITUTION on the protein
        // level per delins.md (1↔1), not a delins (#855).
        assert_eq!(p, "NP_TEST.1:p.(Arg2Ala)");
        assert!(!result.is_frameshift, "inversion is not a frameshift");
    }

    fn make_ensembl_provider_and_projector() -> (Projector, MockProvider) {
        // Same CDS as make_test_provider_and_projector but the transcript ID is
        // an Ensembl accession (no NM_/XM_ prefix) and cdot.protein is absent.
        // The projector must not fabricate a bogus accession via substring
        // substitution; per #310 it falls back to using the transcript id as
        // the `p.` accession prefix.
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "ENST00000000001.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TESTGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "ENST00000000001.1".to_string(),
            gene_symbol: Some("TESTGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ATGCGCTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::new(1, 1, 9)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1008),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{}{}{}", prefix, "ATGCGCTAA", suffix));
        (projector, provider)
    }

    #[test]
    fn project_substitution_falls_back_to_transcript_id_as_protein_accession() {
        // Per #310: when no cdot.protein and no NM_/XM_ prefix is available
        // to infer NP_/XP_ from, the projector falls back to using the
        // transcript id directly as the `p.` accession prefix rather than
        // silently dropping the protein prediction. The HGVS protein
        // grammar requires a sequence_identifier, so the alternative would
        // be a non-conformant accession-less `p.` form.
        let (projector, provider) = make_ensembl_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("chr1:g.1003C>A", "ENST00000000001.1")
            .expect("projection should succeed");
        let c = result.coding.as_ref().expect("c. expected").to_string();
        assert!(c.contains(":c.4C>A"), "expected c.4C>A, got: {}", c);
        let p = result
            .protein
            .as_ref()
            .expect("p. should be present via transcript-id fallback")
            .to_string();
        assert_eq!(p, "ENST00000000001.1:p.(Arg2Ser)");
    }

    /// Build a coding transcript on chr1 (plus strand, "ATGCGCTAA" = Met-Arg-Stop)
    /// keyed by an arbitrary accession with **no** authoritative protein
    /// accession (cdot `protein` and `Transcript.protein_id` both `None`), so
    /// the projector's protein-accession resolution must fall through to the
    /// transcript-id fallback rather than fabricate one. Mirrors
    /// `make_test_provider_and_projector` otherwise.
    #[cfg(test)]
    fn make_protein_less_provider_and_projector(tx_id: &str) -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            tx_id.to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TESTGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: tx_id.to_string(),
            gene_symbol: Some("TESTGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ATGCGCTAA".to_string()),
            cds_start: Some(1),
            cds_end: Some(9),
            exons: vec![Exon::new(1, 1, 9)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1008),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{prefix}ATGCGCTAA{suffix}"));
        (projector, provider)
    }

    #[test]
    fn project_substitution_nm_without_protein_uses_transcript_id_not_inferred_np() {
        // #808: a coding `NM_` transcript with no authoritative protein
        // accession must NOT have one fabricated by number-preserving
        // substitution (`NM_000077`→`NP_000077`), which is frequently wrong
        // (RefSeq does not guarantee the NM and NP numbers match). Instead the
        // projector falls back to the transcript id itself (#310) — honest, and
        // still grammar-valid. The bug here would emit `NP_NOPROT.1:...`.
        let (projector, provider) = make_protein_less_provider_and_projector("NM_NOPROT.1");
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("chr1:g.1003C>A", "NM_NOPROT.1")
            .expect("projection should succeed");
        let p = result
            .protein
            .as_ref()
            .expect("p. should be present via transcript-id fallback")
            .to_string();
        assert_eq!(
            p, "NM_NOPROT.1:p.(Arg2Ser)",
            "must use the transcript id, never a fabricated NP_"
        );
        assert!(
            !p.starts_with("NP_"),
            "must not fabricate a number-preserving NP_ accession: {p}"
        );
    }

    #[test]
    fn project_substitution_xm_without_protein_uses_transcript_id_not_inferred_xp() {
        // #808, XM_/XP_ arm: same rule for predicted-model RefSeq transcripts.
        let (projector, provider) = make_protein_less_provider_and_projector("XM_NOPROT.1");
        let vp = VariantProjector::new(projector, provider);
        let result = vp
            .project("chr1:g.1003C>A", "XM_NOPROT.1")
            .expect("projection should succeed");
        let p = result
            .protein
            .as_ref()
            .expect("p. should be present via transcript-id fallback")
            .to_string();
        assert_eq!(p, "XM_NOPROT.1:p.(Arg2Ser)");
        assert!(
            !p.starts_with("XP_"),
            "must not fabricate a number-preserving XP_ accession: {p}"
        );
    }

    // -------------------------------------------------------------------------
    // project_normalized tests
    // -------------------------------------------------------------------------

    #[test]
    fn project_normalized_same_result_as_project_variant() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        let variant = crate::parse_hgvs("chr1:g.1003C>A").expect("parse should succeed");
        let via_project = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("project_variant should succeed");
        // Pre-normalize via the cached normalizer, then call project_normalized.
        let normalized = vp.normalizer.normalize(&variant).expect("normalize failed");
        let via_normalized = vp
            .project_normalized(&normalized, "NM_TEST.1")
            .expect("project_normalized should succeed");

        assert_eq!(
            via_project.coding.as_ref().map(|v| v.to_string()),
            via_normalized.coding.as_ref().map(|v| v.to_string()),
            "project_normalized should produce same c. as project_variant"
        );
        assert_eq!(
            via_project.protein.as_ref().map(|v| v.to_string()),
            via_normalized.protein.as_ref().map(|v| v.to_string()),
            "project_normalized should produce same p. as project_variant"
        );
    }

    // -------------------------------------------------------------------------
    // project_all / project_variant_all tests
    // -------------------------------------------------------------------------

    #[test]
    fn project_variant_all_returns_both_transcripts() {
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        let results = vp
            .project_all("chr1:g.1003C>A")
            .expect("project_all should succeed");

        assert_eq!(
            results.len(),
            2,
            "expected projections onto both transcripts, got: {}",
            results.len()
        );
    }

    #[test]
    fn strict_projector_rejects_what_lenient_projects_with_a_warning() {
        // Regression pin for #1018: the projector normalizes its input through
        // `normalize_core_checked`, which applies the SAME strict-mode rejection
        // ladder as `Normalizer::normalize`. So a strict-configured projector
        // must REJECT an input a lenient one projects-and-warns. Guards against a
        // future swap back to the raw `normalize_core`, which would silently
        // bypass strict rejection (projecting where `normalize` would `Err`).
        //
        // The trigger is a coincident cis-allele (two edits at g.1003):
        // OverlapConflictingEdits / W5002, which `should_reject_overlap_conflict`
        // promotes to a hard error in strict mode.
        let overlap = "chr1:g.[1003C>A;1003C>G]";

        // Lenient (default): projects, and the OverlapConflict warning rides out.
        let (projector, provider) = make_test_provider_and_projector();
        let lenient = VariantProjector::new(projector, provider);
        let results = lenient
            .project_all(overlap)
            .expect("lenient projector should project the cis-allele");
        assert!(
            results.iter().any(|p| p
                .normalization_warnings
                .iter()
                .any(|w| w.code() == "OVERLAP_CONFLICTING_EDITS")),
            "lenient projection must surface the OverlapConflict warning"
        );

        // Strict: the same input is rejected, exactly as `normalize()` would.
        let (projector, provider) = make_test_provider_and_projector();
        let strict = VariantProjector::new(projector, provider)
            .with_normalize_config(NormalizeConfig::strict());
        assert!(
            strict.project_all(overlap).is_err(),
            "strict projector must reject the OverlapConflict cis-allele, not project it"
        );
    }

    #[test]
    fn project_all_mane_select_sorts_first() {
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        let results = vp
            .project_all("chr1:g.1003C>A")
            .expect("project_all should succeed");

        // NM_TX2.1 is MANE Select → must be first.
        assert_eq!(
            results[0].transcript_id, "NM_TX2.1",
            "MANE Select should be first"
        );
    }

    #[test]
    fn project_all_applies_curated_enumeration_policy() {
        // End-to-end: the #656 curation must be wired into the fan-out loop, not
        // just unit-tested on `select_enumerated_transcript_ids`. cdot reports
        // three overlapping records (NM_TX1.1, NM_TX1.2, XM_TX9.1) but the
        // curated set is exactly {NM_TX1.2}: the superseded .1 is collapsed and
        // the predicted XM_ model is dropped in favor of the curated transcript.
        let (projector, provider) = make_curated_enumeration_setup();
        let vp = VariantProjector::new(projector, provider);

        let results = vp
            .project_all("chr1:g.1003C>A")
            .expect("project_all should succeed");
        let ids: Vec<&str> = results.iter().map(|p| p.transcript_id.as_str()).collect();
        assert_eq!(
            ids,
            vec!["NM_TX1.2"],
            "expected only the curated, current-version transcript, got {:?}",
            ids
        );
    }

    #[test]
    fn project_normalized_all_applies_curated_enumeration_policy() {
        // Same curation, driven through the pre-normalized fan-out entrypoint.
        let (projector, provider) = make_curated_enumeration_setup();
        let vp = VariantProjector::new(projector, provider);

        let variant = crate::parse_hgvs("chr1:g.1003C>A").expect("parse should succeed");
        let normalized = vp.normalizer.normalize(&variant).expect("normalize failed");
        let results = vp
            .project_normalized_all(&normalized)
            .expect("project_normalized_all should succeed");
        let ids: Vec<&str> = results.iter().map(|p| p.transcript_id.as_str()).collect();
        assert_eq!(
            ids,
            vec!["NM_TX1.2"],
            "expected only the curated, current-version transcript, got {:?}",
            ids
        );
    }

    // -------------------------------------------------------------------------
    // c./n./r. fan-out via project_variant_all (closes #389 item 3)
    //
    // Pre-fix, `extract_contig_and_pos` matched only `HgvsVariant::Genome`
    // and returned `UnsupportedProjection { reason: "project_all
    // currently only accepts g. variants" }` for every other axis, which
    // defeated PR #379's widening of `project()` to c./n./r. inputs in
    // the fan-out entrypoints.
    // -------------------------------------------------------------------------

    /// `project_variant_all` on a c. input with an NG/NC parent must
    /// reach the fan-out path and produce a per-transcript projection
    /// for the matching transcript. Pre-#389 this errored out at the
    /// `extract_contig_and_pos` g.-only gate.
    #[test]
    fn project_variant_all_accepts_coding_input_with_parent() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::CdsInterval;
        use crate::hgvs::location::CdsPos;
        use crate::hgvs::variant::{Accession, CdsVariant, HgvsVariant, LocEdit};
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        // NM_TX1.1 c.4C>A with an NC_000001.11 parent; per the
        // make_two_transcript_setup fixture this should project to
        // g.1003 (which is c.4 on the plus-strand 9-base CDS).
        let cds = CdsVariant {
            accession: parse_accession("NM_TX1.1").with_genomic_context(Accession::new(
                "NC",
                "000001",
                Some(11),
            )),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let results = vp
            .project_variant_all(&HgvsVariant::Cds(cds))
            .expect("project_variant_all should accept c. input post-#389");
        assert!(
            results.iter().any(|p| p.transcript_id == "NM_TX1.1"),
            "expected at least the input transcript's projection, got {:?}",
            results.iter().map(|p| &p.transcript_id).collect::<Vec<_>>()
        );
    }

    /// Same as above but for the n. axis: `project_variant_all` on a
    /// non-coding (or n.-axis) variant with an NG/NC parent must also
    /// reach the fan-out path.
    #[test]
    fn project_variant_all_accepts_noncoding_n_input_with_parent() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::TxInterval;
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{Accession, HgvsVariant, LocEdit, TxVariant};
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        // n.4 maps to genome 1003 on NM_TX1.1 in this fixture (tx_pos 3
        // → exon.genome_start + 3 = 1003).
        let tx = TxVariant {
            accession: parse_accession("NM_TX1.1").with_genomic_context(Accession::new(
                "NC",
                "000001",
                Some(11),
            )),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let results = vp
            .project_variant_all(&HgvsVariant::Tx(tx))
            .expect("project_variant_all should accept n. input post-#389");
        assert!(
            results.iter().any(|p| p.transcript_id == "NM_TX1.1"),
            "expected at least the input transcript's projection, got {:?}",
            results.iter().map(|p| &p.transcript_id).collect::<Vec<_>>()
        );
    }

    /// The fan-out seed must honour `TxPos.downstream`, exactly as its `r.`
    /// sibling honours `RnaPos.utr3`.
    ///
    /// `extract_contig_and_pos`'s own doc comment already promises this — it
    /// lists "intronic offsets, **downstream**/utr3 markers, non-positive
    /// bases" as the cases that fall back to the transcript's first-exon
    /// genomic start — but the `Tx` arm passed a hard-coded `false`, so `n.*5`
    /// was seeded at the genomic coordinate of the *in-transcript* base 5.
    ///
    /// On this fixture (one exon, genome 1000..1009, tx 0..9) that is the
    /// difference between 1004 (base 5, wrong) and 1000 (the first-exon
    /// fallback the contract names). Asserted on the seed rather than on the
    /// projection so the check cannot be satisfied by a downstream repair.
    #[test]
    fn fanout_seed_honours_the_downstream_marker_on_the_n_axis() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::{RnaInterval, TxInterval};
        use crate::hgvs::location::{RnaPos, TxPos};
        use crate::hgvs::variant::{Accession, HgvsVariant, LocEdit, RnaVariant, TxVariant};
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        let accession = || {
            parse_accession("NM_TX1.1").with_genomic_context(Accession::new(
                "NC",
                "000001",
                Some(11),
            ))
        };
        let edit = || NaEdit::Substitution {
            reference: Base::C,
            alternative: Base::A,
        };
        let seed = |variant: HgvsVariant| {
            vp.extract_contig_and_pos(&variant)
                .expect("seeding must succeed")
                .1
        };

        let plain = seed(HgvsVariant::Tx(TxVariant {
            accession: accession(),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(TxInterval::point(TxPos::new(5)), edit()),
        }));
        assert_eq!(plain, 1004, "control: n.5 seeds at its own exonic position");

        let downstream = seed(HgvsVariant::Tx(TxVariant {
            accession: accession(),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(TxInterval::point(TxPos::downstream(5)), edit()),
        }));
        assert_eq!(
            downstream, 1000,
            "n.*5 must take the first-exon fallback the contract names, not \
             the coordinate of in-transcript base 5"
        );

        // The `r.` arm already passes its `*` marker through; pinned as the
        // sibling this is being made to match.
        let rna_utr3 = seed(HgvsVariant::Rna(RnaVariant {
            accession: accession(),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(RnaInterval::point(RnaPos::utr3(5)), edit()),
        }));
        assert_eq!(
            rna_utr3, downstream,
            "the two `*` arms must seed identically"
        );
    }

    /// `project_variant_all` on an r. (RNA) input — parallel to n. but
    /// on the r. axis. Pre-#389 the gate rejected this too.
    #[test]
    fn project_variant_all_accepts_rna_input_with_parent() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::RnaInterval;
        use crate::hgvs::location::RnaPos;
        use crate::hgvs::variant::{Accession, HgvsVariant, LocEdit, RnaVariant};
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        let rna = RnaVariant {
            accession: parse_accession("NM_TX1.1").with_genomic_context(Accession::new(
                "NC",
                "000001",
                Some(11),
            )),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                RnaInterval::point(RnaPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let results = vp
            .project_variant_all(&HgvsVariant::Rna(rna))
            .expect("project_variant_all should accept r. input post-#389");
        assert!(
            results.iter().any(|p| p.transcript_id == "NM_TX1.1"),
            "expected at least the input transcript's projection, got {:?}",
            results.iter().map(|p| &p.transcript_id).collect::<Vec<_>>()
        );
    }

    /// c. input *without* a `genomic_context` parent: the fan-out
    /// rejects the input up front with `UnsupportedProjection`
    /// (#389 follow-up).
    ///
    /// Pre-fix the stab query still seeded and each per-transcript
    /// projection silently failed inside `project_to_genomic`'s parent
    /// requirement; the fan-out loop's `log::trace!`-and-drop converted
    /// the user error into `Ok([])`, turning "you forgot the parent"
    /// into "no overlaps." Post-fix the error is surfaced.
    #[test]
    fn project_variant_all_rejects_coding_input_without_parent() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::CdsInterval;
        use crate::hgvs::location::CdsPos;
        use crate::hgvs::variant::{CdsVariant, HgvsVariant, LocEdit};
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        // No `.with_genomic_context(...)` — bare NM accession on a c. input.
        let cds = CdsVariant {
            accession: parse_accession("NM_TX1.1"),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let err = vp
            .project_variant_all(&HgvsVariant::Cds(cds))
            .expect_err("c. input without parent must error, not silently return empty");
        match err {
            FerroError::UnsupportedProjection { reason } => {
                assert!(
                    reason.contains("project_all requires a parent reference")
                        && reason.contains("c."),
                    "unexpected error message: {reason}"
                );
            }
            other => panic!("expected UnsupportedProjection, got {other:?}"),
        }
    }

    /// Same as above but for n. — the Tx-axis arm of the
    /// `require_parent_for_fanout` gate (#389 follow-up).
    #[test]
    fn project_variant_all_rejects_noncoding_n_input_without_parent() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::TxInterval;
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{HgvsVariant, LocEdit, TxVariant};
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        let tx = TxVariant {
            accession: parse_accession("NM_TX1.1"),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let err = vp
            .project_variant_all(&HgvsVariant::Tx(tx))
            .expect_err("n. input without parent must error");
        match err {
            FerroError::UnsupportedProjection { reason } => {
                assert!(reason.contains("n."), "unexpected error message: {reason}");
            }
            other => panic!("expected UnsupportedProjection, got {other:?}"),
        }
    }

    /// Same as above but for r. — the Rna-axis arm of the gate.
    #[test]
    fn project_variant_all_rejects_rna_input_without_parent() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::RnaInterval;
        use crate::hgvs::location::RnaPos;
        use crate::hgvs::variant::{HgvsVariant, LocEdit, RnaVariant};
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        let rna = RnaVariant {
            accession: parse_accession("NM_TX1.1"),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                RnaInterval::point(RnaPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let err = vp
            .project_variant_all(&HgvsVariant::Rna(rna))
            .expect_err("r. input without parent must error");
        match err {
            FerroError::UnsupportedProjection { reason } => {
                assert!(reason.contains("r."), "unexpected error message: {reason}");
            }
            other => panic!("expected UnsupportedProjection, got {other:?}"),
        }
    }

    /// `HgvsVariant::Allele` whose first inner variant is c. — the
    /// fan-out path should unwrap and process the inner correctly,
    /// matching the behavior of g.-inner alleles.
    #[test]
    fn project_variant_all_accepts_allele_of_coding_input() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::CdsInterval;
        use crate::hgvs::location::CdsPos;
        use crate::hgvs::variant::{Accession, CdsVariant, HgvsVariant, LocEdit};
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        let cds = CdsVariant {
            accession: parse_accession("NM_TX1.1").with_genomic_context(Accession::new(
                "NC",
                "000001",
                Some(11),
            )),
            gene_symbol: Some("GENE1".to_string()),
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        };
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![HgvsVariant::Cds(cds)]));
        let results = vp
            .project_variant_all(&allele)
            .expect("Allele wrapping a c. inner must reach the fan-out path");
        assert!(
            results.iter().any(|p| p.transcript_id == "NM_TX1.1"),
            "expected the input transcript's projection from the allele's inner c., got {:?}",
            results.iter().map(|p| &p.transcript_id).collect::<Vec<_>>()
        );
    }

    #[test]
    fn project_all_no_overlap_returns_empty() {
        let (projector, provider) = make_two_transcript_setup();
        let vp = VariantProjector::new(projector, provider);

        // g.5000 is far outside all transcripts.
        let results = vp
            .project_all("NC_000001.11:g.5000A>G")
            .expect("project_all should return Ok for no overlaps");

        assert!(
            results.is_empty(),
            "expected empty result for non-overlapping variant"
        );
    }

    // -------------------------------------------------------------------------
    // Allele compound projection tests
    // -------------------------------------------------------------------------

    /// Helper: build a cis allele `[chr1:g.1003C>A;chr1:g.1006T>A]` and
    /// project it onto NM_TEST.1.
    fn project_cis_allele() -> VariantProjection {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        // Use parse → project_variant to build the allele naturally.
        // g.1003 is C (c.4) and g.1006 is T (c.7) in the test fixture
        // "ATGCGCTAA"; using the correct ref bases keeps the test
        // valid HGVS rather than just exercising control flow.
        let v1 = crate::parse_hgvs("chr1:g.1003C>A").expect("v1 parse");
        let v2 = crate::parse_hgvs("chr1:g.1006T>A").expect("v2 parse");
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![v1, v2]));
        vp.project_variant(&allele, "NM_TEST.1")
            .expect("cis allele projection should succeed")
    }

    #[test]
    fn project_cis_allele_produces_cis_coding_allele() {
        let result = project_cis_allele();
        let coding = result.coding.as_ref().expect("c. allele should be present");
        // The coding variant should itself be an Allele.
        assert!(
            matches!(coding, HgvsVariant::Allele(av) if av.phase == AllelePhase::Cis),
            "expected Cis coding allele, got: {}",
            coding
        );
        // Two inner c. variants.
        if let HgvsVariant::Allele(av) = coding {
            assert_eq!(
                av.variants.len(),
                2,
                "expected 2 inner c. variants in cis allele"
            );
        }
    }

    #[test]
    fn project_cis_allele_aggregates_noncoding_axis() {
        // c↔n axis: every inner member carries an n. form, so the allele
        // projection exposes a cis n. allele mirroring the c. allele.
        let result = project_cis_allele();
        let noncoding = result
            .noncoding
            .as_ref()
            .expect("n. allele should be aggregated");
        assert!(
            matches!(noncoding, HgvsVariant::Allele(av) if av.phase == AllelePhase::Cis),
            "expected Cis noncoding allele, got: {noncoding}"
        );
        if let HgvsVariant::Allele(av) = noncoding {
            assert_eq!(
                av.variants.len(),
                2,
                "expected 2 inner n. variants in cis allele"
            );
            assert!(
                av.variants.iter().all(|v| matches!(v, HgvsVariant::Tx(_))),
                "every inner member of the n. allele should be an n. (Tx) variant"
            );
            // The fixture's inner members are g.1003→c.4 and g.1006→c.7 on
            // NM_TEST.1 (CDS at tx pos 1), so the aggregated n. coordinates are
            // n.4 and n.7 — pin them so an off-by-one in the derivation fails.
            let rendered: Vec<String> = av.variants.iter().map(|v| v.to_string()).collect();
            assert!(
                rendered.iter().any(|s| s.contains(":n.4")),
                "expected an n.4 member, got {rendered:?}"
            );
            assert!(
                rendered.iter().any(|s| s.contains(":n.7")),
                "expected an n.7 member, got {rendered:?}"
            );
        }
    }

    #[test]
    fn project_trans_allele_preserves_trans_phase() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        // Ref bases match the fixture: g.1003 = C, g.1006 = T.
        let v1 = crate::parse_hgvs("chr1:g.1003C>A").expect("v1 parse");
        let v2 = crate::parse_hgvs("chr1:g.1006T>A").expect("v2 parse");
        let allele = HgvsVariant::Allele(AlleleVariant::trans(vec![v1, v2]));
        let result = vp
            .project_variant(&allele, "NM_TEST.1")
            .expect("trans allele projection should succeed");

        let coding = result.coding.as_ref().expect("c. expected");
        assert!(
            matches!(coding, HgvsVariant::Allele(av) if av.phase == AllelePhase::Trans),
            "expected Trans coding allele, got: {}",
            coding
        );
    }

    #[test]
    fn project_allele_with_frameshift_inner_sets_is_frameshift() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);

        // g.1004del is a 1-base deletion → frameshift.
        let v1 = crate::parse_hgvs("chr1:g.1003C>A").expect("v1 parse");
        let v_fs = crate::parse_hgvs("NC_000001.11:g.1004del").expect("fs parse");
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![v1, v_fs]));
        let result = vp
            .project_variant(&allele, "NM_TEST.1")
            .expect("allele with frameshift should project");

        assert!(
            result.is_frameshift,
            "allele containing a frameshift inner variant should set is_frameshift=true"
        );
    }

    #[test]
    fn project_allele_with_non_protein_inner_has_no_protein() {
        // An allele where one inner variant has no protein (intronic) →
        // the whole allele protein should be None.
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);

        // g.1003 (exonic, ref C in NM_INTR.1 fixture) + g.1015 (intronic, ref N
        // since g.1015 is in the intron gap — the projector doesn't validate
        // intronic ref bases against the genomic reference).
        let v_exon = crate::parse_hgvs("NC_000001.11:g.1003C>G").expect("exon parse");
        let v_intron = crate::parse_hgvs("NC_000001.11:g.1015N>G").expect("intron parse");
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![v_exon, v_intron]));
        let result = vp
            .project_variant(&allele, "NM_INTR.1")
            .expect("allele with intronic variant should project");

        assert!(
            result.protein.is_none(),
            "allele with intronic inner variant should have no protein"
        );
        assert!(result.is_intronic, "should be marked intronic");
    }

    // -------------------------------------------------------------------------
    // project_to_genomic tests (#327)
    // -------------------------------------------------------------------------

    mod project_to_genomic_tests {
        use super::*;
        use crate::hgvs::edit::{Base, InsertedSequence, NaEdit};
        use crate::hgvs::interval::{CdsInterval, GenomeInterval, TxInterval};
        use crate::hgvs::location::{CdsPos, GenomePos, TxPos};
        use crate::hgvs::variant::{
            Accession, CdsVariant, GenomeVariant, HgvsVariant, LocEdit, TxVariant,
        };

        /// Build an `NG_*` parent `Accession`.
        fn ng_parent(num: &str, version: u32) -> Accession {
            Accession::new("NG", num, Some(version))
        }

        /// An `NC_` chromosome parent. Unlike an `NG_`/`LRG_` parent it shares
        /// cdot's coordinate frame, so `project_to_genomic` emits it unchanged
        /// (no re-anchoring, no decline) — the right vehicle for exercising the
        /// c./n./r. → g. coordinate math without tripping the NG_/LRG_ decline
        /// (#655). GRCh38 primary (`.11`) to match the test cdot fixture.
        fn nc_parent() -> Accession {
            Accession::new("NC", "000001", Some(11))
        }

        /// Attach a genomic_context to an existing `CdsVariant`.
        fn attach_genomic_context_cds(mut v: CdsVariant, ctx: Accession) -> CdsVariant {
            v.accession = v.accession.with_genomic_context(ctx);
            v
        }

        /// Attach a genomic_context to an existing `TxVariant` (n.).
        fn attach_genomic_context_tx(mut v: TxVariant, ctx: Accession) -> TxVariant {
            v.accession = v.accession.with_genomic_context(ctx);
            v
        }

        /// Build a non-coding transcript test fixture for `n.` projection.
        ///
        /// `NR_TEST.1` is a 9-base non-coding RNA on chr1, plus strand,
        /// genome [1000, 1009).  Without a CDS the transcript uses pure n.
        /// coordinates (1-based: n.1..n.9). n.5 maps to genome 1004.
        fn make_noncoding_test_data() -> (Projector, MockProvider) {
            let mut cdot = CdotMapper::new();
            cdot.add_transcript(
                "NR_TEST.1".to_string(),
                CdotTranscript {
                    cds_start_incomplete: false,
                    gene_name: Some("TESTGENE".to_string()),
                    contig: "chr1".to_string(),
                    strand: ProvStrand::Plus,
                    exons: vec![[1000, 1009, 0, 9]],
                    // No CDS for n. transcripts.
                    cds_start: None,
                    cds_end: None,
                    gene_id: None,
                    protein: None,
                    exon_cigars: Vec::new(),
                },
            );
            let projector = Projector::new(cdot);

            let mut provider = MockProvider::new();
            provider.add_transcript(Transcript {
                cds_start_incomplete: false,
                id: "NR_TEST.1".to_string(),
                gene_symbol: Some("TESTGENE".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("ATGCGCTAA".to_string()),
                cds_start: None,
                cds_end: None,
                exons: vec![Exon::with_genomic(1, 1, 9, 1000, 1008)],
                chromosome: Some("chr1".to_string()),
                genomic_start: Some(1000),
                genomic_end: Some(1008),
                genome_build: Default::default(),
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
                protein_id: None,
            });
            let prefix = "N".repeat(999);
            let suffix = "N".repeat(100);
            provider.add_genomic_sequence("chr1", format!("{}{}{}", prefix, "ATGCGCTAA", suffix));
            (projector, provider)
        }

        // Note: the non-coding (`else`) branch of `project_single_inner` — where
        // `noncoding` mirrors the `coding` `Tx` form — is currently unreachable
        // via full projection: the downstream g.→c. path errors with
        // `TranscriptNotOverlapping` for non-coding transcripts, pinned in
        // `tests/issue_328_projector_accepts_cnr.rs`. When that path is expanded
        // to support non-coding tx, add a `noncoding == coding` regression test
        // here. The branch stays for forward-compatibility (correct semantics
        // the moment the path is reachable).

        // -- 1: plus-strand substitution ---------------------------------------

        #[test]
        fn project_to_genomic_plus_strand_substitution() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // Build NG_TEST.1(NM_TEST.1):c.4C>A.
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);
            let out = vp
                .project_to_genomic(&input)
                .expect("plus-strand c. → g. projection should succeed");
            let g = match out {
                HgvsVariant::Genome(ref g) => g,
                _ => panic!("expected Genome variant, got: {}", out),
            };
            // Parent NC_000001.11, plus-strand → g.1003C>A.
            assert_eq!(g.accession.to_string(), "NC_000001.11");
            let s = g.to_string();
            assert!(
                s.starts_with("NC_000001.11") && s.contains(":g.1003C>A"),
                "expected NC_000001.11...:g.1003C>A, got: {}",
                s
            );
        }

        // -- 1b: versioned silent-substitution refusal in the c.→g. direction --

        #[test]
        fn project_to_genomic_declines_silent_version_substitution() {
            // Issue #785, c.→g. direction. `project_to_genomic` does not normalize
            // the original transcript-coordinate input first, so without an
            // explicit gate it would resolve a versioned request through the
            // *lenient* cdot pivot and silently project onto the genome using a
            // *sibling* version's exon/CDS frame. Here the reference carries only
            // `NM_TEST.1`; a request for the absent `NM_TEST.2` must DECLINE with
            // `TranscriptVersionNotExact` rather than silently use `.1`'s frame —
            // the same guarantee `project_variant`/`project_variant_all` inherit
            // by normalizing first.
            let (projector, mut provider) = make_test_provider_and_projector();
            // NM_TEST.2 is absent; a lenient lookup serves the .1 bases/frame.
            provider.mark_version_substitution("NM_TEST.2", "NM_TEST.1");
            let vp = VariantProjector::new(projector, provider);

            // NC_000001.11(NM_TEST.2):c.4C>A — explicitly versioned, sibling-only.
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.2"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);
            let err = vp
                .project_to_genomic(&input)
                .expect_err("a versioned silent substitution must decline in c.→g.");
            assert!(
                matches!(err, FerroError::TranscriptVersionNotExact { ref requested } if requested == "NM_TEST.2"),
                "expected TranscriptVersionNotExact for NM_TEST.2, got {err:?}"
            );
        }

        // -- 1c: exact-version request still projects (no over-decline) ---------

        #[test]
        fn project_to_genomic_allows_exact_version() {
            // Guard against over-declining: when the EXACT requested version is
            // served, the #785 gate must NOT fire. `NM_TEST.1` is present, so
            // `NC_000001.11(NM_TEST.1):c.4C>A` projects to g. unchanged.
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);
            let out = vp
                .project_to_genomic(&input)
                .expect("exact-version c.→g. projection must not be declined");
            assert!(
                out.to_string().contains(":g.1003C>A"),
                "expected NC_000001.11...:g.1003C>A, got: {out}"
            );
        }

        // -- 2: minus-strand substitution --------------------------------------

        #[test]
        fn project_to_genomic_minus_strand_substitution_revcomps() {
            let (projector, provider) = make_minus_strand_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // c.4C>T on minus-strand NM_TEST_MINUS.1 → tx_pos 4 on minus,
            // c.1 is the last base of the exon [1000, 1009) at genome 1008,
            // so c.4 = genome 1005.  Ref C on transcript = G on genome;
            // alt T on transcript = A on genome → g.1005G>A.
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST_MINUS.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::T,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);
            let out = vp
                .project_to_genomic(&input)
                .expect("minus-strand c. → g. should succeed");
            let g = match out {
                HgvsVariant::Genome(ref g) => g,
                _ => panic!("expected Genome variant"),
            };
            assert_eq!(g.accession.to_string(), "NC_000001.11");
            let s = g.to_string();
            assert!(
                s.starts_with("NC_000001.11") && s.contains(":g.1005G>A"),
                "minus-strand c.4C>T should revcomp to NC_000001.11...:g.1005G>A, got: {}",
                s
            );
        }

        // -- 3: minus-strand insertion (revcomp inserted seq) ------------------

        #[test]
        fn project_to_genomic_minus_strand_insertion_revcomps_inserted_seq() {
            let (projector, provider) = make_minus_strand_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // c.4_5insATC on minus strand.  c.4 = g.1005, c.5 = g.1004 (minus).
            // Inserted "ATC" on the transcript → revcomp "GAT" on the genome.
            // g. start/end are min/max of the two genome coords, so 1004_1005.
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST_MINUS.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::new(CdsPos::new(4), CdsPos::new(5)),
                    NaEdit::Insertion {
                        sequence: InsertedSequence::Literal("ATC".parse().unwrap()),
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);
            let out = vp
                .project_to_genomic(&input)
                .expect("minus-strand insertion should project");
            let g = match out {
                HgvsVariant::Genome(ref g) => g,
                _ => panic!("expected Genome variant"),
            };
            let s = g.to_string();
            // Pin the exact interval — a start/end swap regression would
            // otherwise still pass via `contains("ins")` + `contains("GAT")`.
            // c.4 = g.1005, c.5 = g.1004; canonical g. interval is low→high.
            assert!(
                s.contains(":g.1004_1005ins"),
                "expected interval :g.1004_1005ins, got: {}",
                s
            );
            assert!(
                s.contains("GAT"),
                "expected revcomp(ATC) = GAT in g., got: {}",
                s
            );
        }

        // -- 3b: minus-strand deletion is re-normalized in genomic space (#737) -

        /// A minus-strand transcript on `NC_000001.11` whose CDS reads
        /// `GTAAAAAAA` (cdna 1..9), so the genome (its reverse complement) carries
        /// a `T` homopolymer. cdot exon `[1000, 1009)` minus-strand maps c.N →
        /// genome `1009 - N`, so the transcript's poly-A run (cdna 3..9) is the
        /// genome poly-T run at g.1000..1006. A single-base deletion anywhere in
        /// that run is the *same* variant; its spec-canonical genomic form is the
        /// 3'-most (highest-coordinate) position, g.1006del.
        ///
        /// Keyed under `NC_000001.11` (not `chr1`) so `normalize` can fetch the
        /// genomic bases back through the same accession the re-anchored output
        /// carries — exercising the #737 genomic-frame renormalization end to end.
        fn make_minus_homopolymer_provider_and_projector() -> (Projector, MockProvider) {
            let mut cdot = CdotMapper::new();
            cdot.add_transcript(
                "NM_HOMO_MINUS.1".to_string(),
                CdotTranscript {
                    cds_start_incomplete: false,
                    gene_name: Some("HOMOGENE".to_string()),
                    contig: "NC_000001.11".to_string(),
                    strand: ProvStrand::Minus,
                    exons: vec![[1000, 1009, 0, 9]],
                    cds_start: Some(0),
                    cds_end: Some(9),
                    gene_id: None,
                    protein: Some("NP_HOMO_MINUS.1".to_string()),
                    exon_cigars: Vec::new(),
                },
            );
            let projector = Projector::new(cdot);

            let mut provider = MockProvider::new();
            provider.add_transcript(Transcript {
                cds_start_incomplete: false,
                id: "NM_HOMO_MINUS.1".to_string(),
                gene_symbol: Some("HOMOGENE".to_string()),
                strand: TxStrand::Minus,
                sequence: Some("GTAAAAAAA".to_string()),
                cds_start: Some(1),
                cds_end: Some(9),
                exons: vec![Exon::new(1, 1, 9)],
                chromosome: Some("NC_000001.11".to_string()),
                genomic_start: Some(1000),
                genomic_end: Some(1008),
                genome_build: Default::default(),
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            });
            // Genome forward: prefix + "TTTTTTTAC" (g.1000..1008) + suffix, so the
            // poly-T run is g.1000..1006 (revcomp of the transcript poly-A run).
            let prefix = "N".repeat(999);
            let suffix = "N".repeat(100);
            provider.add_genomic_sequence("NC_000001.11", format!("{}TTTTTTTAC{}", prefix, suffix));
            (projector, provider)
        }

        #[test]
        fn project_to_genomic_minus_strand_deletion_raw_vs_normalized() {
            let (projector, provider) = make_minus_homopolymer_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // c.9del is the transcript-3'-most representation of the deletion in
            // the poly-A run. On the minus strand that maps to g.1000 — the
            // genome-5' end of the poly-T run. The raw pivot intentionally does
            // NOT renormalize in the genomic frame (#785/#867), so
            // `project_to_genomic` returns the 5'-anchored g.1000del;
            // `project_to_genomic_normalized` 3'-shifts it to the spec-canonical
            // genome-3'-most position, g.1006del (#737). A minus-strand transcript
            // input is the case that actually exercises the split: tx-3' is
            // genome-5', so the raw and normalized genomic images genuinely differ.
            let cds = CdsVariant {
                accession: parse_accession("NM_HOMO_MINUS.1"),
                gene_symbol: Some("HOMOGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(9)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);

            let raw = vp
                .project_to_genomic(&input)
                .expect("minus-strand c.9del should project to g.");
            let raw_start = match raw {
                HgvsVariant::Genome(ref g) => {
                    assert_eq!(g.accession.to_string(), "NC_000001.11");
                    g.loc_edit
                        .location
                        .start
                        .inner()
                        .expect("start should be concrete")
                        .base
                }
                _ => panic!("expected Genome variant, got: {}", raw),
            };
            assert_eq!(
                raw_start, 1000,
                "raw project_to_genomic must NOT renormalize: the minus-strand c.9del \
                 pivot is the genome-5' end of the poly-T run (g.1000del), got g.{}del",
                raw_start
            );

            let norm = vp
                .project_to_genomic_normalized(&input)
                .expect("minus-strand c.9del should project (normalized)");
            let norm_start = match norm {
                HgvsVariant::Genome(ref g) => {
                    g.loc_edit
                        .location
                        .start
                        .inner()
                        .expect("start should be concrete")
                        .base
                }
                _ => panic!("expected Genome variant, got: {}", norm),
            };
            assert_eq!(
                norm_start, 1006,
                "project_to_genomic_normalized must re-normalize to the genome-3' end \
                 of the poly-T run (g.1006del), got g.{}del (#737)",
                norm_start
            );
        }

        /// Companion to the g.-only test above, exercising the *other* #737
        /// re-anchor site: the multi-axis `.genomic` field built in
        /// `project_single_inner` (via `project_variant`). The two sites apply
        /// the identical genomic-frame renormalization and could drift silently,
        /// so assert the same minus-strand deletion lands at the genome-3' end of
        /// the poly-T run (g.1006del) through a `VariantProjection.genomic`, not
        /// just through the g.-only `project_to_genomic`.
        #[test]
        fn project_variant_minus_strand_deletion_renormalizes_genomic_axis_to_3prime() {
            let (projector, provider) = make_minus_homopolymer_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // c.9del — the transcript-3'-most representation of the deletion in
            // the poly-A run — maps to the genome-5' end of the poly-T run. The
            // spec-canonical genomic output is the genome-3'-most position,
            // g.1006del; #737 renormalizes the re-anchored `.genomic` axis here.
            let cds = CdsVariant {
                accession: parse_accession("NM_HOMO_MINUS.1"),
                gene_symbol: Some("HOMOGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(9)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let proj = vp
                .project_variant(&HgvsVariant::Cds(cds), "NM_HOMO_MINUS.1")
                .expect("minus-strand c.9del should project (multi-axis)");
            let g = match proj.genomic {
                Some(HgvsVariant::Genome(ref g)) => g,
                other => panic!("expected a Genome `.genomic` axis, got: {:?}", other),
            };
            assert_eq!(g.accession.to_string(), "NC_000001.11");
            let start = g
                .loc_edit
                .location
                .start
                .inner()
                .expect("start should be concrete");
            assert_eq!(
                start.base, 1006,
                "the multi-axis `.genomic` field must re-normalize to the genome-3' \
                 end of the poly-T run (g.1006del), got g.{}del (#737)",
                start.base
            );
        }

        // -- 4: intronic offset, plus strand -----------------------------------

        #[test]
        fn project_to_genomic_intronic_offset_plus() {
            let (projector, provider) = make_intronic_test_data();
            let vp = VariantProjector::new(projector, provider);

            // NM_INTR.1 layout (plus strand):
            //   Exon 1: genome [1000, 1010), tx [0, 10)
            //   Intron: genome [1010, 2000)
            //   Exon 2: genome [2000, 2010), tx [10, 20)
            // c.10 is the last base of exon 1 (tx_pos = 9, 0-based, genome 1009).
            // c.10+5 → 5 bases into the intron from the 5' boundary → g.1014.
            let cds = CdsVariant {
                accession: parse_accession("NM_INTR.1"),
                gene_symbol: Some("INTRGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::with_offset(10, 5)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);
            let out = vp
                .project_to_genomic(&input)
                .expect("intronic c.10+5del should project");
            let g = match out {
                HgvsVariant::Genome(ref g) => g,
                _ => panic!("expected Genome variant"),
            };
            // Expect a deletion at g.1014 on NC_000001.11.
            assert_eq!(g.accession.to_string(), "NC_000001.11");
            let start = g
                .loc_edit
                .location
                .start
                .inner()
                .expect("start should be concrete");
            assert_eq!(
                start.base, 1014,
                "expected g.1014 for c.10+5 on plus strand, got: {}",
                start.base
            );
        }

        // -- 5: idempotence on Genome input ------------------------------------

        #[test]
        fn project_to_genomic_idempotent_on_genome_input() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // Build a plain Genome variant.
            let g = GenomeVariant {
                accession: parse_accession("NC_000001.11"),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(1003)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let input = HgvsVariant::Genome(g.clone());
            let out = vp
                .project_to_genomic(&input)
                .expect("Genome input should pass through");
            assert_eq!(
                out.to_string(),
                input.to_string(),
                "Genome input should be idempotent under project_to_genomic"
            );
        }

        /// An `NG_`-genomic input is already in its parent frame, so
        /// `project_to_genomic` must return it unchanged. Before #702 it was fed
        /// through `reanchor_genome_output`, which mistook the parent coordinate
        /// for an `NC_` coordinate and declined (`UnsupportedProjection`: endpoint
        /// outside the placed span) instead of passing the variant through.
        #[test]
        fn project_to_genomic_idempotent_on_ng_genome_input() {
            let (projector, mut provider) = make_nc_two_transcript_setup();
            // NG_900.1 placed on NC_000001.11, plus strand: NG_ base 1 == nc 1000.
            provider.add_genomic_placement(
                "NG_900.1",
                crate::reference::GenomicPlacement {
                    nc: Accession::new("NC", "000001", Some(11)),
                    parent_start: 1,
                    nc_start: 1000,
                    nc_end: 1008,
                    strand: crate::reference::Strand::Plus,
                    gaps: Vec::new(),
                },
            );
            let vp = VariantProjector::new(projector, provider);

            // NG_900.1:g.4C>A is in the NG_ frame; base 4 (< nc_start 1000) would
            // be rejected by `nc_to_parent` if treated as an NC_ coordinate.
            let g = GenomeVariant {
                accession: parse_accession("NG_900.1"),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let input = HgvsVariant::Genome(g);
            let out = vp
                .project_to_genomic(&input)
                .expect("NG_ genome input should pass through unchanged");
            assert_eq!(
                out.to_string(),
                input.to_string(),
                "NG_ genome input should be idempotent under project_to_genomic"
            );
        }

        // -- 6: missing parent NG/NC -------------------------------------------

        #[test]
        fn project_to_genomic_missing_parent_returns_unsupported() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // NM_TEST.1:c.4C>A — no genomic_context attached.
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let input = HgvsVariant::Cds(cds);
            let err = vp
                .project_to_genomic(&input)
                .expect_err("missing parent should error");
            match err {
                FerroError::UnsupportedProjection { reason } => {
                    assert!(
                        reason.contains("parent reference"),
                        "expected reason to mention 'parent reference', got: {}",
                        reason
                    );
                }
                other => panic!("expected UnsupportedProjection, got: {:?}", other),
            }
        }

        // -- 7: n. (non-coding) input ------------------------------------------

        #[test]
        fn project_to_genomic_tx_input_on_noncoding() {
            let (projector, provider) = make_noncoding_test_data();
            let vp = VariantProjector::new(projector, provider);

            // NR_TEST.1:n.5A>G on plus strand → n.5 = genome 1004.
            let tx = TxVariant {
                accession: parse_accession("NR_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    TxInterval::point(TxPos::new(5)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::G,
                    },
                ),
            };
            let tx = attach_genomic_context_tx(tx, nc_parent());
            let input = HgvsVariant::Tx(tx);
            let out = vp
                .project_to_genomic(&input)
                .expect("n. → g. projection should succeed");
            let g = match out {
                HgvsVariant::Genome(ref g) => g,
                _ => panic!("expected Genome variant"),
            };
            assert_eq!(g.accession.to_string(), "NC_000001.11");
            let s = g.to_string();
            assert!(
                s.starts_with("NC_000001.11") && s.contains(":g.1004A>G"),
                "expected NC_000001.11...:g.1004A>G, got: {}",
                s
            );
        }

        // -- 8: r. input -------------------------------------------------------

        #[test]
        fn project_to_genomic_rna_input_with_dna_bases() {
            use crate::hgvs::interval::RnaInterval;
            use crate::hgvs::location::RnaPos;
            use crate::hgvs::variant::RnaVariant;

            // Verifies r. → g. coordinate projection on the plus strand with
            // DNA-typed bases. RnaPos shape mirrors CdsPos so the coordinate
            // math is identical. (Plus-strand `Base::U` inputs are translated
            // U→T on the g. output — covered separately by
            // `project_to_genomic_rna_u_base_translated_to_t`.)
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // r.4 on NM_TEST.1 (plus strand) → g.1003 on NC_000001.11.
            let rna = RnaVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    RnaInterval::point(RnaPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let mut rna = rna;
            rna.accession = rna.accession.with_genomic_context(nc_parent());
            let input = HgvsVariant::Rna(rna);
            let out = vp
                .project_to_genomic(&input)
                .expect("r. → g. projection should succeed");
            let g = match out {
                HgvsVariant::Genome(ref g) => g,
                _ => panic!("expected Genome variant"),
            };
            // Pin both the interval and the bases: a coordinate regression
            // would otherwise pass `contains("C>A")` alone.
            let s = g.to_string();
            assert!(
                s.contains(":g.1003C>A"),
                "expected NC_000001.11...:g.1003C>A, got: {}",
                s
            );
            assert_eq!(g.accession.to_string(), "NC_000001.11");
        }

        /// A plus-strand `r.` input carrying `Base::U` is translated to DNA
        /// (`U`→`T`) on the g. output, so the emitted g. variant is valid DNA
        /// rather than an `…U>…` shape (#395 item 4).
        #[test]
        fn project_to_genomic_rna_u_base_translated_to_t() {
            use crate::hgvs::interval::RnaInterval;
            use crate::hgvs::location::RnaPos;
            use crate::hgvs::variant::RnaVariant;

            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // r.4u>g on NM_TEST.1 (plus strand) → g.1003; the RNA `u` reference
            // base must surface as DNA `T`, giving g.1003T>G (ref not validated
            // against the genome, so the edit's own bases are emitted).
            let mut rna = RnaVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    RnaInterval::point(RnaPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::U,
                        alternative: Base::G,
                    },
                ),
            };
            rna.accession = rna.accession.with_genomic_context(nc_parent());
            let out = vp
                .project_to_genomic(&HgvsVariant::Rna(rna))
                .expect("r. → g. projection should succeed");
            let s = out.to_string();
            assert!(
                s.contains(":g.1003T>G"),
                "RNA u> reference should emit DNA T (g.1003T>G), got: {s}"
            );
            assert!(
                !s.contains('U'),
                "g. output must not carry an RNA U base, got: {s}"
            );
        }

        // -- 8b: NG_/LRG_ re-anchor decline → error, not invalid HGVS (#655) ---

        /// An `NG_` parent with no registered placement cannot be re-anchored:
        /// cdot carries only the transcript's chromosome (`NC_`) alignment.
        /// `project_to_genomic` must decline rather than stamp the chromosome
        /// coordinate under the `NG_` accession (invalid HGVS) (#655).
        #[test]
        fn project_to_genomic_ng_parent_without_placement_declines() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, ng_parent("TEST", 1));
            let err = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect_err("NG_ parent without a placement must decline, not emit invalid HGVS");
            match err {
                FerroError::UnsupportedProjection { reason } => assert!(
                    reason.contains("NG_TEST.1") && reason.contains("no chromosomal placement"),
                    "expected a no-placement decline naming NG_TEST.1, got: {reason}"
                ),
                other => panic!("expected UnsupportedProjection, got: {other:?}"),
            }
        }

        /// The multi-axis sibling of the decline above (#2102). A bare `NG_`/`LRG_`
        /// genomic *input* carries parent-relative coordinates that only a
        /// chromosomal placement can map into the fan-out (`NC_`) frame. With no
        /// placement on the requested build, `project_variant_all` must surface the
        /// parent's decline the way `project_to_genomic` does — not degrade it into
        /// an empty `Ok(vec![])`, which a caller cannot distinguish from "this locus
        /// overlaps no transcripts".
        #[test]
        fn project_variant_all_ng_parent_without_placement_declines() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            // NG_TEST.1 has no registered chromosomal placement in the test provider.
            let g = GenomeVariant {
                accession: ng_parent("TEST", 1),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(5)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let err = vp
                .project_variant_all(&HgvsVariant::Genome(g))
                .expect_err("NG_ genomic input without a placement must decline, not return []");
            match err {
                FerroError::UnsupportedProjection { reason } => assert!(
                    reason.contains("NG_TEST.1") && reason.contains("no chromosomal placement"),
                    "expected a no-placement decline naming NG_TEST.1, got: {reason}"
                ),
                other => panic!("expected UnsupportedProjection, got: {other:?}"),
            }
        }

        /// A placement exists for the `NG_` parent, but the variant's chromosome
        /// coordinate falls outside the placed span, so it cannot be re-anchored
        /// into the parent frame. Decline rather than emit a chromosome
        /// coordinate under the `NG_` accession (#655).
        #[test]
        fn project_to_genomic_ng_parent_endpoint_outside_placement_declines() {
            let (projector, mut provider) = make_test_provider_and_projector();
            // NM_TEST.1 c.4 maps to chromosome 1003; place NG_TEST.1 on a
            // disjoint span [2000, 2010] so nc_to_parent(1003) declines.
            provider.add_genomic_placement(
                "NG_TEST.1",
                crate::reference::GenomicPlacement {
                    nc: Accession::new("NC", "000001", Some(11)),
                    parent_start: 1,
                    nc_start: 2000,
                    nc_end: 2010,
                    strand: crate::reference::Strand::Plus,
                    gaps: Vec::new(),
                },
            );
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, ng_parent("TEST", 1));
            let err = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect_err("an endpoint outside the placed span must decline");
            match err {
                FerroError::UnsupportedProjection { reason } => assert!(
                    reason.contains("outside the placed genomic span"),
                    "expected an out-of-span decline, got: {reason}"
                ),
                other => panic!("expected UnsupportedProjection, got: {other:?}"),
            }
        }

        /// After #2089 an LRG/NG whose only chromosomal placement is GRCh38
        /// declines an explicit GRCh37 request. The decline must name the build
        /// the placement *is* on and point at re-running under it, rather than
        /// claim no placement is known: the two causes want different user
        /// actions — an unplaced parent is a data gap, a placed-elsewhere parent
        /// is answerable by re-running with `--assembly GRCh38` (#2103).
        #[test]
        fn reanchor_ng_parent_placed_on_other_build_names_the_available_build() {
            let (projector, mut provider) = make_test_provider_and_projector();
            // NG_TEST.1 is placed only on GRCh38 (NC_000017.11).
            provider.add_genomic_placement(
                "NG_TEST.1",
                crate::reference::GenomicPlacement {
                    nc: Accession::new("NC", "000017", Some(11)),
                    parent_start: 1,
                    nc_start: 50_182_096,
                    nc_end: 50_182_106,
                    strand: crate::reference::Strand::Plus,
                    gaps: Vec::new(),
                },
            );
            let vp = VariantProjector::new(projector, provider);
            // A chromosome-frame genome variant stamped with the NG parent, as
            // `project_to_genomic` hands to `reanchor_genome_output`.
            let gv = GenomeVariant {
                accession: ng_parent("TEST", 1),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(50_182_100)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let err = vp
                .reanchor_genome_output(gv, Some("GRCh37"))
                .expect_err("a GRCh37 request on a GRCh38-only placement must decline");
            match err {
                FerroError::UnsupportedProjection { reason } => {
                    assert!(
                        reason.contains("GRCh38") && reason.contains("GRCh37"),
                        "decline must name both the available (GRCh38) and requested \
                         (GRCh37) builds, got: {reason}"
                    );
                    assert!(
                        reason.contains("--assembly GRCh38"),
                        "decline must point at re-running under the placement's own \
                         build, got: {reason}"
                    );
                    assert!(
                        !reason.contains("no chromosomal placement is known"),
                        "decline must not claim the placement is unknown when it exists \
                         on GRCh38, got: {reason}"
                    );
                    assert!(
                        reason.contains("NC_000017.11"),
                        "decline should name the placement's chromosome accession, \
                         got: {reason}"
                    );
                }
                other => panic!("expected UnsupportedProjection, got: {other:?}"),
            }
        }

        /// The genuine data-gap case is unchanged (#2103): an NG/LRG with no
        /// placement on any build still declines with the "no chromosomal
        /// placement is known" message, even when a build is explicitly
        /// requested. The build-aware branch must not swallow the unplaced case
        /// into the placed-elsewhere message.
        #[test]
        fn reanchor_ng_parent_with_no_placement_on_any_build_still_reports_unknown() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let gv = GenomeVariant {
                accession: ng_parent("TEST", 1),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(1003)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let err = vp
                .reanchor_genome_output(gv, Some("GRCh37"))
                .expect_err("no placement on any build must decline");
            match err {
                FerroError::UnsupportedProjection { reason } => assert!(
                    reason.contains("no chromosomal placement is known")
                        && reason.contains("NG_TEST.1"),
                    "expected the unplaced-parent message, got: {reason}"
                ),
                other => panic!("expected UnsupportedProjection, got: {other:?}"),
            }
        }

        /// De-anchor path: when the genomic axis cannot be re-anchored into the
        /// `NG_` parent frame (here the endpoint is outside the placement span),
        /// `frame_projection_owned` drops the genomic axis (reports `None`)
        /// rather than stamping the parent accession on an out-of-frame
        /// chromosome coordinate (#655). The transcript-relative coding form is
        /// still re-framed under the parent — degrading the unframable axis is
        /// preferable to dropping the whole projection.
        #[test]
        fn frame_projection_owned_drops_genomic_when_reanchor_declines() {
            let parent = ng_parent("900", 1);
            let placement = crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 1010,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            };
            // Genomic axis at chromosome 5000 — well outside the placed span.
            let genomic = HgvsVariant::Genome(GenomeVariant {
                accession: Accession::new("NC", "000001", Some(11)),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(5000)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            });
            let coding = HgvsVariant::Cds(CdsVariant {
                accession: parse_accession("NM_900.1"),
                gene_symbol: Some("GENE900".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            });
            let proj = VariantProjection {
                normalization_warnings: Vec::new(),
                axis_decline_reasons: AxisDeclineReasons::default(),
                genomic: Some(genomic),
                coding: Some(coding),
                noncoding: None,
                protein: None,
                rna: None,
                transcript_id: "NM_900.1".to_string(),
                gene_symbol: Some("GENE900".to_string()),
                is_frameshift: false,
                is_intronic: false,
                is_utr: false,
                affects_init: false,
            };
            let vp = VariantProjector::new(Projector::new(CdotMapper::new()), MockProvider::new());
            let framed = vp.frame_projection_owned(proj, &parent, Some(&placement));
            assert!(
                framed.genomic.is_none(),
                "genomic axis should be dropped when it cannot be re-anchored, got: {:?}",
                framed.genomic
            );
            // The coding axis is still re-framed under the NG_ parent.
            let coding_str = framed
                .coding
                .as_ref()
                .expect("coding axis retained")
                .to_string();
            assert!(
                coding_str.starts_with("NG_900.1("),
                "coding should be framed under the NG_ parent, got: {coding_str}"
            );
        }

        /// #860 Case B: under a bare `LRG_<n>` genomic parent, the fan-out
        /// coding/protein axes are relabeled to the input's LRG namespace
        /// (`LRG_<n>t<k>`/`LRG_<n>p<k>`) and rendered **bare** — not
        /// `LRG_<n>(LRG_<n>t<k>)` and not `LRG_<n>(NM_…)`.
        #[test]
        fn frame_projection_owned_relabels_lrg_namespace_bare() {
            use crate::hgvs::edit::ProteinEdit;
            use crate::hgvs::interval::ProtInterval;
            use crate::hgvs::location::{AminoAcid, ProtPos};
            use crate::hgvs::variant::ProteinVariant;

            let mut cdot = CdotMapper::new();
            // LRG file carries .1; the fan-out coding axis is .3 — base match.
            cdot.insert_lrg_mapping("LRG_24t1".to_string(), "NM_001114101.1".to_string());
            cdot.insert_lrg_mapping("LRG_24t2".to_string(), "NM_172369.2".to_string());
            let vp = VariantProjector::new(Projector::new(cdot), MockProvider::new());

            let parent = parse_accession("LRG_24"); // bare genomic LRG, is_lrg()
            let coding = HgvsVariant::Cds(CdsVariant {
                accession: parse_accession("NM_001114101.3"),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(127)),
                    NaEdit::Substitution {
                        reference: Base::G,
                        alternative: Base::A,
                    },
                ),
            });
            let protein = HgvsVariant::Protein(ProteinVariant {
                accession: parse_accession("NP_001107573.1"),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    ProtInterval::point(ProtPos::new(AminoAcid::Met, 1)),
                    ProteinEdit::whole_protein_unknown(),
                ),
            });
            let proj = VariantProjection {
                normalization_warnings: Vec::new(),
                axis_decline_reasons: AxisDeclineReasons::default(),
                genomic: None,
                coding: Some(coding),
                noncoding: None,
                protein: Some(protein),
                rna: None,
                transcript_id: "NM_001114101.3".to_string(),
                gene_symbol: None,
                is_frameshift: false,
                is_intronic: false,
                is_utr: false,
                affects_init: false,
            };
            let framed = vp.frame_projection_owned(proj, &parent, None);

            assert_eq!(
                framed.coding.unwrap().to_string(),
                "LRG_24t1:c.127G>A",
                "coding should render bare LRG_24t1 (no NM_, no LRG_24(...) wrapper)"
            );
            assert!(
                framed.protein.unwrap().to_string().starts_with("LRG_24p1:"),
                "protein should render bare LRG_24p1"
            );
        }

        /// #1712: the #860 namespace echo may only rename the `n.` axis when the
        /// LRG transcript and the resolved transcript serve the same bases.
        ///
        /// `c.` is CDS-relative and `p.` is residue-relative, so a differing
        /// 5'UTR length leaves both alone. A transcript coordinate is an offset
        /// into the served sequence, so the same difference silently moves the
        /// `n.` axis onto other bases — which is what
        /// `LRG_24t1:n.245_252del` was, against the real reference where
        /// `LRG_24t1` carries eight extra 5' bases.
        ///
        /// The first two arms are the discriminating pair: identical sequences
        /// must still rename (or the fix would be a blanket refusal that quietly
        /// retires #860 for this axis), differing ones must not.
        ///
        /// The third arm pins the *unverifiable* case, which
        /// [`Self::shares_transcript_frame`] documents and which neither of the
        /// other two reaches: a provider that resolves the `LRG_<n>t<k>` record
        /// but serves no bases for it. It declines, like a differing sequence —
        /// an unverifiable frame must not be treated as a matching one. It is
        /// pinned rather than left implicit because it is the arm with the
        /// widest blast radius: a provider that carries no transcript sequences
        /// at all would lose the #860 `n.`-axis echo for *every* row, and the
        /// only report of that is a `log::trace!`.
        ///
        /// Deliberately a unit test rather than one of the `tests/it/projection*`
        /// suites the repo normally asks projection changes to land in. This
        /// isolates `frame_projection_owned` by handing it a `VariantProjection`
        /// directly; routing the same case through `project_variant_all` would
        /// measure transcript enumeration and the reference's own LRG records
        /// instead of the rename gate. It is also the coverage that actually runs
        /// on PR CI — the reference-aware sibling
        /// (`mutalyzer_normalize_tests::lrg_noncoding_axis_names_the_transcript_it_was_measured_against`)
        /// needs `FERRO_MANIFEST` and only executes in the nightly job.
        #[test]
        fn frame_projection_owned_renames_the_noncoding_axis_only_on_a_shared_frame() {
            fn tx(id: &str, sequence: &str) -> Transcript {
                Transcript {
                    id: id.to_string(),
                    sequence: Some(sequence.to_string()),
                    cds_start: Some(1),
                    cds_end: Some(sequence.len() as u64),
                    exons: vec![Exon::new(1, 1, sequence.len() as u64)],
                    ..Default::default()
                }
            }
            /// The same record with no served bases — the LRG transcript is
            /// resolvable but its frame is unverifiable.
            fn tx_without_sequence(id: &str, len: u64) -> Transcript {
                Transcript {
                    id: id.to_string(),
                    sequence: None,
                    cds_start: Some(1),
                    cds_end: Some(len),
                    exons: vec![Exon::new(1, 1, len)],
                    ..Default::default()
                }
            }
            fn framed_noncoding(lrg: Transcript) -> String {
                let mut cdot = CdotMapper::new();
                cdot.insert_lrg_mapping("LRG_24t1".to_string(), "NM_001114101.1".to_string());
                let mut provider = MockProvider::new();
                provider.add_transcript(tx("NM_001114101.3", "ACGTACGTACGT"));
                provider.add_transcript(lrg);
                let vp = VariantProjector::new(Projector::new(cdot), provider);

                let noncoding = HgvsVariant::Tx(TxVariant {
                    accession: parse_accession("NM_001114101.3"),
                    gene_symbol: None,
                    loc_edit: LocEdit::new(
                        TxInterval::point(TxPos::new(5)),
                        NaEdit::Substitution {
                            reference: Base::A,
                            alternative: Base::G,
                        },
                    ),
                });
                let proj = VariantProjection {
                    normalization_warnings: Vec::new(),
                    axis_decline_reasons: AxisDeclineReasons::default(),
                    genomic: None,
                    coding: None,
                    noncoding: Some(noncoding),
                    protein: None,
                    rna: None,
                    transcript_id: "NM_001114101.3".to_string(),
                    gene_symbol: None,
                    is_frameshift: false,
                    is_intronic: false,
                    is_utr: false,
                    affects_init: false,
                };
                vp.frame_projection_owned(proj, &parse_accession("LRG_24"), None)
                    .noncoding
                    .expect("noncoding axis retained")
                    .to_string()
            }

            assert_eq!(
                framed_noncoding(tx("LRG_24t1", "ACGTACGTACGT")),
                "LRG_24t1:n.5A>G",
                "identical sequences share a transcript frame, so the #860 \
                 namespace echo still applies"
            );
            assert_eq!(
                framed_noncoding(tx("LRG_24t1", "TTTTTTTTACGTACGTACGT")),
                "LRG_24(NM_001114101.3):n.5A>G",
                "an eight-base 5' extension means n.5 names a different base on \
                 each accession, so the axis must keep the transcript it was \
                 measured against"
            );
            assert_eq!(
                framed_noncoding(tx_without_sequence("LRG_24t1", 12)),
                "LRG_24(NM_001114101.3):n.5A>G",
                "the LRG record resolves but serves no bases, so the frame is \
                 unverifiable and must not be treated as a matching one — even \
                 though every other field (length, cds_start, exons) agrees"
            );
        }

        /// #1712: re-deriving the `n.` axis on its own reference can split one
        /// edit into a cis allele (`c.145_147delinsTGG` -> `n.[389C>T;391C>G]`),
        /// and an allele renders its accession prefix from its first member. So
        /// framing under an `NG_`/`LRG_` parent must reach every member, as
        /// [`VariantProjector::apply_rna_framing`] already does for `r.`;
        /// otherwise the split axis keeps the bare accession it was derived on
        /// while the `c.` axis beside it is framed under the requested parent.
        #[test]
        fn frame_projection_owned_frames_every_member_of_a_split_noncoding_axis() {
            fn tx(id: &str, sequence: &str) -> Transcript {
                Transcript {
                    id: id.to_string(),
                    sequence: Some(sequence.to_string()),
                    cds_start: Some(1),
                    cds_end: Some(sequence.len() as u64),
                    exons: vec![Exon::new(1, 1, sequence.len() as u64)],
                    ..Default::default()
                }
            }
            fn member(pos: i64, reference: Base, alternative: Base) -> HgvsVariant {
                HgvsVariant::Tx(TxVariant {
                    accession: parse_accession("NM_001114101.3"),
                    gene_symbol: None,
                    loc_edit: LocEdit::new(
                        TxInterval::point(TxPos::new(pos)),
                        NaEdit::Substitution {
                            reference,
                            alternative,
                        },
                    ),
                })
            }
            fn framed_noncoding(parent: &str, lrg: Transcript) -> String {
                let mut cdot = CdotMapper::new();
                cdot.insert_lrg_mapping("LRG_24t1".to_string(), "NM_001114101.1".to_string());
                let mut provider = MockProvider::new();
                provider.add_transcript(tx("NM_001114101.3", "ACGTACGTACGT"));
                provider.add_transcript(lrg);
                let vp = VariantProjector::new(Projector::new(cdot), provider);

                let noncoding = HgvsVariant::Allele(AlleleVariant::new(
                    vec![member(5, Base::A, Base::G), member(7, Base::G, Base::T)],
                    AllelePhase::Cis,
                ));
                let proj = VariantProjection {
                    normalization_warnings: Vec::new(),
                    axis_decline_reasons: AxisDeclineReasons::default(),
                    genomic: None,
                    coding: None,
                    noncoding: Some(noncoding),
                    protein: None,
                    rna: None,
                    transcript_id: "NM_001114101.3".to_string(),
                    gene_symbol: None,
                    is_frameshift: false,
                    is_intronic: false,
                    is_utr: false,
                    affects_init: false,
                };
                vp.frame_projection_owned(proj, &parse_accession(parent), None)
                    .noncoding
                    .expect("noncoding axis retained")
                    .to_string()
            }

            assert_eq!(
                framed_noncoding("NG_012232.1", tx("LRG_24t1", "ACGTACGTACGT")),
                "NG_012232.1(NM_001114101.3):n.[5A>G;7G>T]",
                "every member of a split n. axis is framed under the NG_ parent"
            );
            assert_eq!(
                framed_noncoding("LRG_24", tx("LRG_24t1", "ACGTACGTACGT")),
                "LRG_24t1:n.[5A>G;7G>T]",
                "the #860 LRG namespace echo renames every member when the frames match"
            );
            assert_eq!(
                framed_noncoding("LRG_24", tx("LRG_24t1", "TTTTTTTTACGTACGTACGT")),
                "LRG_24(NM_001114101.3):n.[5A>G;7G>T]",
                "with differing frames every member keeps its resolved accession, \
                 framed under the LRG parent"
            );
        }

        /// `reanchor_genome_to_parent` declines an endpoint with no single
        /// resolved position (a compound `(a_b)` `UncertainBoundary::Range`)
        /// with `InvalidCoordinates` rather than stamping the parent accession
        /// on an unresolved coordinate (#655). This decline is defensive — the
        /// public `project_to_genomic` pivot rejects uncertain endpoints
        /// earlier — so it is exercised here directly.
        #[test]
        fn reanchor_genome_to_parent_declines_uncertain_endpoint() {
            use crate::hgvs::interval::UncertainBoundary;
            use crate::hgvs::Mu;
            let placement = crate::reference::GenomicPlacement {
                nc: Accession::new("NC", "000001", Some(11)),
                parent_start: 1,
                nc_start: 1000,
                nc_end: 1010,
                strand: crate::reference::Strand::Plus,
                gaps: Vec::new(),
            };
            // The end boundary is a compound range, so `.inner()` is `None`:
            // there is no single position to re-anchor.
            let mut interval = GenomeInterval::new(GenomePos::new(1003), GenomePos::new(1006));
            interval.end = UncertainBoundary::range(
                Mu::Certain(GenomePos::new(1004)),
                Mu::Certain(GenomePos::new(1006)),
            );
            let gv = GenomeVariant {
                accession: ng_parent("900", 1),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    interval,
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let err = VariantProjector::<MockProvider>::reanchor_genome_to_parent(gv, &placement)
                .expect_err("an uncertain endpoint must decline");
            match err {
                FerroError::InvalidCoordinates { msg } => assert!(
                    msg.contains("single resolved position"),
                    "expected an uncertain-position decline, got: {msg}"
                ),
                other => panic!("expected InvalidCoordinates, got: {other:?}"),
            }
        }

        // -- 8c: single-transcript project_variant re-anchors / degrades the
        //        genomic axis for an NG_/LRG_ parent (#702) --------------------

        /// `project_variant` re-anchors the `.genomic` axis into an `NG_`
        /// parent's own frame when a placement is known (#480/#702), rather than
        /// leaving the chromosome-frame pivot stamped with the `NG_` accession.
        #[test]
        fn project_variant_reanchors_genomic_into_ng_parent_with_placement() {
            let (projector, mut provider) = make_test_provider_and_projector();
            // NM_TEST.1 c.4 maps to chromosome 1003; place NG_TEST.1 so chromosome
            // 1000 == NG base 1, hence chromosome 1003 == NG_TEST.1:g.4.
            provider.add_genomic_placement(
                "NG_TEST.1",
                crate::reference::GenomicPlacement {
                    nc: Accession::new("NC", "000001", Some(11)),
                    parent_start: 1,
                    nc_start: 1000,
                    nc_end: 1010,
                    strand: crate::reference::Strand::Plus,
                    gaps: Vec::new(),
                },
            );
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, ng_parent("TEST", 1));
            let proj = vp
                .project_variant(&HgvsVariant::Cds(cds), "NM_TEST.1")
                .expect("project_variant should succeed");
            let g = proj
                .genomic
                .expect("genomic axis should be present and re-anchored");
            let s = g.to_string();
            assert!(
                s.starts_with("NG_TEST.1") && s.contains(":g.4C>A"),
                "expected re-anchored NG_TEST.1:g.4C>A, got: {s}"
            );
            assert!(proj.coding.is_some(), "coding axis should be present");
        }

        /// `project_variant` drops the `.genomic` axis to `None` for an `NG_`
        /// parent with no known placement rather than stamping the `NG_`
        /// accession on a chromosome coordinate (#655/#702). The coding/protein
        /// axes — still valid — are kept; unlike the g.-only `project_to_genomic`,
        /// the multi-axis path degrades rather than hard-errors.
        #[test]
        fn project_variant_drops_genomic_for_ng_parent_without_placement() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, ng_parent("TEST", 1));
            let proj = vp
                .project_variant(&HgvsVariant::Cds(cds), "NM_TEST.1")
                .expect("project_variant should still succeed (multi-axis)");
            assert!(
                proj.genomic.is_none(),
                "genomic axis should be dropped for an unframable NG_ parent, got: {:?}",
                proj.genomic
            );
            assert!(proj.coding.is_some(), "coding axis should be retained");
        }

        /// An `NC_` chromosome parent shares cdot's frame, so `project_variant`
        /// emits its `.genomic` unchanged (regression guard for the #702
        /// re-anchor path).
        #[test]
        fn project_variant_emits_nc_parent_genomic_unchanged() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(4)),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let proj = vp
                .project_variant(&HgvsVariant::Cds(cds), "NM_TEST.1")
                .expect("project_variant should succeed");
            let g = proj.genomic.expect("genomic axis present for NC_ parent");
            let s = g.to_string();
            assert!(
                s.starts_with("NC_000001.11") && s.contains(":g.1003C>A"),
                "expected NC_000001.11:g.1003C>A unchanged, got: {s}"
            );
        }

        // -- 8b: #887 — NG-parented pter/qter termini resolve on project_variant ---

        /// A projector whose provider knows only the NG parent's sequence, so a
        /// whole-arm terminus resolves against it. The reference's first and last
        /// bases are deliberately NOT part of a homopolymer run (`C…G`) so that
        /// `normalize(g.1del)` stays `g.1del` and `normalize(g.<len>del)` stays
        /// `g.<len>del` (an all-`A` ref would 3'-shift both to the same
        /// coordinate). Returns the projector and the transcript id to project
        /// against (`NM_TEST.1`, the input's own transcript).
        fn ng_parent_projector_with_seq(seq: &str) -> (VariantProjector<MockProvider>, String) {
            let projector = Projector::new(CdotMapper::new());
            let mut provider = MockProvider::new();
            provider.add_genomic_sequence("NG_TEST.1", seq.to_string());
            (
                VariantProjector::new(projector, provider),
                "NM_TEST.1".to_string(),
            )
        }

        #[test]
        fn project_variant_ng_parent_pter_resolves_genomic_887() {
            // len = 50, first base `C` (not shiftable), last base `G`.
            let (projector, tx_id) = ng_parent_projector_with_seq(&format!("C{}G", "A".repeat(48)));
            let v = crate::parse_hgvs("NG_TEST.1(NM_TEST.1):c.pterdel").unwrap();
            let proj = projector
                .project_variant(&v, &tx_id)
                .expect("pter must resolve, not error");
            assert_eq!(
                proj.genomic.as_ref().map(|g| g.to_string()),
                Some("NG_TEST.1:g.1del".to_string())
            );
            assert!(proj.protein.is_none());
            assert!(proj.coding.is_some(), "coding echoes the bare input form");
        }

        #[test]
        fn project_variant_ng_parent_qter_resolves_genomic_887() {
            let (projector, tx_id) = ng_parent_projector_with_seq(&format!("C{}G", "A".repeat(48)));
            let v = crate::parse_hgvs("NG_TEST.1(NM_TEST.1):c.qterdel").unwrap();
            let proj = projector
                .project_variant(&v, &tx_id)
                .expect("qter must resolve");
            assert_eq!(
                proj.genomic.as_ref().map(|g| g.to_string()),
                Some("NG_TEST.1:g.50del".to_string())
            );
        }

        #[test]
        fn project_variant_ng_parent_pter_qter_range_resolves_887() {
            let (projector, tx_id) = ng_parent_projector_with_seq(&format!("C{}G", "A".repeat(48)));
            let v = crate::parse_hgvs("NG_TEST.1(NM_TEST.1):c.pter_qterdel").unwrap();
            let proj = projector
                .project_variant(&v, &tx_id)
                .expect("pter_qter range must resolve");
            assert_eq!(
                proj.genomic.as_ref().map(|g| g.to_string()),
                Some("NG_TEST.1:g.1_50del".to_string())
            );
        }

        /// An unsupported terminus marker pair (`cen`) must decline with `None`
        /// — falling through to the normal rejection path — **even when the
        /// parent-length lookup would itself fail**. The marker-pair
        /// classification runs *before* the parent-length lookup, so an
        /// unsupported pair never leaks an incidental length-lookup `Some(Err)`
        /// (which is meaningful only for a supported `pter`/`qter` terminus) and
        /// so aborts the whole projection instead of the intended fall-through.
        #[test]
        fn unsupported_cen_terminus_declines_before_parent_length_lookup_887() {
            let (projector, _tx) = ng_parent_projector_with_seq(&format!("C{}G", "A".repeat(48)));
            // Parent `NG_MISSING.1` is unknown to the provider, so a length
            // lookup against it errors — the exact condition that previously
            // leaked a `Some(Err(..))` for the unsupported `cen` pair.
            let HgvsVariant::Cds(cds) = crate::parse_hgvs("NM_TEST.1:c.cendel").unwrap() else {
                panic!("c.cendel must parse as a Cds variant");
            };
            let cds = attach_genomic_context_cds(cds, ng_parent("MISSING", 1));
            let variant = HgvsVariant::Cds(cds);
            assert!(
                projector.project_cds_terminus_to_parent(&variant).is_none(),
                "unsupported cen terminus must decline with None, not surface a \
                 parent-length-lookup error",
            );
        }

        #[test]
        fn project_variant_pter_transcript_id_mismatch_still_errors_887() {
            // The early terminus guard must sit AFTER a transcript_id match check,
            // so a mismatched target still errors instead of silently resolving.
            let (projector, _tx) = ng_parent_projector_with_seq(&format!("C{}G", "A".repeat(48)));
            let v = crate::parse_hgvs("NG_TEST.1(NM_TEST.1):c.pterdel").unwrap();
            assert!(projector.project_variant(&v, "NM_OTHER.9").is_err());
        }

        #[test]
        fn bare_nm_coding_input_genomic_stays_none_886() {
            // A bare NM_ (no LRG parent, no genomic_context) must keep the genomic
            // axis None — the #886 fill is gated on a derivable LRG parent.
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let v = crate::parse_hgvs("NM_TEST.1:c.4C>A").unwrap();
            let proj = vp.project_variant(&v, "NM_TEST.1").unwrap();
            assert!(proj.genomic.is_none());
        }

        // -- 9: protein input → unsupported ------------------------------------

        #[test]
        fn project_to_genomic_unsupported_for_protein() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            let input = crate::parse_hgvs("NP_TEST.1:p.Arg2Cys").expect("p. parse should succeed");
            assert!(matches!(input, HgvsVariant::Protein(_)));
            let err = vp
                .project_to_genomic(&input)
                .expect_err("p. → g. should be unsupported");
            assert!(
                matches!(err, FerroError::UnsupportedProjection { .. }),
                "expected UnsupportedProjection for p., got: {:?}",
                err
            );
        }

        // -- 10: genome allele input → idempotent (#851) -----------------------

        #[test]
        fn project_to_genomic_genome_allele_is_idempotent() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            let v1 = crate::parse_hgvs("chr1:g.1003C>A").expect("parse v1");
            let v2 = crate::parse_hgvs("chr1:g.1006T>A").expect("parse v2");
            let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![v1, v2]));
            // Members are already Genome → each passes through unchanged and the
            // allele reassembles as itself (#851 routes alleles per member).
            let out = vp
                .project_to_genomic(&allele)
                .expect("genome allele projects idempotently (#851)");
            assert_eq!(out, allele);
        }

        // -- 11: ? position sentinel → unsupported -----------------------------

        #[test]
        fn project_to_genomic_unknown_position_returns_unsupported() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // Build NG_TEST.1(NM_TEST.1):c.?C>A — start/end are CdsPos::unknown(None).
            let unknown_pos = CdsPos::unknown(None);
            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1").with_genomic_context(ng_parent("TEST", 1)),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    CdsInterval::point(unknown_pos),
                    NaEdit::Substitution {
                        reference: Base::C,
                        alternative: Base::A,
                    },
                ),
            };
            let input = HgvsVariant::Cds(cds);
            let err = vp
                .project_to_genomic(&input)
                .expect_err("? position should be unsupported");
            assert!(
                matches!(err, FerroError::UnsupportedProjection { .. }),
                "expected UnsupportedProjection for unknown position, got: {:?}",
                err
            );
        }

        // -- 12: parsed `c.?` routes to UnsupportedProjection ------------------

        /// Pins that a *parsed* unknown-position input (`UncertainBoundary::
        /// Single(Mu::Unknown)`) routes to `UnsupportedProjection`, not
        /// `InvalidCoordinates`. Test 11 above covers the synthetic
        /// `CdsPos::unknown()` shape; this one covers the parser-produced
        /// shape, which has different AST internals and previously slipped
        /// through `.inner()` as `None` indistinguishable from a Range.
        #[test]
        fn project_to_genomic_parsed_question_position_returns_unsupported() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // `c.?_10del` parses to a Cds variant whose start endpoint is
            // `UncertainBoundary::Single(Mu::Unknown)`. We need to attach a
            // genomic_context so the variant kind is correct; reading the
            // parsed variant out and mutating its accession is sufficient.
            let parsed = crate::parse_hgvs("NM_TEST.1:c.?_10del").expect("parse should succeed");
            let cds = match parsed {
                HgvsVariant::Cds(c) => c,
                other => panic!("expected Cds variant, got: {:?}", other),
            };
            let cds = attach_genomic_context_cds(cds, ng_parent("TEST", 1));
            let input = HgvsVariant::Cds(cds);

            let err = vp
                .project_to_genomic(&input)
                .expect_err("parsed c.? should be unsupported");
            match err {
                FerroError::UnsupportedProjection { reason } => {
                    assert!(
                        reason.contains("unknown position") || reason.contains("`?`"),
                        "expected reason to mention unknown position, got: {}",
                        reason
                    );
                }
                other => panic!(
                    "expected UnsupportedProjection for parsed c.?_10del, got: {:?}",
                    other
                ),
            }
        }

        // -- 13 + 14: UTR position projection (c.*N, c.-N) ---------------------

        /// Build a fixture with 5'UTR (3 bases) + CDS (9 bases) + 3'UTR (3 bases) so
        /// c.-1, c.1, c.9, c.*1 etc. all have well-defined genomic counterparts.
        ///
        /// Layout (plus strand):
        ///   Exon 1: genome [1000, 1015), tx [0, 15)  — 15 bp
        ///   cds_start = 3 (0-based)  ⇒ c.-3 = g.1000, c.-1 = g.1002
        ///   cds_end   = 12 (exclusive) ⇒ c.1 = g.1003, c.9 = g.1011, c.*1 = g.1012
        ///   sequence  = "TTTATGCGCTAAGGG" (5'UTR + CDS + 3'UTR)
        fn make_utr_test_provider_and_projector() -> (Projector, MockProvider) {
            let mut cdot = CdotMapper::new();
            cdot.add_transcript(
                "NM_UTR.1".to_string(),
                CdotTranscript {
                    cds_start_incomplete: false,
                    gene_name: Some("UTRGENE".to_string()),
                    contig: "chr1".to_string(),
                    strand: ProvStrand::Plus,
                    exons: vec![[1000, 1015, 0, 15]],
                    cds_start: Some(3),
                    cds_end: Some(12),
                    gene_id: None,
                    protein: Some("NP_UTR.1".to_string()),
                    exon_cigars: Vec::new(),
                },
            );
            let projector = Projector::new(cdot);

            let mut provider = MockProvider::new();
            provider.add_transcript(Transcript {
                cds_start_incomplete: false,
                id: "NM_UTR.1".to_string(),
                gene_symbol: Some("UTRGENE".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("TTTATGCGCTAAGGG".to_string()),
                cds_start: Some(4), // 1-based inclusive
                cds_end: Some(12),
                exons: vec![Exon::with_genomic(1, 1, 15, 1000, 1014)],
                chromosome: Some("chr1".to_string()),
                genomic_start: Some(1000),
                genomic_end: Some(1014),
                genome_build: Default::default(),
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
                protein_id: Some("NP_UTR.1".to_string()),
            });
            // 999 leading Ns so HGVS g.1000 (the exon's `genome_start`) maps to
            // 0-based index 999, matching every other fixture and the real
            // genome-coordinate convention (HGVS g.X == 0-based X-1). The exon
            // genome and transcript sequences are then identical, so the #644
            // sequence-aware correction is a no-op here.
            let prefix = "N".repeat(999);
            let suffix = "N".repeat(100);
            provider.add_genomic_sequence("chr1", format!("{}TTTATGCGCTAAGGG{}", prefix, suffix));
            (projector, provider)
        }

        #[test]
        fn project_to_genomic_3utr_star_position() {
            let (projector, provider) = make_utr_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // c.*1A>G on NM_UTR.1 → tx_pos = cds_end (12) → genome 1012.
            // (Without the utr3-aware fix in data::mapping::cds_to_genome, ferro
            // silently mapped c.*1 as c.1 and produced g.1003.)
            let cds = CdsVariant {
                accession: parse_accession("NM_UTR.1"),
                gene_symbol: Some("UTRGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 1,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::G,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);

            let out = vp
                .project_to_genomic(&input)
                .expect("c.*1A>G should project");
            let g = match out {
                HgvsVariant::Genome(ref g) => g,
                _ => panic!("expected Genome variant"),
            };
            assert_eq!(g.accession.to_string(), "NC_000001.11");
            let s = g.to_string();
            assert!(
                s.contains(":g.1012A>G"),
                "expected NC_000001.11...:g.1012A>G for c.*1A>G, got: {}",
                s
            );
        }

        /// #1768: an `n.*N` endpoint on the genome-pivot path must be REFUSED,
        /// not silently reinterpreted onto the CDS axis.
        ///
        /// `TxPos::downstream` states `*N` as "N bases after the transcript end";
        /// `CdsPos::utr3` states it as "N bases after the stop codon". The pivot's
        /// `TxPos` → `CdsPos` reshape equates the two, and on any transcript with a
        /// 3'UTR they name different bases. `NM_UTR.1` is 15 bases with the CDS at
        /// tx 4..12 (1-based), so before this guard the measured result was:
        ///
        /// ```text
        /// in : NC_000001.11(NM_UTR.1):n.*1del
        /// out: g. = NC_000001.11(UTRGENE):g.1012del
        ///      c. = NC_000001.11(NM_UTR.1):c.*1del
        ///      n. = NC_000001.11(NM_UTR.1):n.13del      <-- marker dropped, renumbered
        /// ```
        ///
        /// i.e. the `*` was read as a CDS-relative marker and then dropped entirely
        /// from the axis it was authored on. The transcript axis is rebuilt from the
        /// mapped genome coordinate, so no later step can restore it — which is why
        /// this refuses rather than repairs, matching `project_noncoding_direct`.
        #[test]
        fn project_to_genomic_refuses_downstream_n_position_on_a_coding_transcript() {
            let (projector, provider) = make_utr_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // `n.*1` is not obtainable from `parse_hgvs` in every mode, so build the
            // AST directly — `TxPos::downstream` is public API and a caller can hand
            // this shape in.
            let tx = TxVariant {
                accession: parse_accession("NM_UTR.1").with_genomic_context(nc_parent()),
                gene_symbol: Some("UTRGENE".to_string()),
                loc_edit: LocEdit::new(
                    TxInterval::point(TxPos::downstream(1)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let input = HgvsVariant::Tx(tx);

            let err = vp
                .project_to_genomic(&input)
                .expect_err("an n.*N endpoint must be refused on the genome-pivot path");
            match err {
                FerroError::UnsupportedProjection { ref reason } => assert!(
                    reason.contains("3'-downstream (`*N`)"),
                    "expected the 3'-downstream refusal, got {reason:?}"
                ),
                other => panic!("expected UnsupportedProjection, got {other:?}"),
            }

            // The whole multi-axis projection declines too — this is where the
            // renumbered `n.13del` used to surface.
            let err = vp
                .project_variant(&input, "NM_UTR.1")
                .expect_err("project_variant must not report a renumbered n. axis");
            assert!(
                matches!(err, FerroError::UnsupportedProjection { .. }),
                "expected UnsupportedProjection from project_variant, got {err:?}"
            );

            // Scoped to the marker, not to the axis: the same edit at the plain
            // transcript position `n.13` (which IS `c.*1` here) still projects.
            let plain = {
                let mut v = input.clone();
                if let HgvsVariant::Tx(t) = &mut v {
                    t.loc_edit.location = TxInterval::point(TxPos::new(13));
                }
                v
            };
            let g = vp
                .project_to_genomic(&plain)
                .expect("a plain n. position must still project");
            assert!(
                g.to_string().contains("g.1012del"),
                "expected g.1012del for n.13del, got {g}"
            );
        }

        /// #1768, the non-coding half — and the worse of the two, because the
        /// reinterpretation is exact.
        ///
        /// `map_cnr_position_to_genome`'s non-coding branch never reads `utr3` at
        /// all: it takes `base` as a 1-based transcript position and maps it. So
        /// before this guard `n.*5del` and `n.5del` on `NR_TEST.1` produced the
        /// same measured genomic form, `NC_000001.11(NCGENE):g.1004del` — the
        /// issue's "`n.*5` is silently reinterpreted as `n.5`", literally.
        ///
        /// Asserted through `project_to_genomic` rather than `project_variant`: the
        /// non-coding branch of the multi-axis rebuild is separately unreachable
        /// (the g.→c. step declines with `TranscriptNotOverlapping` for a
        /// transcript with no CDS), so the pivot is where this input's behaviour is
        /// observable.
        #[test]
        fn project_to_genomic_refuses_downstream_n_position_on_a_noncoding_transcript() {
            let (projector, provider) = make_noncoding_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            let mk = |loc: TxInterval| {
                HgvsVariant::Tx(TxVariant {
                    accession: parse_accession("NR_TEST.1").with_genomic_context(nc_parent()),
                    gene_symbol: Some("NCGENE".to_string()),
                    loc_edit: LocEdit::new(
                        loc,
                        NaEdit::Deletion {
                            sequence: None,
                            length: None,
                        },
                    ),
                })
            };

            let err = vp
                .project_to_genomic(&mk(TxInterval::point(TxPos::downstream(5))))
                .expect_err("an n.*N endpoint must be refused on a non-coding transcript too");
            match err {
                FerroError::UnsupportedProjection { ref reason } => assert!(
                    reason.contains("3'-downstream (`*N`)"),
                    "expected the 3'-downstream refusal, got {reason:?}"
                ),
                other => panic!("expected UnsupportedProjection, got {other:?}"),
            }

            // The position the input was being silently read as still projects.
            let g = vp
                .project_to_genomic(&mk(TxInterval::point(TxPos::new(5))))
                .expect("a plain n. position must still project");
            assert!(
                g.to_string().contains("g.1004del"),
                "expected g.1004del for n.5del, got {g}"
            );
        }

        /// #1768, the `r.` half — the case the axis-scoped guard above cannot
        /// reach, because it depends on the transcript rather than on the axis.
        ///
        /// On a CODING transcript `r.*N` genuinely means `c.*N` and must keep
        /// projecting (pinned by the test directly below). On a NON-coding one
        /// there is no stop codon for `*N` to be relative to, and
        /// `map_cnr_position_to_genome`'s non-coding branch never reads `utr3`
        /// — so before this guard `r.*5del` and `r.5del` on `NR_TEST.1` both
        /// produced `NC_000001.11(NCGENE):g.1004del`, byte-identical. That is
        /// the same "two descriptions, one answer" defect the `n.` guard
        /// refuses, on the sibling arm of the same `match`.
        ///
        /// `project_noncoding_direct` already refuses `*N` on BOTH axes (its
        /// `to_tx` reshape folds `RnaPos::utr3` into `TxPos::downstream` before
        /// the guard), so without this the two paths disagreed about `r.*N`.
        #[test]
        fn project_to_genomic_refuses_downstream_r_position_on_a_noncoding_transcript() {
            use crate::hgvs::interval::RnaInterval;
            use crate::hgvs::location::RnaPos;
            use crate::hgvs::variant::RnaVariant;

            let (projector, provider) = make_noncoding_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let mk = |utr3: bool, base: i64| {
                HgvsVariant::Rna(RnaVariant {
                    accession: parse_accession("NR_TEST.1").with_genomic_context(nc_parent()),
                    gene_symbol: Some("NCGENE".to_string()),
                    loc_edit: LocEdit::new(
                        RnaInterval::point(RnaPos {
                            base,
                            offset: None,
                            utr3,
                        }),
                        NaEdit::Deletion {
                            sequence: None,
                            length: None,
                        },
                    ),
                })
            };

            let err = vp
                .project_to_genomic(&mk(true, 5))
                .expect_err("an r.*N endpoint must be refused on a non-coding transcript");
            match err {
                FerroError::UnsupportedProjection { ref reason } => assert!(
                    reason.contains("3'-downstream (`*N`)")
                        && reason.contains("non-coding transcript"),
                    "expected the non-coding 3'-downstream refusal, got {reason:?}"
                ),
                other => panic!("expected UnsupportedProjection, got {other:?}"),
            }

            // The position `r.*5` was silently being read as. It still projects,
            // so the guard is scoped to the marker and has not disabled the axis.
            let g = vp
                .project_to_genomic(&mk(false, 5))
                .expect("a plain r. position must still project");
            assert!(
                g.to_string().contains("g.1004del"),
                "expected g.1004del for r.5del, got {g}"
            );
        }

        /// The guard is `n.`-only. An `r.*N` input is a different claim — on a
        /// coding transcript the `r.` axis IS the `c.` axis (`background/
        /// numbering.md` L58/L61, pinned by #469/#1177), so `r.*1` genuinely means
        /// `c.*1` and must keep projecting.
        #[test]
        fn project_to_genomic_still_accepts_a_downstream_r_position() {
            use crate::hgvs::interval::RnaInterval;
            use crate::hgvs::location::RnaPos;
            use crate::hgvs::variant::RnaVariant;

            let (projector, provider) = make_utr_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            let rna = HgvsVariant::Rna(RnaVariant {
                accession: parse_accession("NM_UTR.1").with_genomic_context(nc_parent()),
                gene_symbol: Some("UTRGENE".to_string()),
                loc_edit: LocEdit::new(
                    RnaInterval::point(RnaPos {
                        base: 1,
                        offset: None,
                        utr3: true,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            });
            let g = vp
                .project_to_genomic(&rna)
                .expect("r.*1 must still project — it is the c.*1 axis");
            assert!(
                g.to_string().contains("g.1012del"),
                "expected g.1012del for r.*1del, got {g}"
            );
        }

        /// A transcript whose cdot exon→genome map (e.g. #790-derived) **strips**
        /// the post-transcriptional poly-A tail: the cdot exon ends at tx 12
        /// (genome 1011 inclusive / 1012 exclusive), but the transcript FASTA is
        /// 15 bases long — a 3-base poly-A tail (tx 12..15) with no exon. This
        /// mirrors NM_003002.2 (#797), where the last exon ends at tx 1364 but
        /// the FASTA is 1382 bases.
        fn make_polya_test_provider_and_projector() -> (Projector, MockProvider) {
            let mut cdot = CdotMapper::new();
            cdot.add_transcript(
                "NM_POLYA.1".to_string(),
                CdotTranscript {
                    cds_start_incomplete: false,
                    gene_name: Some("POLYAGENE".to_string()),
                    contig: "chr1".to_string(),
                    strand: ProvStrand::Plus,
                    // exon covers only the genomic core (poly-A stripped): tx 0..12.
                    exons: vec![[1000, 1012, 0, 12]],
                    cds_start: Some(3),
                    cds_end: Some(9),
                    gene_id: None,
                    protein: Some("NP_POLYA.1".to_string()),
                    exon_cigars: Vec::new(),
                },
            );
            let projector = Projector::new(cdot);

            let mut provider = MockProvider::new();
            // FASTA carries the full 15-base transcript incl. the 3-base poly-A
            // tail ("AAA"); cds is c.1..c.6 (tx 3..9), 3'UTR core c.*1..c.*3
            // (tx 9..12), poly-A c.*4..c.*6 (tx 12..15).
            provider.add_transcript(Transcript {
                cds_start_incomplete: false,
                id: "NM_POLYA.1".to_string(),
                gene_symbol: Some("POLYAGENE".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("TTTATGCGCGTAAA".to_string() + "A"), // 15 bases, trailing AAA tail
                cds_start: Some(4),                                 // 1-based inclusive
                cds_end: Some(9),
                exons: vec![Exon::with_genomic(1, 1, 12, 1000, 1011)],
                chromosome: Some("chr1".to_string()),
                genomic_start: Some(1000),
                genomic_end: Some(1011),
                genome_build: Default::default(),
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
                protein_id: Some("NP_POLYA.1".to_string()),
            });
            // Genomic bases: 999 leading bases so HGVS g.1000 == 0-based index 999,
            // then the 12-base exon core (indices 999..1010), then a downstream
            // tail past the stripped exon (g.1012, g.1013, …). The poly-A walk is
            // base-agnostic, so the downstream bases don't affect the *walk*; but
            // they DO feed the genomic-frame renormalization the public
            // `project_to_genomic` runs on its output, so the flanks are
            // **non-repeating** (a repeating `ACGT`/`CAGT` cycle, no homopolymer at
            // any single position) — a single-base del at g.1012 / g.1013 then
            // stays put under 3'-shifting, exercising normalization without moving
            // the asserted coordinate. The same bases are registered under the
            // `NC_000001.11` output accession so normalization can fetch them
            // (registering only `chr1` would silently fall back to the
            // un-normalized form; #797 review).
            let genomic = polya_genomic_sequence();
            provider.add_genomic_sequence("chr1", genomic.clone());
            provider.add_genomic_sequence("NC_000001.11", genomic);
            (projector, provider)
        }

        /// Build the shared genomic backbone for the poly-A fixtures: a
        /// non-repeating `ACGT`-cycle prefix (indices 0..999), the 12-base exon
        /// core `TTTATGCGCGTA` (indices 999..1011 → HGVS g.1000..g.1011), and a
        /// non-repeating downstream `CAGT`-cycle tail (indices 1011.. → g.1012+).
        /// Non-repeating flanks keep single-base dels at the asserted poly-A
        /// coordinates stable under genomic-frame renormalization.
        fn polya_genomic_sequence() -> String {
            let cycle = |pat: &str, len: usize| -> String {
                pat.chars().cycle().take(len).collect::<String>()
            };
            let prefix = cycle("ACGT", 999);
            let exon = "TTTATGCGCGTA"; // 12 bases, indices 999..1011
            let downstream = cycle("CAGT", 100); // indices 1011..
            format!("{prefix}{exon}{downstream}")
        }

        /// A `c.*` position in the genomic CORE of the 3'UTR projects normally
        /// (unchanged by #797). c.*1 = tx 9 → genome 1009.
        #[test]
        fn project_to_genomic_polya_core_3utr_unchanged() {
            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 1,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let out = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect("c.*1del should project (genomic-core 3'UTR)");
            let s = match out {
                HgvsVariant::Genome(ref g) => g.to_string(),
                _ => panic!("expected Genome variant"),
            };
            assert!(
                s.contains(":g.1009del"),
                "expected g.1009del for c.*1del, got: {s}"
            );
        }

        /// A `c.*` position in the POLY-A region (past the stripped exon end, but
        /// within the true transcript length) projects via the contiguous
        /// downstream genome walk (#797). c.*4 = tx 12 → genome 1012 (exon
        /// genome_end, exclusive → first downstream base).
        #[test]
        fn project_to_genomic_polya_region_walks_downstream() {
            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 4,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let out = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect("c.*4del (poly-A region) should project via contiguous walk");
            let s = match out {
                HgvsVariant::Genome(ref g) => g.to_string(),
                _ => panic!("expected Genome variant"),
            };
            assert!(
                s.contains(":g.1012del"),
                "expected g.1012del for c.*4del (poly-A walk), got: {s}"
            );
        }

        /// A `c.*N+k` whose base is in the poly-A region folds the downstream
        /// offset linearly (#797), matching mutalyzer / the normalizer's
        /// `c.*N+k → c.*(N+k)`. c.*4+1 → effective tx 13 → genome 1013.
        #[test]
        fn project_to_genomic_polya_region_with_offset_folds_linearly() {
            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 4,
                        offset: Some(1),
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let out = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect("c.*4+1del (poly-A region, +offset) should project");
            let s = match out {
                HgvsVariant::Genome(ref g) => g.to_string(),
                _ => panic!("expected Genome variant"),
            };
            assert!(
                s.contains(":g.1013del"),
                "expected g.1013del for c.*4+1del (poly-A walk + offset), got: {s}"
            );
        }

        /// #797 (multi-axis): a `c.*` poly-A position routed through the full
        /// `project_variant` / `project` / `project_variant_all` public APIs must
        /// not be rejected as `TranscriptNotOverlapping`. The synthetic poly-A
        /// genome coordinate is outside the cdot exon span by construction, so the
        /// usual genome→CDS re-derivation cannot round-trip it; the projection must
        /// short-circuit, keeping the input's own coding form and the contiguous
        /// downstream genomic coordinate.
        #[test]
        fn project_variant_polya_region_multiaxis_short_circuits() {
            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 4,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let proj = vp
                .project_variant(&HgvsVariant::Cds(cds), "NM_POLYA.1")
                .expect("poly-A c.*4del must project through project_variant (multi-axis)");
            // Genomic axis: the contiguous downstream walk, NC parent unchanged.
            let g = proj
                .genomic
                .as_ref()
                .expect("poly-A multi-axis projection must carry a genomic axis");
            assert!(
                g.to_string().contains(":g.1012del"),
                "expected g.1012del genomic axis, got: {g}"
            );
            // Coding axis: the input's own c.*4del form is preserved (poly-A
            // positions cannot be re-derived from the synthetic genome coordinate).
            let c = proj
                .coding
                .as_ref()
                .expect("poly-A multi-axis projection must carry a coding axis");
            assert!(
                c.to_string().contains("c.*4del"),
                "expected the input c.*4del coding axis preserved, got: {c}"
            );
            // A 3'UTR / poly-A position has no protein consequence.
            assert!(!proj.is_intronic, "poly-A 3'UTR position is not intronic");
        }

        /// Minus-strand analogue: a `c.*` poly-A position projects through the
        /// multi-axis public API without a `TranscriptNotOverlapping` rejection.
        #[test]
        fn project_variant_minus_polya_region_multiaxis_short_circuits() {
            let (projector, provider) = make_minus_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_MPOLYA.1"),
                gene_symbol: Some("MPOLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 4,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let proj = vp
                .project_variant(&HgvsVariant::Cds(cds), "NM_MPOLYA.1")
                .expect("minus-strand poly-A c.*4del must project through project_variant");
            let g = proj
                .genomic
                .as_ref()
                .expect("poly-A multi-axis projection must carry a genomic axis");
            assert!(
                g.to_string().contains(":g.999del"),
                "expected g.999del genomic axis, got: {g}"
            );
            let c = proj
                .coding
                .as_ref()
                .expect("poly-A multi-axis projection must carry a coding axis");
            assert!(
                c.to_string().contains("c.*4del"),
                "expected the input c.*4del coding axis preserved, got: {c}"
            );
        }

        /// #797 (multi-axis gate): the poly-A short-circuit must fire **only** for
        /// a `c.*` (CDS) endpoint. A bare transcript-coordinate `n.` input that
        /// lands off the cdot exon span is NOT a poly-A 3'UTR endpoint — it has no
        /// `c.*` poly-A semantics — so it must still raise the canonical
        /// `TranscriptNotOverlapping` decline rather than being smuggled through
        /// the bypass and returned in the `.coding` slot.
        ///
        /// `n.13` on `NM_POLYA.1` is tx index 12, which is off the cdot exon
        /// (`tx 0..12`) — the same genome neighborhood the poly-A walk targets for
        /// the `c.*4` case. Because the poly-A genome→genome walk fallback in
        /// `project_to_genomic_nc` self-gates on a `c.*` (`p.utr3`) endpoint, the
        /// `n.` input never synthesizes an outside-span genome coordinate: it
        /// declines cleanly during projection rather than being smuggled through
        /// the multi-axis short-circuit and returned in the `.coding` slot. With
        /// the looser `!Genome` gate, a future `project_to_genomic_nc` that did
        /// synthesize such a coordinate for an `n.`/`r.` input would have wrongly
        /// taken the bypass; the `Cds`-only gate forecloses that.
        #[test]
        fn project_variant_offexon_noncoding_input_is_not_polya_short_circuited() {
            use crate::hgvs::interval::TxInterval;
            use crate::hgvs::location::TxPos;
            use crate::hgvs::variant::TxVariant;

            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let tx = TxVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    TxInterval::point(TxPos::new(13)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let tx = attach_genomic_context_tx(tx, nc_parent());
            let result = vp.project_variant(&HgvsVariant::Tx(tx), "NM_POLYA.1");
            let err = result.expect_err(
                "an off-exon n. input is not a c.* poly-A endpoint and must \
                 decline, not take the poly-A multi-axis bypass",
            );
            // The decline is a clean projection failure, NOT a multi-axis bypass:
            // the input must never come back with the `n.` form parked in the
            // `.coding` slot (which is what the over-broad `!Genome` gate allowed).
            assert!(
                matches!(
                    err,
                    FerroError::TranscriptNotOverlapping { .. }
                        | FerroError::InvalidCoordinates { .. }
                ),
                "expected a clean projection decline for an off-exon n. input, \
                 got: {err:?}",
            );
        }

        /// #797 (poly-A fallback gate, c.-only): the `project_to_genomic`
        /// poly-A walk fallback must fire **only** for a `c.` (CDS) input. An
        /// off-exon `n.*` (`Tx`) endpoint is reshaped into a `CdsPos` with
        /// `utr3` set for this projection closure, so without the `c.`-only gate
        /// it would be reinterpreted as a `c.*` poly-A walk and emit a genomic
        /// coordinate — a coordinate class that has no poly-A semantics. It must
        /// instead decline. `n.13` on `NM_POLYA.1` is tx index 12, off the cdot
        /// exon (`tx 0..12`) — the genome neighborhood the poly-A walk targets.
        #[test]
        fn project_to_genomic_offexon_noncoding_n_input_declines() {
            use crate::hgvs::interval::TxInterval;
            use crate::hgvs::location::TxPos;
            use crate::hgvs::variant::TxVariant;

            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let tx = TxVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    TxInterval::point(TxPos::new(13)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let tx = attach_genomic_context_tx(tx, nc_parent());
            let err = vp
                .project_to_genomic(&HgvsVariant::Tx(tx))
                .expect_err("off-exon n. input must decline, not take the c.* poly-A walk");
            assert!(
                matches!(
                    err,
                    FerroError::TranscriptNotOverlapping { .. }
                        | FerroError::InvalidCoordinates { .. }
                ),
                "expected a clean decline for an off-exon n. input, got: {err:?}",
            );
        }

        /// #797 (poly-A fallback gate, c.-only): RNA (`r.`) analogue of the `n.`
        /// decline above. An off-exon `r.*` endpoint must not be reinterpreted as
        /// a `c.*` poly-A walk by `project_to_genomic`.
        #[test]
        fn project_to_genomic_offexon_rna_input_declines() {
            use crate::hgvs::interval::RnaInterval;
            use crate::hgvs::location::RnaPos;
            use crate::hgvs::variant::RnaVariant;

            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            // r.*4 reshapes to a CdsPos { base: 4, utr3: true } — the same shape a
            // genuine c.*4 poly-A endpoint carries — so it directly exercises the
            // `c.`-only gate: an RNA input with this shape must still decline.
            let rna = RnaVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    RnaInterval::point(RnaPos {
                        base: 4,
                        offset: None,
                        utr3: true,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let rna = {
                let mut r = rna;
                r.accession = r.accession.with_genomic_context(nc_parent());
                r
            };
            let err = vp
                .project_to_genomic(&HgvsVariant::Rna(rna))
                .expect_err("off-exon r. input must decline, not take the c.* poly-A walk");
            assert!(
                matches!(
                    err,
                    FerroError::TranscriptNotOverlapping { .. }
                        | FerroError::InvalidCoordinates { .. }
                ),
                "expected a clean decline for an off-exon r. input, got: {err:?}",
            );
        }

        /// #797 (boundary-spanning): a `c.*` interval that spans the core→poly-A
        /// boundary — one endpoint inside the stripped terminal exon (3'UTR
        /// genomic core), the other in the poly-A tail past the exon — must
        /// project through the multi-axis short-circuit, not be rejected as
        /// `TranscriptNotOverlapping`. On `NM_POLYA.1`, `c.*3` is tx 11 (genome
        /// 1011, inside exon `tx 0..12`) and `c.*4` is tx 12 (genome 1012, poly-A
        /// tail). With the over-strict `outside(start) && outside(end)` gate the
        /// single outside (poly-A) endpoint was rejected; the `any-outside` gate
        /// short-circuits correctly.
        #[test]
        fn project_variant_polya_boundary_spanning_short_circuits() {
            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::new(
                        CdsPos {
                            base: 3,
                            offset: None,
                            utr3: true,
                            special: None,
                        },
                        CdsPos {
                            base: 4,
                            offset: None,
                            utr3: true,
                            special: None,
                        },
                    ),
                    // A delins (not a plain del) so the boundary-spanning interval
                    // does not collapse into the surrounding poly-A homopolymer as a
                    // repeat-contraction during normalization — that would shift the
                    // interval and obscure the boundary-spanning shape under test.
                    NaEdit::Delins {
                        sequence: InsertedSequence::Literal("GG".parse().unwrap()),
                        deleted: None,
                        deleted_length: None,
                        substitution_reference: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let proj = vp
                .project_variant(&HgvsVariant::Cds(cds), "NM_POLYA.1")
                .expect("boundary-spanning c.*3_*4delinsGG must project (multi-axis)");
            // Genomic axis: the walked interval (g.1011 inside exon, g.1012 the
            // first poly-A walk coordinate) re-anchored under the NC parent. The
            // public path renormalizes it in the genome frame, so assert the axis
            // is present on the NC contig rather than an exact (pre-normalization)
            // coordinate — the load-bearing assertion is that it short-circuits at
            // all instead of raising TranscriptNotOverlapping.
            let g = proj
                .genomic
                .as_ref()
                .expect("boundary-spanning poly-A projection must carry a genomic axis")
                .to_string();
            // Pin the exact normalized interval, not just the accession: the start
            // (g.1011) is inside the stripped terminal exon and the end (g.1012) is
            // the first poly-A walk coordinate, and the plus-strand edit keeps the
            // literal `GG` insertion. A wrong endpoint or a non-reverse-complemented
            // edit would fail here, where `starts_with("NC_000001.11")` would not.
            assert!(
                g.contains(":g.1011_1012delinsGG"),
                "expected plus-strand boundary interval g.1011_1012delinsGG, got: {g}"
            );
            // Coding axis: the input's own c.*3_*4delinsGG form is preserved.
            let c = proj
                .coding
                .as_ref()
                .expect("boundary-spanning poly-A projection must carry a coding axis");
            assert!(
                c.to_string().contains("c.*3_*4delinsGG"),
                "expected the input c.*3_*4delinsGG coding axis preserved, got: {c}"
            );
        }

        /// Minus-strand analogue of the boundary-spanning case. On the minus
        /// `NM_MPOLYA.1`, `c.*3` maps to genome 1000 (inside the exon) and `c.*4`
        /// to genome 999 (poly-A tail, one base downstream on the minus strand),
        /// so the genomic interval spans g.999_1000.
        #[test]
        fn project_variant_minus_polya_boundary_spanning_short_circuits() {
            let (projector, provider) = make_minus_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_MPOLYA.1"),
                gene_symbol: Some("MPOLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::new(
                        CdsPos {
                            base: 3,
                            offset: None,
                            utr3: true,
                            special: None,
                        },
                        CdsPos {
                            base: 4,
                            offset: None,
                            utr3: true,
                            special: None,
                        },
                    ),
                    NaEdit::Delins {
                        sequence: InsertedSequence::Literal("GG".parse().unwrap()),
                        deleted: None,
                        deleted_length: None,
                        substitution_reference: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let proj = vp
                .project_variant(&HgvsVariant::Cds(cds), "NM_MPOLYA.1")
                .expect("minus-strand boundary-spanning c.*3_*4delinsGG must project");
            // As in the plus-strand case, assert the axis is present on the NC
            // contig rather than an exact coordinate (genome-frame renormalization
            // may shuffle it); the load-bearing check is that it short-circuits.
            let g = proj
                .genomic
                .as_ref()
                .expect("boundary-spanning poly-A projection must carry a genomic axis")
                .to_string();
            // Pin the exact normalized interval: on the minus strand `c.*3` maps to
            // the higher genome coordinate (g.1000, inside the exon) and `c.*4` to
            // the lower poly-A walk coordinate (g.999), so the genome-frame interval
            // is g.999_1000, and the inserted `GG` is reverse-complemented to `CC`.
            // Pinning the full interval+edit catches a wrong endpoint or a missing
            // reverse-complement that `starts_with("NC_000001.11")` would miss.
            assert!(
                g.contains(":g.999_1000delinsCC"),
                "expected minus-strand boundary interval g.999_1000delinsCC, got: {g}"
            );
            let c = proj
                .coding
                .as_ref()
                .expect("boundary-spanning poly-A projection must carry a coding axis");
            assert!(
                c.to_string().contains("c.*3_*4delinsGG"),
                "expected the input c.*3_*4delinsGG coding axis preserved, got: {c}"
            );
        }

        /// #797 (NG/LRG fan-out): an NG_-parented poly-A `c.*` input routed
        /// through `project_variant_all` must NOT be de-anchored to a synthetic
        /// (off-exon) `NC_` `Genome`. The poly-A walk produces a coordinate past
        /// the cdot exon span by construction; de-anchoring to it would seed the
        /// fan-out stab off the transcript and lose enumeration. The de-anchor
        /// step instead keeps the transcript-coordinate (`c.`) form for a confirmed
        /// poly-A endpoint, so the `c.` seed path anchors to the terminal exon,
        /// enumerates the transcript, and reaches the multi-axis short-circuit —
        /// framing the coding axis under the NG_ parent.
        #[test]
        fn project_variant_all_ng_parented_polya_enumerates_under_parent() {
            let (projector, mut provider) = make_polya_test_provider_and_projector();
            // Place NG_POLYA.1 onto the same NC_000001.11 the poly-A fixture uses:
            // NG base 1 == nc 1000, covering the 12-base exon core [1000,1012).
            provider.add_genomic_placement(
                "NG_POLYA.1",
                crate::reference::GenomicPlacement {
                    nc: Accession::new("NC", "000001", Some(11)),
                    parent_start: 1,
                    nc_start: 1000,
                    nc_end: 1012,
                    strand: crate::reference::Strand::Plus,
                    gaps: Vec::new(),
                },
            );
            let vp = VariantProjector::new(projector, provider);

            // NG_POLYA.1(NM_POLYA.1):c.*4del — a poly-A c.* endpoint with an NG_
            // genomic_context.
            let cds = CdsVariant {
                accession: parse_accession("NM_POLYA.1").with_genomic_context(Accession::new(
                    "NG",
                    "POLYA",
                    Some(1),
                )),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 4,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let results = vp
                .project_variant_all(&HgvsVariant::Cds(cds))
                .expect("NG-parented poly-A c.*4del must enumerate, not de-anchor off-exon");
            let proj = results
                .iter()
                .find(|p| p.transcript_id == "NM_POLYA.1")
                .expect("NM_POLYA.1 must be enumerated for the NG-parented poly-A input");
            // Coding axis preserved and framed under the NG_ parent.
            let c = proj
                .coding
                .as_ref()
                .expect("NG-parented poly-A projection must carry a coding axis")
                .to_string();
            assert!(
                c.starts_with("NG_POLYA.1(") && c.contains("c.*4del"),
                "expected NG_-framed c.*4del coding axis, got: {c}"
            );
        }

        /// #797 (fan-out): a `c.*` poly-A input routed through the
        /// `project_variant_all` public API must enumerate its
        /// terminal-exon-overlapping transcript rather than failing to seed
        /// fan-out. The seed-position extraction (`extract_contig_and_pos`)
        /// previously hard-failed on the stripped poly-A tail (`cds_to_genome`
        /// declines); it now seeds the stab query from the 3'-terminal exon anchor
        /// when `try_extend_polya_to_genome` confirms a genuine poly-A endpoint, so
        /// the per-transcript projection reaches the multi-axis short-circuit.
        #[test]
        fn project_variant_all_polya_region_enumerates_transcript() {
            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 4,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let projections = vp
                .project_variant_all(&HgvsVariant::Cds(cds))
                .expect("poly-A c.*4del must enumerate through project_variant_all");
            assert!(
                !projections.is_empty(),
                "project_variant_all must enumerate the poly-A transcript, got none"
            );
            let proj = projections
                .iter()
                .find(|p| p.transcript_id == "NM_POLYA.1")
                .expect("NM_POLYA.1 must be among the enumerated transcripts");
            let g = proj
                .genomic
                .as_ref()
                .expect("enumerated poly-A projection must carry a genomic axis");
            assert!(
                g.to_string().contains(":g.1012del"),
                "expected g.1012del genomic axis from fan-out, got: {g}"
            );
            let c = proj
                .coding
                .as_ref()
                .expect("enumerated poly-A projection must carry a coding axis");
            assert!(
                c.to_string().contains("c.*4del"),
                "expected the input c.*4del coding axis preserved, got: {c}"
            );
        }

        /// Minus-strand analogue of `make_polya_test_provider_and_projector`:
        /// the 3'-terminal exon is the one with the smallest genome_start, and
        /// the poly-A walk descends in genome from `genome_start - 1`.
        fn make_minus_polya_test_provider_and_projector() -> (Projector, MockProvider) {
            let mut cdot = CdotMapper::new();
            cdot.add_transcript(
                "NM_MPOLYA.1".to_string(),
                CdotTranscript {
                    cds_start_incomplete: false,
                    gene_name: Some("MPOLYAGENE".to_string()),
                    contig: "chr1".to_string(),
                    strand: ProvStrand::Minus,
                    // single 3'-terminal exon, genome [1000,1012), tx 0..12.
                    exons: vec![[1000, 1012, 0, 12]],
                    cds_start: Some(3),
                    cds_end: Some(9),
                    gene_id: None,
                    protein: Some("NP_MPOLYA.1".to_string()),
                    exon_cigars: Vec::new(),
                },
            );
            let projector = Projector::new(cdot);
            let mut provider = MockProvider::new();
            // 15-base transcript incl. 3-base poly-A tail (tx 12..15).
            provider.add_transcript(Transcript {
                cds_start_incomplete: false,
                id: "NM_MPOLYA.1".to_string(),
                gene_symbol: Some("MPOLYAGENE".to_string()),
                strand: TxStrand::Minus,
                sequence: Some("TTTATGCGCGTAAAA".to_string()), // 15 bases
                cds_start: Some(4),
                cds_end: Some(9),
                exons: vec![Exon::with_genomic(1, 1, 12, 1000, 1011)],
                chromosome: Some("chr1".to_string()),
                genomic_start: Some(1000),
                genomic_end: Some(1011),
                genome_build: Default::default(),
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
                protein_id: Some("NP_MPOLYA.1".to_string()),
            });
            // Same non-repeating backbone as the plus fixture, registered under
            // both `chr1` (cdot contig) and the `NC_000001.11` output accession so
            // genomic-frame renormalization can fetch bases around the minus-strand
            // walk targets (g.999 / g.998) without falling back (#797 review).
            let genomic = polya_genomic_sequence();
            provider.add_genomic_sequence("chr1", genomic.clone());
            provider.add_genomic_sequence("NC_000001.11", genomic);
            (projector, provider)
        }

        /// Minus-strand poly-A walk: c.*4 = tx 12 → genome_start(1000) - 1 = 999.
        #[test]
        fn project_to_genomic_minus_polya_region_walks_downstream() {
            let (projector, provider) = make_minus_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_MPOLYA.1"),
                gene_symbol: Some("MPOLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 4,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let out = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect("minus-strand c.*4del (poly-A region) should project");
            let s = match out {
                HgvsVariant::Genome(ref g) => g.to_string(),
                _ => panic!("expected Genome variant"),
            };
            assert!(
                s.contains(":g.999del"),
                "expected g.999del for minus-strand c.*4del, got: {s}"
            );
        }

        /// Minus-strand poly-A walk with a downstream offset: c.*4+1 = tx 13 →
        /// genome 998 (one base further downstream on the minus strand).
        #[test]
        fn project_to_genomic_minus_polya_region_with_offset_folds_linearly() {
            let (projector, provider) = make_minus_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_MPOLYA.1"),
                gene_symbol: Some("MPOLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 4,
                        offset: Some(1),
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let out = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect("minus-strand c.*4+1del should project");
            let s = match out {
                HgvsVariant::Genome(ref g) => g.to_string(),
                _ => panic!("expected Genome variant"),
            };
            assert!(
                s.contains(":g.998del"),
                "expected g.998del for minus-strand c.*4+1del, got: {s}"
            );
        }

        /// A `c.*` position at/past the TRUE transcript end (beyond the poly-A
        /// tail) declines cleanly — never walks into non-transcript genome.
        /// c.*7 = tx 15 = true_tx_length → decline.
        #[test]
        fn project_to_genomic_beyond_polya_tail_declines() {
            let (projector, provider) = make_polya_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);
            let cds = CdsVariant {
                accession: parse_accession("NM_POLYA.1"),
                gene_symbol: Some("POLYAGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos {
                        base: 7,
                        offset: None,
                        utr3: true,
                        special: None,
                    }),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let err = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect_err("c.*7del is past the transcript end; must decline");
            let msg = err.to_string();
            assert!(
                msg.contains("Cannot map tx position") || msg.contains("15"),
                "expected a clean tx-mapping decline for c.*7del, got: {msg}"
            );
        }

        #[test]
        fn project_to_genomic_5utr_negative_position() {
            let (projector, provider) = make_utr_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            // c.-1T>G on NM_UTR.1 → tx_pos = cds_start - 1 = 2 → genome 1002
            // (seq[2] = 'T' in "TTTATGCGCTAAGGG").
            let cds = CdsVariant {
                accession: parse_accession("NM_UTR.1"),
                gene_symbol: Some("UTRGENE".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(-1)),
                    NaEdit::Substitution {
                        reference: Base::T,
                        alternative: Base::G,
                    },
                ),
            };
            let cds = attach_genomic_context_cds(cds, nc_parent());
            let input = HgvsVariant::Cds(cds);

            let out = vp
                .project_to_genomic(&input)
                .expect("c.-1T>G should project");
            let g = match out {
                HgvsVariant::Genome(ref g) => g,
                _ => panic!("expected Genome variant"),
            };
            assert_eq!(g.accession.to_string(), "NC_000001.11");
            let s = g.to_string();
            assert!(
                s.contains(":g.1002T>G"),
                "expected NC_000001.11...:g.1002T>G for c.-1T>G, got: {}",
                s
            );
        }

        // -- 15: intronic offset on non-coding transcript → unsupported (#332) -

        // -- special positions (pter/qter/cen) in project_to_genomic ----------

        /// #537: a `pter` CDS marker projects to the parent reference's 5'-most
        /// genomic coordinate (`g.1`), not the old special-sentinel rejection.
        /// (PR #534 keeps the *c.-axis* refusal; this covers the g. axis.) The
        /// raw projection is `g.1del`; the normalizer's 3' rule rolls it
        /// downstream.
        #[test]
        fn project_to_genomic_special_pter_projects_to_parent_terminus() {
            let (projector, mut provider) = make_test_provider_and_projector();
            // pter/qter resolve against the parent reference's length.
            provider.add_genomic_sequence("NG_TEST.1", "A".repeat(40));
            let vp = VariantProjector::new(projector, provider);

            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1").with_genomic_context(ng_parent("TEST", 1)),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::pter()),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let input = HgvsVariant::Cds(cds);
            let g = vp
                .project_to_genomic(&input)
                .expect("pter must project to the parent's 5' terminus");
            assert_eq!(g.to_string(), "NG_TEST.1:g.1del");
        }

        /// A *mixed* numeric/`qter` range (`c.1_qter`) is out of #537 scope —
        /// the numeric endpoint still needs a transcript mapping — so it remains
        /// `UnsupportedProjection`. (A pure `c.qter` resolves to the parent
        /// terminus; that is covered by the `tests/it/issue_537_*` integration
        /// tests, which have a parent length to resolve against.)
        #[test]
        fn project_to_genomic_special_qter_returns_unsupported() {
            let (projector, provider) = make_test_provider_and_projector();
            let vp = VariantProjector::new(projector, provider);

            let cds = CdsVariant {
                accession: parse_accession("NM_TEST.1").with_genomic_context(ng_parent("TEST", 1)),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    CdsInterval::new(CdsPos::new(1), CdsPos::qter()),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let input = HgvsVariant::Cds(cds);
            let err = vp
                .project_to_genomic(&input)
                .expect_err("qter position must not project to genomic");
            assert!(
                matches!(err, FerroError::UnsupportedProjection { .. }),
                "expected UnsupportedProjection for qter position, got: {:?}",
                err
            );
        }

        /// Pins the deferred-to-#332 limitation: intronic offsets on `n.`
        /// (non-coding) inputs return `UnsupportedProjection` with a reason
        /// that references #332. If/when #332 lands and the runner is wired
        /// up, this test should start failing (XPASS) and be promoted.
        #[test]
        fn project_to_genomic_intronic_offset_on_noncoding_unsupported() {
            let (projector, provider) = make_noncoding_test_data();
            let vp = VariantProjector::new(projector, provider);

            // n.5+3del on NR_TEST.1 — non-coding transcript with intronic offset.
            let tx = TxVariant {
                accession: parse_accession("NR_TEST.1"),
                gene_symbol: Some("TESTGENE".to_string()),
                loc_edit: LocEdit::new(
                    TxInterval::point(TxPos::with_offset(5, 3)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let tx = attach_genomic_context_tx(tx, ng_parent("NRTEST", 1));
            let input = HgvsVariant::Tx(tx);

            let err = vp
                .project_to_genomic(&input)
                .expect_err("intronic n. should be unsupported pending #332");
            match err {
                FerroError::UnsupportedProjection { reason } => {
                    assert!(
                        reason.contains("#332"),
                        "expected reason to reference #332, got: {}",
                        reason
                    );
                }
                other => panic!("expected UnsupportedProjection, got: {:?}", other),
            }
        }
    }

    // -------------------------------------------------------------------------
    // Multi-build cdot build-hint propagation (closes #389 item 2)
    //
    // Both `project_to_genomic` (c./n./r. → g.) and `project_single_inner`
    // (g. → c./n./r.) MUST consult the genome build implied by the
    // input's NG/NC parent (resp. the g. variant's NC_* accession) when
    // looking up the transcript and converting coordinates. Pre-#389
    // those sites used `cdot.get_transcript` / `transcript_genome_span` /
    // `cds_to_genome` / `genome_to_cds` directly, which always returned
    // the primary build's view — silently mis-projecting GRCh37 inputs
    // against a GRCh38-primary cdot (and vice versa).
    // -------------------------------------------------------------------------
    mod multi_build_projection_tests {
        use super::*;
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::{CdsInterval, GenomeInterval};
        use crate::hgvs::location::{CdsPos, GenomePos};
        use crate::hgvs::variant::{Accession, CdsVariant, GenomeVariant, HgvsVariant, LocEdit};

        /// Minimal multi-build cdot fixture: one coding transcript whose
        /// GRCh37 view sits at genome [10000, 10010) on NC_000001.10 and
        /// whose GRCh38 view sits at genome [20000, 20010) on
        /// NC_000001.11. Different genomic coords across builds is what
        /// lets us tell which view the projector consulted.
        ///
        /// `start_codon = 0`, `stop_codon = 10` ⇒ the whole exon is CDS
        /// (no UTRs), so c.1..c.10 maps to tx_pos 0..9. The fixture is
        /// coding so `project_single_inner`'s `genome_to_cds_on_build`
        /// call lands on the CDS branch — non-coding would hit a separate
        /// "Cannot convert tx position to CDS" error unrelated to #389.
        fn multi_build_cdot_json() -> &'static str {
            r#"
            {
                "transcripts": {
                    "NM_MB_TEST.1": {
                        "gene_name": "MBTEST",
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
            "#
        }

        /// Build a `VariantProjector` whose cdot mapper has the two-build
        /// fixture above. `primary` selects which build the primary
        /// transcripts table is populated from (the other build lives in
        /// `alt_build_transcripts`). The `MockProvider` carries
        /// NM_MB_TEST.1 so that downstream protein prediction inside
        /// `project_single_inner` can fetch the transcript without
        /// hitting `ReferenceNotFound`.
        fn make_multi_build_projector(primary: &str) -> VariantProjector<MockProvider> {
            use crate::reference::transcript::{
                Exon, GenomeBuild as RefGenomeBuild, ManeStatus, Strand as TxStrand,
                Transcript as RefTranscript,
            };
            use std::sync::OnceLock;

            let cdot =
                CdotMapper::from_reader_with_build(multi_build_cdot_json().as_bytes(), primary)
                    .expect("multi-build cdot JSON should parse");
            let projector = Projector::new(cdot);
            let mut provider = MockProvider::new();
            provider.add_transcript(RefTranscript {
                cds_start_incomplete: false,
                id: "NM_MB_TEST.1".to_string(),
                gene_symbol: Some("MBTEST".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("ATGCGCTAATC".to_string()),
                cds_start: Some(1),
                cds_end: Some(10),
                exons: vec![Exon::new(1, 1, 10)],
                chromosome: Some("NC_000001.11".to_string()),
                genomic_start: Some(20000),
                genomic_end: Some(20009),
                genome_build: RefGenomeBuild::GRCh38,
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            });
            VariantProjector::new(projector, provider)
        }

        fn nc_chr1(version: u32) -> Accession {
            Accession::new("NC", "000001", Some(version))
        }

        fn ng_parent(num: &str, version: u32) -> Accession {
            Accession::new("NG", num, Some(version))
        }

        /// Smoke test the JSON parses into a usable multi-build mapper —
        /// keeps the later test failures readable if the JSON ever drifts.
        #[test]
        fn fixture_loads_both_builds() {
            let cdot =
                CdotMapper::from_reader_with_build(multi_build_cdot_json().as_bytes(), "GRCh38")
                    .expect("multi-build JSON must parse");
            assert_eq!(cdot.primary_build(), Some("GRCh38"));
            assert_eq!(cdot.transcript_count(), 1);
            let tx38 = cdot
                .get_transcript_on_build("NM_MB_TEST.1", "GRCh38")
                .expect("GRCh38 view must be populated in primary transcripts");
            assert_eq!(tx38.contig, "NC_000001.11");
            // #742: genome bounds load in the HGVS 1-based convention (+1 vs the
            // raw cdot 0-based alt_start/alt_end).
            assert_eq!(tx38.exons, vec![[20001, 20011, 0, 10]]);
            assert_eq!(tx38.cds_start, Some(0));
            assert_eq!(tx38.cds_end, Some(10));
            let tx37 = cdot
                .get_transcript_on_build("NM_MB_TEST.1", "GRCh37")
                .expect("GRCh37 view must be populated in alt_build_transcripts");
            assert_eq!(tx37.contig, "NC_000001.10");
            assert_eq!(tx37.exons, vec![[10001, 10011, 0, 10]]);
        }

        /// c.5A>T against NC_000001.10(NM_MB_TEST.1) → expect GRCh37
        /// coordinates (g.10005; cdot's internal exon[0] is HGVS-numeric,
        /// so c.1 sits at g.10001 and c.5 at g.10005). Pre-fix, this
        /// would have used the primary (GRCh38) view and produced
        /// ~g.20005, despite the parent's GRCh37 version.
        #[test]
        fn project_to_genomic_uses_grch37_view_for_nc_v10_parent() {
            let vp = make_multi_build_projector("GRCh38");
            let cds = CdsVariant {
                accession: parse_accession("NM_MB_TEST.1").with_genomic_context(nc_chr1(10)),
                gene_symbol: Some("MBTEST".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(5)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let out = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect("GRCh37 parent should project against GRCh37 exon table");
            match out {
                HgvsVariant::Genome(g) => {
                    let s = g.to_string();
                    assert!(
                        s.contains(":g.10005A>T"),
                        "expected GRCh37 coord g.10005A>T, got: {}",
                        s
                    );
                }
                other => panic!("expected Genome, got: {:?}", other),
            }
        }

        /// c.5A>T against NC_000001.11(NM_MB_TEST.1) → expect GRCh38
        /// coordinates (g.20005). Sibling to the GRCh37 case; together
        /// they prove the parent's build version is what drives the
        /// cdot view selection.
        #[test]
        fn project_to_genomic_uses_grch38_view_for_nc_v11_parent() {
            let vp = make_multi_build_projector("GRCh38");
            let cds = CdsVariant {
                accession: parse_accession("NM_MB_TEST.1").with_genomic_context(nc_chr1(11)),
                gene_symbol: Some("MBTEST".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(5)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let out = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect("GRCh38 parent should project against GRCh38 exon table");
            match out {
                HgvsVariant::Genome(g) => {
                    let s = g.to_string();
                    assert!(
                        s.contains(":g.20005A>T"),
                        "expected GRCh38 coord g.20005A>T, got: {}",
                        s
                    );
                }
                other => panic!("expected Genome, got: {:?}", other),
            }
        }

        /// g. → c.: NC_000001.10:g.10005A>T projected onto NM_MB_TEST.1
        /// → expect c.5A>T. Pre-fix, `project_single_inner` used the
        /// primary (GRCh38) `transcript_genome_span` of [20000, 20010),
        /// so position 10005 fell outside and the call returned
        /// `TranscriptNotOverlapping`. Post-fix the GRCh37 span
        /// [10000, 10010) is consulted and the projection succeeds.
        #[test]
        fn project_normalized_uses_grch37_view_for_nc_v10_input() {
            let vp = make_multi_build_projector("GRCh38");
            let g = GenomeVariant {
                accession: nc_chr1(10),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(10005)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let projection = vp
                .project_normalized(&HgvsVariant::Genome(g), "NM_MB_TEST.1")
                .expect("GRCh37 g. input must project via the alt-build cdot view");
            let coding = projection
                .coding
                .as_ref()
                .expect("coding (c.) form of the projection must be present");
            let s = coding.to_string();
            assert!(
                s.contains(":c.5A>T"),
                "expected c.5A>T for NC_000001.10 g. input, got: {}",
                s
            );
        }

        /// NG_* parents are build-agnostic per the HGVS spec — the chromosome
        /// (`NC_`) pivot falls back to the primary cdot view rather than forcing
        /// an alt-build lookup. With primary=GRCh38 the c.5 position must come
        /// back at the GRCh38 exon's position (g.20005) regardless of any GRCh37
        /// alt-build data.
        ///
        /// This is asserted on the `project_to_genomic_nc` pivot, which is where
        /// the build fallback lives. The public `project_to_genomic` re-anchors
        /// its output and now *declines* an NG_/LRG_ parent with no known
        /// placement rather than stamping a chromosome coordinate under the NG_
        /// accession (#655 — see `project_to_genomic_ng_parent_without_placement_declines`).
        #[test]
        fn project_to_genomic_with_ng_parent_uses_primary_build() {
            let vp = make_multi_build_projector("GRCh38");
            let cds = CdsVariant {
                accession: parse_accession("NM_MB_TEST.1")
                    .with_genomic_context(ng_parent("MBTEST", 1)),
                gene_symbol: Some("MBTEST".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(5)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let out = vp
                .project_to_genomic_nc(&HgvsVariant::Cds(cds))
                .expect("NG-parented variant should pivot via the primary cdot view");
            match out {
                HgvsVariant::Genome(g) => {
                    let s = g.to_string();
                    assert!(
                        s.starts_with("NG_MBTEST.1"),
                        "expected pivot to inherit NG_ parent accession, got: {}",
                        s
                    );
                    assert!(
                        s.contains(":g.20005A>T"),
                        "NG (build-agnostic) parent must use primary (GRCh38) coords, got: {}",
                        s
                    );
                }
                other => panic!("expected Genome, got: {:?}", other),
            }
        }

        /// `transcript_cache` and `ref_protein_cache` must partition by
        /// genome-build identity, not collapse to a single key per
        /// `transcript_id` (#389 follow-up).
        ///
        /// Pre-fix: the `coding` variant built inside `project_single_inner`
        /// dropped the genomic accession (`parse_accession(transcript_id)`
        /// carries no `genomic_context`), so `parent_key_for(&coding)`
        /// returned `None` for both `NC_*.10` and `NC_*.11` inputs. The
        /// two builds therefore shared cache entries — a GRCh38-built
        /// `Transcript` / `RefProteinBundle` could be served for a GRCh37
        /// projection and vice versa.
        ///
        /// Post-fix: the parallel `cache_variant` stamps the projected g.
        /// accession (`NC_*.10` vs `NC_*.11`) as `genomic_context`, so
        /// `parent_key_for(&cache_variant)` produces distinct keys for
        /// the two builds and the caches keep them apart. The test
        /// projects an indel (deletion) on each build so both branches
        /// of the protein-prediction dispatch
        /// (`cached_get_transcript_for_variant` + `cached_ref_translation`)
        /// execute.
        #[test]
        fn caches_partition_by_genome_build_for_nc_inputs() {
            use crate::reference::transcript::{Exon, GenomeBuild as RefGenomeBuild};

            let mut vp = make_multi_build_projector("GRCh38");
            // Both builds must translate; a known wrong-build fallback creates no bundle.
            for (build, reference_build, sequence) in [
                ("GRCh37", RefGenomeBuild::GRCh37, "ATGCCCTAATC"),
                ("GRCh38", RefGenomeBuild::GRCh38, "ATGCGCTAATC"),
            ] {
                let metadata = vp
                    .projector
                    .mapper()
                    .cdot()
                    .get_transcript_on_build("NM_MB_TEST.1", build)
                    .unwrap();
                assert_eq!(metadata.exons.len(), 1);
                let exon = metadata.exons[0];
                let chromosome = metadata.contig.to_string();
                let mut transcript = (*vp.provider.get_transcript("NM_MB_TEST.1").unwrap()).clone();
                transcript.sequence = Some(sequence.to_string());
                transcript.genome_build = reference_build;
                transcript.chromosome = Some(chromosome.clone());
                transcript.genomic_start = Some(exon[0]);
                transcript.genomic_end = Some(exon[1] - 1);
                transcript.exons = vec![Exon::with_genomic(
                    1,
                    exon[2] + 1,
                    exon[3],
                    exon[0],
                    exon[1] - 1,
                )];
                vp.provider.add_transcript_on_build(build, transcript);
                // This fixture's custom name is not a RefSeq compound selector.
                let mut accession = Accession::new("NM", "MB_TEST", Some(1));
                let parent = nc_chr1(if build == "GRCh37" { 10 } else { 11 });
                assert_eq!(parent.full(), chromosome);
                accession.genomic_context = Some(Box::new(parent));
                let selected = vp
                    .provider
                    .get_transcript_for_accession(&accession)
                    .unwrap();
                assert_eq!(selected.genome_build, reference_build);
                assert_eq!(selected.sequence.as_deref(), Some(sequence));
            }

            // c.5del on GRCh37 (g.10005del on NC_000001.10).
            let g37 = GenomeVariant {
                accession: nc_chr1(10),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(10005)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let result37 = vp
                .project_normalized(&HgvsVariant::Genome(g37), "NM_MB_TEST.1")
                .expect("GRCh37 deletion projection must succeed");
            assert!(result37.protein.is_some(), "{result37:?}");

            // c.5del on GRCh38 (g.20005del on NC_000001.11).
            let g38 = GenomeVariant {
                accession: nc_chr1(11),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(20005)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            };
            let result38 = vp
                .project_normalized(&HgvsVariant::Genome(g38), "NM_MB_TEST.1")
                .expect("GRCh38 deletion projection must succeed");
            assert!(result38.protein.is_some(), "{result38:?}");

            let tx_keys: std::collections::HashSet<_> = vp
                .transcript_cache
                .read()
                .expect("transcript cache poisoned")
                .keys()
                .cloned()
                .collect();
            assert_eq!(
                tx_keys.len(),
                2,
                "transcript_cache must keep GRCh37 and GRCh38 entries separate, \
                 got keys: {:?}",
                tx_keys
            );
            assert!(
                tx_keys.contains(&("NM_MB_TEST.1".to_string(), Some("NC_000001.10".to_string()))),
                "expected an NC_000001.10 key, got: {:?}",
                tx_keys
            );
            assert!(
                tx_keys.contains(&("NM_MB_TEST.1".to_string(), Some("NC_000001.11".to_string()))),
                "expected an NC_000001.11 key, got: {:?}",
                tx_keys
            );

            let rp_keys: std::collections::HashSet<_> = vp
                .ref_protein_cache
                .read()
                .expect("ref-protein cache poisoned")
                .keys()
                .cloned()
                .collect();
            assert_eq!(
                rp_keys.len(),
                2,
                "ref_protein_cache must keep GRCh37 and GRCh38 entries separate, \
                 got keys: {:?}",
                rp_keys
            );
            for (chromosome, build, sequence, cds) in [
                (
                    "NC_000001.10",
                    RefGenomeBuild::GRCh37,
                    "ATGCCCTAATC",
                    "ATGCCCTAAT",
                ),
                (
                    "NC_000001.11",
                    RefGenomeBuild::GRCh38,
                    "ATGCGCTAATC",
                    "ATGCGCTAAT",
                ),
            ] {
                let key = ("NM_MB_TEST.1".to_string(), Some(chromosome.to_string()));
                assert!(rp_keys.contains(&key), "{rp_keys:?}");
                let transcripts = vp.transcript_cache.read().unwrap();
                let transcript = transcripts.get(&key).unwrap();
                assert_eq!(transcript.genome_build, build);
                assert_eq!(transcript.sequence.as_deref(), Some(sequence));
                let translations = vp.ref_protein_cache.read().unwrap();
                assert_eq!(translations.get(&key).unwrap().ref_cds.as_str(), cds);
            }
        }

        /// Same as above but for NC_000001.11 (GRCh38, the primary build).
        /// Confirms the primary-build path still works alongside the new
        /// alt-build dispatch.
        #[test]
        fn project_normalized_uses_grch38_view_for_nc_v11_input() {
            let vp = make_multi_build_projector("GRCh38");
            let g = GenomeVariant {
                accession: nc_chr1(11),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(20005)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let projection = vp
                .project_normalized(&HgvsVariant::Genome(g), "NM_MB_TEST.1")
                .expect("GRCh38 g. input must project via the primary cdot view");
            let coding = projection
                .coding
                .as_ref()
                .expect("coding (c.) form of the projection must be present");
            let s = coding.to_string();
            assert!(
                s.contains(":c.5A>T"),
                "expected c.5A>T for NC_000001.11 g. input, got: {}",
                s
            );
        }

        /// End-to-end: `project_variant_all` on a GRCh37 genome input must
        /// DISCOVER the overlapping transcript (no transcript id supplied) and
        /// project it. This is the corpus's actual path: the input is a bare
        /// `NC_*.10:g.…` HGVSg string and the projector must route overlap
        /// discovery to the GRCh37 (secondary) build via the contig, then
        /// build-route the downstream genome→cds projection to the GRCh37 exon
        /// table. Pre-fix, overlap discovery only indexed the primary (GRCh38)
        /// build, so `project_variant_all` returned an empty `Vec` ("got []").
        #[test]
        fn project_variant_all_discovers_grch37_transcript_by_overlap() {
            let vp = make_multi_build_projector("GRCh38");
            // NC_000001.10 is GRCh37; the transcript id is NOT supplied — it
            // must be discovered by overlap.
            let g = GenomeVariant {
                accession: nc_chr1(10),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(10005)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let projections = vp
                .project_variant_all(&HgvsVariant::Genome(g))
                .expect("project_variant_all must succeed for a GRCh37 g. input");

            assert!(
                !projections.is_empty(),
                "project_variant_all must discover the overlapping GRCh37 transcript \
                 (pre-fix this returned [])"
            );
            let proj = projections
                .iter()
                .find(|p| p.transcript_id == "NM_MB_TEST.1")
                .expect("NM_MB_TEST.1 must be among the discovered transcripts");
            let coding = proj
                .coding
                .as_ref()
                .expect("coding (c.) form must be present on the discovered projection");
            let s = coding.to_string();
            assert!(
                s.contains(":c.5A>T"),
                "expected c.5A>T from the GRCh37-discovered projection, got: {}",
                s
            );
        }

        /// Sibling to the above on the primary (GRCh38) build: overlap
        /// discovery on NC_000001.11 must keep working through the same path.
        #[test]
        fn project_variant_all_discovers_grch38_transcript_by_overlap() {
            let vp = make_multi_build_projector("GRCh38");
            let g = GenomeVariant {
                accession: nc_chr1(11),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(20005)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let projections = vp
                .project_variant_all(&HgvsVariant::Genome(g))
                .expect("project_variant_all must succeed for a GRCh38 g. input");
            let proj = projections
                .iter()
                .find(|p| p.transcript_id == "NM_MB_TEST.1")
                .expect("NM_MB_TEST.1 must be discovered on the primary build too");
            let s = proj
                .coding
                .as_ref()
                .expect("coding form present")
                .to_string();
            assert!(
                s.contains(":c.5A>T"),
                "expected c.5A>T from the GRCh38-discovered projection, got: {}",
                s
            );
        }

        // ---------------------------------------------------------------------
        // Predicted-RNA allele build-scoping (#843)
        //
        // The predicted `r.` allele in `project_allele_inner` fetches the
        // transcript for `predict_rna` via the input. For a bare `g.` allele the
        // member `NC_*` accession is build-bearing but carries no
        // `genomic_context`, so before #843 the fetch resolved the primary-build
        // transcript regardless of build — and `predict_rna`'s deletion 3'-shift
        // (which walks the transcript *sequence*) then ran against the wrong
        // build's bases, emitting a wrong-build `r.`. These tests model a
        // transcript whose GRCh37 vs GRCh38 bases differ at a deletion-shift
        // boundary (the real divergence a genome-reconstructed transcript shows;
        // FASTA-backed transcripts serve build-identical bases) and assert the
        // allele `r.` is now build-correct.
        // ---------------------------------------------------------------------

        /// A 30 nt single-exon coding fixture whose GRCh37 and GRCh38 transcript
        /// *bases* differ only in the length of a poly-A run starting at c.5:
        /// GRCh37 runs `A` over c.5..7 (blocked by `C` at c.8); GRCh38 runs `A`
        /// over c.5..9 (blocked by `C` at c.10). A `c.5del` (deleting an `A`)
        /// therefore 3'-shifts to `r.(7del)` on GRCh37 but `r.(9del)` on GRCh38
        /// — a clean, build-dependent predicted-RNA output. The genome contigs
        /// differ per build (`NC_000001.10` [10000,10030) GRCh37 /
        /// `NC_000001.11` [20000,20030) GRCh38), so a `g.` input's build is
        /// inferred from its `NC_*` version.
        fn make_rna_divergence_projector() -> VariantProjector<MockProvider> {
            make_rna_divergence_projector_inner("NM_RNA_DIV.1", true)
        }

        /// Variant of [`make_rna_divergence_projector`] that omits the GRCh37
        /// build-keyed transcript record, leaving only the GRCh38 build-keyed
        /// record plus the build-agnostic primary. A GRCh37 `g.` input therefore
        /// *misses* the build-keyed lookup (the mock surfaces `ReferenceNotFound`
        /// for the partial setup), modeling a transcript whose sequence is present
        /// only in the primary build's data.
        fn make_rna_divergence_projector_grch38_keyed_only() -> VariantProjector<MockProvider> {
            make_rna_divergence_projector_inner("NM_RNA_DIV.1", false)
        }

        fn make_rna_divergence_projector_inner(
            tx_id: &str,
            register_grch37_keyed: bool,
        ) -> VariantProjector<MockProvider> {
            use crate::reference::transcript::{
                Exon, GenomeBuild as RefGenomeBuild, ManeStatus, Strand as TxStrand,
                Transcript as RefTranscript,
            };
            use std::sync::OnceLock;

            let cdot_json = r#"
            {
                "transcripts": {
                    "TX_ID": {
                        "gene_name": "RNADIV",
                        "genome_builds": {
                            "GRCh37": {
                                "contig": "NC_000001.10",
                                "strand": "+",
                                "exons": [[10000, 10030, 1, 0, 30, "M30"]]
                            },
                            "GRCh38": {
                                "contig": "NC_000001.11",
                                "strand": "+",
                                "exons": [[20000, 20030, 1, 0, 30, "M30"]]
                            }
                        },
                        "start_codon": 0,
                        "stop_codon": 30
                    }
                }
            }
            "#
            .replace("TX_ID", tx_id);
            // c.:  1 2 3 4 5 6 7 8 9 ...                      (1-based)
            // 37:  G G C G A A A C T ...   poly-A c.5..7, C at c.8
            // 38:  G G C G A A A A A C ... poly-A c.5..9, C at c.10
            // The deletion projects to c.5 (a poly-A base on BOTH builds), so the
            // g.→c. step is build-identical; only the run length downstream — and
            // thus the predicted `r.` 3'-shift target — differs: GRCh37 shifts to
            // c.7 (`r.(7del)`), GRCh38 to c.9 (`r.(9del)`).
            let seq37 = "GGCGAAACTTTTTTTTTTTTTTTTTTTTTT"; // len 30
            let seq38full = "GGCGAAAAACTTTTTTTTTTTTTTTTTTTTTT"; // len 32 -> trim to 30
            let seq38 = &seq38full[..30];
            assert_eq!(seq37.len(), 30, "seq37 must be 30 nt");
            assert_eq!(seq38.len(), 30, "seq38 must be 30 nt");

            let cdot = CdotMapper::from_reader_with_build(cdot_json.as_bytes(), "GRCh38")
                .expect("rna-divergence cdot JSON should parse");
            let projector = Projector::new(cdot);
            let mut provider = MockProvider::new();
            let mk = |build: RefGenomeBuild, seq: &str, chrom: &str, gstart: u64| RefTranscript {
                cds_start_incomplete: false,
                id: tx_id.to_string(),
                gene_symbol: Some("RNADIV".to_string()),
                strand: TxStrand::Plus,
                sequence: Some(seq.to_string()),
                cds_start: Some(1),
                cds_end: Some(30),
                exons: vec![Exon::new(1, 1, 30)],
                chromosome: Some(chrom.to_string()),
                genomic_start: Some(gstart),
                genomic_end: Some(gstart + 29),
                genome_build: build,
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            };
            // Build-keyed transcripts (the #843 divergence vector). The GRCh37
            // record is optional so a partial setup (GRCh38-keyed + primary only)
            // can model a build-keyed miss for a GRCh37 input.
            if register_grch37_keyed {
                provider.add_transcript_on_build(
                    "GRCh37",
                    mk(RefGenomeBuild::GRCh37, seq37, "NC_000001.10", 10000),
                );
            }
            provider.add_transcript_on_build(
                "GRCh38",
                mk(RefGenomeBuild::GRCh38, seq38, "NC_000001.11", 20000),
            );
            // Build-agnostic fallback = the primary (GRCh38) bases, matching how a
            // real provider serves the primary transcript when no build is keyed.
            // This is exactly what the pre-#843 build-agnostic fetch returned for
            // BOTH builds, so a GRCh37 input wrongly read the GRCh38 run length.
            provider.add_transcript(mk(RefGenomeBuild::GRCh38, seq38, "NC_000001.11", 20000));
            VariantProjector::new(projector, provider)
        }

        /// Build a single-deletion `g.` allele at `g.<pos>del` on `NC_000001.<ver>`.
        fn g_del_allele(version: u32, pos: u64) -> HgvsVariant {
            let member = HgvsVariant::Genome(GenomeVariant {
                accession: nc_chr1(version),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(pos)),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            });
            HgvsVariant::Allele(AlleleVariant::new(vec![member], AllelePhase::Cis))
        }

        /// The allele predicted `r.` must read the *input's build* transcript, so
        /// a `g.` allele on GRCh37 (`NC_000001.10`) and one on GRCh38
        /// (`NC_000001.11`) — same `c.6del` after projection — yield
        /// build-distinct 3'-shifted `r.` outputs. Pre-#843 both read the primary
        /// (GRCh38) transcript, so the GRCh37 allele emitted the GRCh38 shift
        /// (`r.(10del)`): a wrong-build `r.`. Post-fix the GRCh37 allele emits its
        /// own `r.(8del)`.
        #[test]
        fn allele_predicted_rna_is_build_scoped() {
            let vp = make_rna_divergence_projector();

            // g.10005del on NC_000001.10 (GRCh37) -> c.5del.
            let g37 = g_del_allele(10, 10005);
            let r37 = vp
                .project_normalized(&g37, "NM_RNA_DIV.1")
                .expect("GRCh37 g. allele must project")
                .rna
                .expect("GRCh37 allele must predict an r.")
                .to_string();

            // g.20005del on NC_000001.11 (GRCh38) -> c.6del.
            let g38 = g_del_allele(11, 20005);
            let r38 = vp
                .project_normalized(&g38, "NM_RNA_DIV.1")
                .expect("GRCh38 g. allele must project")
                .rna
                .expect("GRCh38 allele must predict an r.")
                .to_string();

            // The two builds 3'-shift the deletion to different positions because
            // their poly-A run lengths differ. Pre-fix r37 == r38 (both GRCh38).
            // Assert the FULL rendered string (exact, not a `contains` substring
            // match that would also accept e.g. `17del`/`19del`).
            assert_eq!(
                r37, "NM_RNA_DIV.1:r.7del",
                "GRCh37 allele r. must 3'-shift to its own run end (r.7del)"
            );
            assert_eq!(
                r38, "NM_RNA_DIV.1:r.9del",
                "GRCh38 allele r. must 3'-shift to its own run end (r.9del)"
            );
            assert_ne!(
                r37, r38,
                "GRCh37 and GRCh38 alleles must predict build-distinct r.; \
                 equal output means predict_rna read the same (wrong-build) transcript"
            );
        }

        /// The allele predicted-`r.` transcript fetch must partition the
        /// transcript cache by build (mirrors
        /// `caches_partition_by_genome_build_for_nc_inputs` for the single path).
        /// Pre-#843 the bare `g.` allele fetched under `(id, None)` for both
        /// builds (one colliding key); post-fix each build stamps its `NC_*`
        /// accession, yielding two build-distinct keys.
        #[test]
        fn allele_predicted_rna_does_not_pollute_cache_with_parentless_key() {
            // The build-distinct keys `(id, Some(NC_*.10))` / `(id, Some(NC_*.11))`
            // are inserted by each member's genome-pivot projection regardless of
            // the #843 bug, so their presence is NOT a fix signal. The bug's
            // fingerprint is the PARENTLESS `(id, None)` key the buggy allele-site
            // fetch (keyed on the unparented `g.` allele) inserted in ADDITION:
            // post-fix `predict_rna_transcript` stamps the build-bearing accession
            // first, so no `(id, None)` entry is ever created for the allele path.
            let vp = make_rna_divergence_projector();
            vp.project_normalized(&g_del_allele(10, 10005), "NM_RNA_DIV.1")
                .expect("GRCh37 allele projection");
            vp.project_normalized(&g_del_allele(11, 20005), "NM_RNA_DIV.1")
                .expect("GRCh38 allele projection");

            let tx_keys: std::collections::HashSet<_> = vp
                .transcript_cache
                .read()
                .expect("transcript cache poisoned")
                .keys()
                .cloned()
                .collect();
            // Sanity: the build-scoped entries exist (from the member pivots).
            assert!(
                tx_keys.contains(&("NM_RNA_DIV.1".to_string(), Some("NC_000001.10".to_string())))
                    && tx_keys
                        .contains(&("NM_RNA_DIV.1".to_string(), Some("NC_000001.11".to_string()))),
                "build-scoped member-pivot keys must be present, got: {tx_keys:?}"
            );
            // The actual fix signal: no parentless entry for the allele transcript.
            assert!(
                !tx_keys.contains(&("NM_RNA_DIV.1".to_string(), None)),
                "predict_rna must not fetch the allele transcript build-agnostically;                  a parentless (id, None) key means it read the primary build, got: {tx_keys:?}"
            );
        }

        /// A build-keyed miss under a stamped build context must NOT fall back to
        /// the build-agnostic primary transcript (#843 / CodeRabbit). With only
        /// the GRCh38 transcript build-keyed (plus the primary), a GRCh37 `g.`
        /// allele's build-stamped fetch misses; `predict_rna_transcript` must
        /// surface that miss instead of silently re-serving the GRCh38 primary —
        /// which would emit the wrong-build `r.9del`. The c./g. forms stay
        /// build-identical (they read cdot, not transcript bases), so the
        /// projection still succeeds; only the predicted `r.` is withheld.
        /// Pre-fix the `ReferenceNotFound` fallback masked the miss (rna = r.9del).
        #[test]
        fn allele_predicted_rna_does_not_fall_back_to_primary_on_build_miss() {
            let vp = make_rna_divergence_projector_grch38_keyed_only();
            let g37 = g_del_allele(10, 10005);
            let proj = vp
                .project_normalized(&g37, "NM_RNA_DIV.1")
                .expect("GRCh37 g. allele must still project (c./g. are build-identical)");
            // The coding form is build-identical, so it must be present — this
            // confirms the projection reached the predicted-`r.` step rather than
            // bailing earlier (which would make `rna.is_none()` vacuous).
            assert!(
                proj.coding.is_some(),
                "the build-identical c. form must project even with the GRCh37 \
                 transcript absent"
            );
            assert!(
                proj.rna.is_none(),
                "a build-keyed miss must not fall back to the primary transcript; \
                 a predicted r. here ({:?}) means the wrong-build (GRCh38) bases \
                 were served",
                proj.rna.as_ref().map(|r| r.to_string())
            );
        }

        /// The build-match guard must decline *only* on a wrong build, never
        /// over-decline the matching one. On the same partial fixture (GRCh38
        /// build-keyed + primary), a GRCh38 `g.` allele resolves its own
        /// build-keyed transcript, so the guard passes and the predicted `r.` is
        /// emitted as usual. This locks the guard's precision: a future "just
        /// suppress the fallback" regression that broke the build-identical axes
        /// (or dropped the matching-build `r.`) would fail here.
        #[test]
        fn grch38_predicted_rna_survives_build_guard_on_partial_fixture() {
            let vp = make_rna_divergence_projector_grch38_keyed_only();
            let g38 = g_del_allele(11, 20005);
            let r38 = vp
                .project_normalized(&g38, "NM_RNA_DIV.1")
                .expect("GRCh38 g. allele must project")
                .rna
                .expect("GRCh38 allele must still predict an r. (build-keyed record present)")
                .to_string();
            assert_eq!(
                r38, "NM_RNA_DIV.1:r.9del",
                "GRCh38 allele must 3'-shift to its own run end (r.9del); the build guard \
                 must not decline a matching-build transcript"
            );
        }

        /// The re-derived `n.` axis must normalize against the *input's build*
        /// transcript, the same requirement #843 placed on the predicted `r.`.
        /// The `n.` form is reframed from the build-scoped transcript onto the
        /// bare accession, so normalizing it looked the transcript up as
        /// `(id, None)` — the primary (GRCh38) record — and a GRCh37 deletion
        /// 3'-shifted along the GRCh38 run to `n.9del`. Pinning only the record
        /// is not enough: the partition and render steps read bases by
        /// accession, and against the GRCh38 bases they produced `n.30del`.
        ///
        /// Uses a parseable accession: the `n.` re-derivation only normalizes a
        /// form that reads back (`noncoding_axis_with_reason`), and the fixture's
        /// default `NM_RNA_DIV.1` does not parse.
        #[test]
        fn noncoding_axis_normalizes_on_the_input_build() {
            const TX: &str = "NM_908430.1";
            let vp = make_rna_divergence_projector_inner(TX, true);
            let g_del = |version: u32, pos: u64| {
                HgvsVariant::Genome(GenomeVariant {
                    accession: nc_chr1(version),
                    gene_symbol: None,
                    loc_edit: LocEdit::new(
                        GenomeInterval::point(GenomePos::new(pos)),
                        NaEdit::Deletion {
                            sequence: None,
                            length: None,
                        },
                    ),
                })
            };
            let noncoding = |v: &HgvsVariant| {
                vp.project_normalized(v, TX)
                    .expect("g. deletion must project")
                    .noncoding
                    .expect("a coding transcript must carry an n. axis")
                    .to_string()
            };

            assert_eq!(
                noncoding(&g_del(10, 10005)),
                "NC_000001.10(NM_908430.1):n.7del",
                "GRCh37 n. must 3'-shift to its own run end; n.9del means the \
                 normalizer read the GRCh38 primary transcript"
            );
            assert_eq!(
                noncoding(&g_del(11, 20005)),
                "NC_000001.11(NM_908430.1):n.9del",
                "GRCh38 n. must 3'-shift to its own run end"
            );
        }

        /// With only the GRCh38 transcript build-keyed (plus the primary), a
        /// GRCh37 deletion's build-scoped lookup misses and
        /// `cached_get_transcript_for_variant` falls back to the primary GRCh38
        /// record. Normalizing the `n.` axis against that record would shift a
        /// GRCh37 deletion along GRCh38 bases, so the axis is withheld, as
        /// `allele_predicted_rna_does_not_fall_back_to_primary_on_build_miss`
        /// withholds the predicted `r.`. The `c.` form does not read transcript
        /// bases and still projects; the matching GRCh38 input keeps its `n.`.
        #[test]
        fn noncoding_axis_is_withheld_on_a_wrong_build_fallback() {
            const TX: &str = "NM_908430.1";
            let vp = make_rna_divergence_projector_inner(TX, false);
            let g_del = |version: u32, pos: u64| {
                HgvsVariant::Genome(GenomeVariant {
                    accession: nc_chr1(version),
                    gene_symbol: None,
                    loc_edit: LocEdit::new(
                        GenomeInterval::point(GenomePos::new(pos)),
                        NaEdit::Deletion {
                            sequence: None,
                            length: None,
                        },
                    ),
                })
            };

            let p37 = vp
                .project_normalized(&g_del(10, 10005), TX)
                .expect("GRCh37 g. deletion must still project");
            assert!(
                p37.coding.is_some(),
                "the c. form reads no transcript bases and must still project"
            );
            assert!(
                p37.noncoding.is_none(),
                "a GRCh37 n. normalized against the GRCh38 fallback record must be \
                 withheld, got {:?}",
                p37.noncoding.as_ref().map(|n| n.to_string())
            );

            let p38 = vp
                .project_normalized(&g_del(11, 20005), TX)
                .expect("GRCh38 g. deletion must project");
            assert_eq!(
                p38.noncoding
                    .expect("the matching-build record must keep its n. axis")
                    .to_string(),
                "NC_000001.11(NM_908430.1):n.9del"
            );
        }

        /// A pinned record that carries no bases must not let a sequence read
        /// fall through to the wrapped provider: that provider keys the read by
        /// bare accession and can answer from another build's transcript, so
        /// the pinned view would quietly mix the pinned record's coordinates
        /// with foreign bases. The read is refused instead.
        #[test]
        fn a_pinned_transcript_without_bases_refuses_sequence_reads() {
            use crate::reference::transcript::{
                Exon, GenomeBuild as RefGenomeBuild, ManeStatus, Strand as TxStrand,
                Transcript as RefTranscript,
            };
            use std::sync::OnceLock;

            const TX: &str = "NM_908431.1";
            let record = |sequence: Option<&str>, build: RefGenomeBuild| RefTranscript {
                cds_start_incomplete: false,
                id: TX.to_string(),
                gene_symbol: None,
                strand: TxStrand::Plus,
                sequence: sequence.map(str::to_string),
                cds_start: Some(1),
                cds_end: Some(9),
                exons: vec![Exon::new(1, 1, 12)],
                chromosome: None,
                genomic_start: None,
                genomic_end: None,
                genome_build: build,
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            };
            let mut inner = MockProvider::new();
            inner.add_transcript(record(Some("ATGAAATTTTAG"), RefGenomeBuild::GRCh38));
            let provider =
                SharedTranscriptCacheProvider::new(inner, Arc::new(RwLock::new(HashMap::new())));
            assert_eq!(
                provider.get_sequence(TX, 0, 3).expect("unpinned read"),
                "ATG",
                "sanity: the wrapped provider serves the accession's bases"
            );

            let pinned = provider.pinned_to(TX, Arc::new(record(None, RefGenomeBuild::GRCh37)));
            assert!(
                matches!(
                    pinned.get_sequence(TX, 0, 3),
                    Err(FerroError::ReferenceNotFound { .. })
                ),
                "a sequence-less pinned record must refuse the read, not serve \
                 the wrapped provider's (possibly other-build) bases"
            );
            assert!(
                matches!(
                    pinned.get_sequence_length(TX),
                    Err(FerroError::ReferenceNotFound { .. })
                ),
                "a sequence-less pinned record must refuse the length read too"
            );
        }

        // ---------------------------------------------------------------------
        // `--assembly` override for build-agnostic NG_ inputs (#715)
        //
        // Builds on the two-build cdot fixture above by giving NM_MB_TEST.1's
        // NG_ parent (NG_000999.1) per-build chromosomal placements with
        // *different* parent offsets, so the re-anchored NG_ coordinate reveals
        // which build's placement was selected: GRCh38 → g.105, GRCh37 → g.205.
        // This is the end-to-end GRCh37 NG_ path #713 deferred (only reachable
        // once the override supplies a build for a bare NG_).
        // ---------------------------------------------------------------------

        const NG_PARENT: &str = "NG_000999.1";

        /// Two-build projector whose NG_000999.1 has a GRCh38 placement
        /// (NC_000001.11, parent_start 100) and — when `with_grch37` — a GRCh37
        /// placement (NC_000001.10, parent_start 200).
        fn make_ng_assembly_projector(with_grch37: bool) -> VariantProjector<MockProvider> {
            use crate::reference::transcript::{
                Exon, GenomeBuild as RefGenomeBuild, ManeStatus, Strand as TxStrand,
                Transcript as RefTranscript,
            };
            use std::sync::OnceLock;

            let cdot =
                CdotMapper::from_reader_with_build(multi_build_cdot_json().as_bytes(), "GRCh38")
                    .expect("multi-build cdot JSON should parse");
            let projector = Projector::new(cdot);
            let mut provider = MockProvider::new();
            provider.add_transcript(RefTranscript {
                cds_start_incomplete: false,
                id: "NM_MB_TEST.1".to_string(),
                gene_symbol: Some("MBTEST".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("ATGCGCTAATC".to_string()),
                cds_start: Some(1),
                cds_end: Some(10),
                exons: vec![Exon::new(1, 1, 10)],
                chromosome: Some("NC_000001.11".to_string()),
                genomic_start: Some(20000),
                genomic_end: Some(20009),
                genome_build: RefGenomeBuild::GRCh38,
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            });
            provider.add_genomic_placement(
                NG_PARENT,
                crate::reference::provider::GenomicPlacement {
                    nc: parse_accession("NC_000001.11"),
                    parent_start: 100,
                    nc_start: 20000,
                    nc_end: 20010,
                    strand: crate::reference::transcript::Strand::Plus,
                    gaps: Vec::new(),
                },
            );
            if with_grch37 {
                provider.add_genomic_placement(
                    NG_PARENT,
                    crate::reference::provider::GenomicPlacement {
                        nc: parse_accession("NC_000001.10"),
                        parent_start: 200,
                        nc_start: 10000,
                        nc_end: 10010,
                        strand: crate::reference::transcript::Strand::Plus,
                        gaps: Vec::new(),
                    },
                );
            }
            VariantProjector::new(projector, provider)
        }

        /// c.5A>T on NM_MB_TEST.1 with a *bare* NG_000999.1 parent (no build).
        fn ng_cds_input() -> HgvsVariant {
            HgvsVariant::Cds(CdsVariant {
                accession: parse_accession("NM_MB_TEST.1")
                    .with_genomic_context(parse_accession(NG_PARENT)),
                gene_symbol: Some("MBTEST".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(5)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            })
        }

        /// `--assembly GRCh37` makes a bare NG_ select its GRCh37 placement and
        /// re-anchor against the GRCh37 chromosome view (g.205, not g.105).
        #[test]
        fn assembly_override_selects_grch37_placement_for_bare_ng() {
            let vp = make_ng_assembly_projector(true).with_assembly(Some("GRCh37"));
            let out = vp
                .project_to_genomic(&ng_cds_input())
                .expect("GRCh37 override should re-anchor via the GRCh37 placement");
            let s = out.to_string();
            assert!(
                s.contains(":g.205A>T"),
                "expected the GRCh37 placement (parent_start 200 -> g.205), got: {s}"
            );
        }

        /// Without the override a bare NG_ keeps the GRCh38-preferred placement
        /// (g.105) — adding a GRCh37 placement must not shift the default (#713).
        #[test]
        fn no_assembly_override_keeps_grch38_placement_for_bare_ng() {
            let vp = make_ng_assembly_projector(true);
            let out = vp
                .project_to_genomic(&ng_cds_input())
                .expect("default should re-anchor via the GRCh38 placement");
            let s = out.to_string();
            assert!(
                s.contains(":g.105A>T"),
                "expected the GRCh38 placement (parent_start 100 -> g.105), got: {s}"
            );
        }

        /// `--assembly GRCh37` with no GRCh37 placement present declines rather
        /// than mis-anchoring onto the GRCh38 placement (#655/#702 guard).
        #[test]
        fn assembly_override_declines_when_grch37_placement_absent() {
            let vp = make_ng_assembly_projector(false).with_assembly(Some("GRCh37"));
            let err = vp
                .project_to_genomic(&ng_cds_input())
                .expect_err("must decline when the requested build has no placement");
            assert!(
                matches!(err, FerroError::UnsupportedProjection { .. }),
                "expected an UnsupportedProjection decline, got: {err:?}"
            );
        }

        /// project_variant_all must select the NG_ parent's placement by the
        /// requested build (#2134): with only a GRCh38 placement, --assembly
        /// GRCh37 declines; with a GRCh37 placement it fans out and re-frames
        /// the genomic axis through it.
        #[test]
        fn project_variant_all_ng_decline_follows_requested_build() {
            // g.205 sits inside the GRCh37 placement (parent_start 200 -> NC_000001.10:g.10005).
            let input = HgvsVariant::Genome(GenomeVariant {
                accession: parse_accession(NG_PARENT),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    GenomeInterval::point(GenomePos::new(205)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            });

            let declined = make_ng_assembly_projector(false)
                .with_assembly(Some("GRCh37"))
                .project_variant_all(&input);
            match declined {
                Err(FerroError::UnsupportedProjection { reason }) => assert!(
                    reason.contains(NG_PARENT) && reason.contains("on GRCh37"),
                    "expected a GRCh37 no-placement decline naming {NG_PARENT}, got: {reason}"
                ),
                other => panic!(
                    "a GRCh38-only placement must not satisfy --assembly GRCh37, got {other:?}"
                ),
            }

            let fanned_out = make_ng_assembly_projector(true)
                .with_assembly(Some("GRCh37"))
                .project_variant_all(&input)
                .expect("with a GRCh37 placement the NG_ input must fan out");
            let transcripts: Vec<&str> = fanned_out
                .iter()
                .map(|p| p.transcript_id.as_str())
                .collect();
            assert_eq!(
                transcripts,
                ["NM_MB_TEST.1"],
                "the GRCh37 placement must map g.205 onto NM_MB_TEST.1"
            );
            assert_eq!(
                fanned_out[0]
                    .genomic
                    .as_ref()
                    .map(|g| g.to_string())
                    .as_deref(),
                Some("NG_000999.1:g.205A>T"),
                "the genomic axis must be re-framed through the GRCh37 placement"
            );
        }

        /// A build the input accession already encodes (NC_000001.11) wins over a
        /// contradictory `--assembly GRCh37`: the override only fills in for
        /// build-agnostic inputs, never reinterprets an explicit accession (#715).
        #[test]
        fn input_encoded_build_wins_over_assembly_override() {
            let vp = make_ng_assembly_projector(true).with_assembly(Some("GRCh37"));
            let cds = CdsVariant {
                accession: parse_accession("NM_MB_TEST.1").with_genomic_context(nc_chr1(11)),
                gene_symbol: Some("MBTEST".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(5)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            };
            let out = vp
                .project_to_genomic(&HgvsVariant::Cds(cds))
                .expect("explicit NC_*.11 parent projects on GRCh38 despite the override");
            let s = out.to_string();
            assert!(
                s.starts_with("NC_000001.11") && s.contains(":g.20005A>T"),
                "input-encoded GRCh38 (g.20005) must win over --assembly GRCh37 (g.10005), got: {s}"
            );
        }

        /// Regression (#716): the downstream cdot lookup in `project_single_inner`
        /// must reuse the build that `project_to_genomic_nc` used for the pivot,
        /// not re-derive it from the projected `NC_` accession.
        ///
        /// Fixture: a bare `NG_` parent whose GRCh37 placement re-anchors onto a
        /// contig (`NC_000001.99`) whose version the hardcoded heuristic does NOT
        /// recognize — exactly the case the data-driven inference targets, and the
        /// case where re-deriving from the accession yields `None`. Under
        /// `--assembly GRCh37` the pivot correctly selects the GRCh37 alignment,
        /// but pre-fix the protein/cdot lookup re-inferred `None` from
        /// `NC_000001.99`, fell back to cdot's primary (GRCh38) view, and the
        /// GRCh37-frame genomic position fell outside the GRCh38 exon →
        /// `TranscriptNotOverlapping`. With the build hint preserved, the full
        /// projection succeeds on GRCh37.
        #[test]
        fn assembly_override_survives_downstream_cdot_lookup_for_unrecognized_contig() {
            use crate::reference::transcript::{
                Exon, GenomeBuild as RefGenomeBuild, ManeStatus, Strand as TxStrand,
                Transcript as RefTranscript,
            };
            use std::sync::OnceLock;

            // GRCh37 alignment lives on an accession the version heuristic cannot
            // classify; GRCh38 on the canonical NC_000001.11.
            const UR_PARENT: &str = "NG_000777.1";
            let cdot_json = r#"
            {
                "transcripts": {
                    "NM_UR_TEST.1": {
                        "gene_name": "URTEST",
                        "genome_builds": {
                            "GRCh37": {
                                "contig": "NC_000001.99",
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

            // Sanity-check the premise: the heuristic genuinely declines on the
            // re-anchored GRCh37 contig, so a re-derive-from-accession path would
            // lose the build and this test would distinguish the two.
            assert_eq!(
                crate::liftover::aliases::infer_genome_build_from_accession(&parse_accession(
                    "NC_000001.99"
                )),
                None,
                "premise: NC_000001.99 is unrecognized by the version heuristic",
            );

            let cdot = CdotMapper::from_reader_with_build(cdot_json.as_bytes(), "GRCh38")
                .expect("multi-build cdot JSON should parse");
            let projector = Projector::new(cdot);
            let mut provider = MockProvider::new();
            provider.add_transcript(RefTranscript {
                cds_start_incomplete: false,
                id: "NM_UR_TEST.1".to_string(),
                gene_symbol: Some("URTEST".to_string()),
                strand: TxStrand::Plus,
                sequence: Some("ATGCGCTAATC".to_string()),
                cds_start: Some(1),
                cds_end: Some(10),
                exons: vec![Exon::new(1, 1, 10)],
                chromosome: Some("NC_000001.11".to_string()),
                genomic_start: Some(20000),
                genomic_end: Some(20009),
                genome_build: RefGenomeBuild::GRCh38,
                mane_status: ManeStatus::default(),
                refseq_match: None,
                ensembl_match: None,
                protein_id: None,
                exon_cigars: Vec::new(),
                cached_introns: OnceLock::new(),
            });
            provider.add_genomic_placement(
                UR_PARENT,
                crate::reference::provider::GenomicPlacement {
                    nc: parse_accession("NC_000001.11"),
                    parent_start: 100,
                    nc_start: 20000,
                    nc_end: 20010,
                    strand: crate::reference::transcript::Strand::Plus,
                    gaps: Vec::new(),
                },
            );
            provider.add_genomic_placement(
                UR_PARENT,
                crate::reference::provider::GenomicPlacement {
                    nc: parse_accession("NC_000001.99"),
                    parent_start: 200,
                    nc_start: 10000,
                    nc_end: 10010,
                    strand: crate::reference::transcript::Strand::Plus,
                    gaps: Vec::new(),
                },
            );
            let vp = VariantProjector::new(projector, provider).with_assembly(Some("GRCh37"));

            // c.5A>T on NM_UR_TEST.1 with a *bare* NG_ parent (build-agnostic).
            let input = HgvsVariant::Cds(CdsVariant {
                accession: parse_accession("NM_UR_TEST.1")
                    .with_genomic_context(parse_accession(UR_PARENT)),
                gene_symbol: Some("URTEST".to_string()),
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(5)),
                    NaEdit::Substitution {
                        reference: Base::A,
                        alternative: Base::T,
                    },
                ),
            });

            let proj = vp.project_variant(&input, "NM_UR_TEST.1").expect(
                "GRCh37 override must drive the downstream cdot lookup; pre-fix this errored \
                 because the lookup re-inferred None from the unrecognized NC_000001.99 contig",
            );
            let coding = proj
                .coding
                .as_ref()
                .expect("coding (c.) form must be present on the GRCh37 projection")
                .to_string();
            assert!(
                coding.contains(":c.5A>T"),
                "expected c.5A>T round-tripped via the GRCh37 alignment, got: {coding}",
            );
        }
    }

    #[test]
    fn project_empty_allele_unknown_transcript_returns_reference_not_found() {
        // Regression: the empty-allele fast path used to silently return Ok(...)
        // for any transcript_id, even one not present in the cdot mapper. That
        // was inconsistent with every other projection path, which surfaces
        // ReferenceNotFound for unknown accessions.
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let empty_allele = HgvsVariant::Allele(AlleleVariant::cis(vec![]));
        let err = vp
            .project_variant(&empty_allele, "NM_DOES_NOT_EXIST.1")
            .expect_err("empty allele on unknown transcript should error");
        assert!(
            matches!(err, FerroError::ReferenceNotFound { ref id } if id == "NM_DOES_NOT_EXIST.1"),
            "expected ReferenceNotFound for unknown transcript, got: {:?}",
            err
        );
    }

    // ------------------------------------------------------------------
    // Direct c.→p. path for bare-NM_ inputs (#498)
    //
    // A bare transcript coding input (no genomic_context parent) carries
    // no genome alignment, so the c.→g.→CDS roundtrip cannot run. Protein
    // prediction only needs the CDS sequence + the 1-based CDS position,
    // which for an exonic c. variant the input already provides. These
    // tests pin that the direct path predicts protein and reports
    // `genomic = None` (there is no genomic form for a bare-NM_ input).
    // ------------------------------------------------------------------

    #[test]
    fn project_bare_nm_substitution_predicts_protein_without_genome() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_TEST.1:c.4C>A — bare, no genomic_context parent.
        let variant = make_coding_variant("NM_TEST.1", None);
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare-NM_ projection should succeed via the direct c.→p. path");
        // No alignment ingested for a bare NM_ ⇒ no genomic representation.
        assert!(
            proj.genomic.is_none(),
            "bare-NM_ projection should have genomic = None, got {:?}",
            proj.genomic
        );
        // The coding axis is the input itself.
        assert!(proj.coding.is_some(), "coding form should be present");
        // c.4C>A: codon 2 CGC(Arg) → AGC(Ser) ⇒ p.(Arg2Ser).
        let protein = proj.protein.expect("protein should be predicted");
        assert_eq!(format!("{protein}"), "NP_TEST.1:p.(Arg2Ser)");
    }

    #[test]
    fn project_nonaug_init_codon_reports_unknown_protein() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_NOATG.1 starts with CTG (non-AUG). c.1C>G affects the initiation
        // codon → unknown consequence, reported as the spec-correct whole-protein
        // p.? (not p.(Met1?), since residue 1 is not Met) without translating
        // (#771). Before the fix this declined via the #625 non-ATG guard.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_NOATG.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(1)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::G,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_NOATG.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("an initiation-codon variant must report p.?");
        assert_eq!(format!("{protein}"), "NP_NOATG.1:p.?");
    }

    #[test]
    fn project_unreadable_start_init_codon_reports_whole_protein_unknown() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_NOSEQ.1 has no transcript sequence, so `read_cds_start_codon`
        // cannot observe the start codon (returns `ProteinSequenceUnavailable`).
        // An initiation-codon edit (`c.1A>G`) must NOT assume a canonical `ATG`
        // start and emit `p.(Met1?)`: with no observed `ATG`, the strict
        // form-choice falls to the conservative whole-protein unknown `p.?`.
        // (Pins the `start_is_atg` default; the downstream decline gate is
        // unaffected and keeps its permissive default.)
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_NOSEQ.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(1)),
                NaEdit::Substitution {
                    reference: Base::A,
                    alternative: Base::G,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_NOSEQ.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("an initiation-codon variant must report a protein consequence");
        assert_eq!(format!("{protein}"), "NP_NOSEQ.1:p.?");
    }

    #[test]
    fn project_nonaug_downstream_variant_translates() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // A DOWNSTREAM variant on a legitimate non-AUG (CTG) transcript now
        // translates (#780): the near-cognate start keeps the frame, and the
        // start-codon identity is irrelevant to a downstream consequence.
        // NM_NOATG.1 = "CTGCGCTAA": codon 2 CGC (Arg); c.4C>A → AGC (Ser).
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_NOATG.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_NOATG.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("a downstream variant on a non-AUG transcript must now translate (#780)");
        assert_eq!(format!("{protein}"), "NP_NOATG.1:p.(Arg2Ser)");
    }

    #[test]
    fn project_drift_start_downstream_variant_declines() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // A downstream variant on a GENUINE off-the-start drift codon (AGT, not a
        // recognized initiator) must STILL decline — #780 widens the guard only to
        // recognized near-cognate initiators (CTG/GTG/TTG), preserving #625's
        // protection against an inconsistent cds_start. NM_DRIFT.1 = "AGTCGCTAA".
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_DRIFT.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_DRIFT.1")
            .expect("projection should succeed");
        assert!(
            proj.protein.is_none(),
            "a downstream variant on a genuine drift start must decline (#625 preserved)"
        );
    }

    #[test]
    fn project_nonaug_downstream_indel_translates() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // A DOWNSTREAM *indel* on a legitimate non-AUG (CTG) transcript now
        // translates (#780) via `predict_indel_protein` — the sibling of the
        // substitution path covered by `project_nonaug_downstream_variant_translates`.
        // NM_NOATG.1 = "CTG|CGC|TAA": `c.4_6del` removes codon 2 (CGC = Arg), an
        // in-frame single-residue deletion strictly downstream of the CTG start ⇒
        // p.(Arg2del). Before #780 the #625 non-ATG guard declined this.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_NOATG.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(4), CdsPos::new(6)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_NOATG.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("a downstream indel on a non-AUG transcript must now translate (#780)");
        assert_eq!(format!("{protein}"), "NP_NOATG.1:p.(Arg2del)");
    }

    #[test]
    fn project_nonaug_init_codon_indel_reports_unknown_protein() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // Companion to the indel-translates case: an indel OVERLAPPING the
        // initiation codon on the same non-AUG (CTG) transcript still yields the
        // spec-correct whole-protein `p.?` (consistent with #771/#772), without
        // translating. NM_NOATG.1 = "CTG|CGC|TAA": `c.1_3del` deletes the CTG
        // start codon, so the consequence is unknown — `p.?` (residue 1 is not
        // Met, so the `Met1?` form would be wrong). The `affects_init`
        // short-circuit returns this before the indel path is reached.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_NOATG.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(1), CdsPos::new(3)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_NOATG.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("an initiation-codon indel must report p.?");
        assert_eq!(format!("{protein}"), "NP_NOATG.1:p.?");
    }

    #[test]
    fn project_cis_allele_init_codon_member_nonaug_reports_unknown_protein() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_NOATG.1 starts with CTG (non-AUG). The cis allele `c.[1C>G;4C>A]`
        // has an initiation-codon member (`c.1C>G`) and a downstream member
        // (`c.4C>A`, codon 2). Once initiation is disrupted the whole-allele
        // protein consequence is unknown, so it collapses to the spec-correct
        // `p.?` — even though the downstream member declines under the #625
        // non-ATG guard (which would otherwise make the all-or-nothing allele
        // protein `None`). Mirrors the single-variant #771 fix and the corpus
        // row `NM_024426.4:c.1_4delinsATGA` → `c.[1C>A;4C>A]` → `p.?`.
        let member_init = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_NOATG.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(1)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::G,
                },
            ),
        });
        let member_downstream = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_NOATG.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![member_init, member_downstream]));
        let proj = vp
            .project_variant(&allele, "NM_NOATG.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("a cis allele with an init-codon member must report a protein consequence");
        assert_eq!(format!("{protein}"), "NP_NOATG.1:p.?");
    }

    #[test]
    fn project_cis_allele_init_codon_member_atg_reports_met1_unknown() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_TEST.1 starts with ATG (canonical). The cis allele `c.[1A>G;4C>A]`
        // has an initiation-codon member (`c.1A>G`); on an ATG transcript the
        // unknown form is `p.(Met1?)`. The whole-allele protein collapses to it
        // (initiation unknown dominates the downstream missense member).
        let member_init = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(1)),
                NaEdit::Substitution {
                    reference: Base::A,
                    alternative: Base::G,
                },
            ),
        });
        let member_downstream = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![member_init, member_downstream]));
        let proj = vp
            .project_variant(&allele, "NM_TEST.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("a cis allele with an init-codon member must report a protein consequence");
        assert_eq!(format!("{protein}"), "NP_TEST.1:p.(Met1?)");
    }

    #[test]
    fn project_trans_allele_init_codon_member_does_not_collapse() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // Pins the `allele.phase == AllelePhase::Cis` guard at the init-codon
        // collapse (projector.rs ~1672). Members `c.1C>G` (initiation codon) and
        // `c.4C>A` (codon 2) on the genuine-drift NM_DRIFT.1 (a non-recognized
        // `AGT` start) are assembled here as a *trans* allele. The init-codon
        // collapse is cis-only: trans members are independent alleles, so they
        // fall through to the all-or-nothing protein rule. The downstream member
        // declines under the #625 guard (an `AGT` start is genuine drift, not a
        // recognized near-cognate initiator — #780 does not translate it), so the
        // all-or-nothing rule yields no whole-allele protein (`None`) — i.e. the
        // `p.?` collapse is NOT applied. Dropping the `== Cis` guard (or widening
        // it to `!= Trans`) would start collapsing this case and fail here.
        // (NM_NOATG.1's CTG start now translates its downstream member, so the
        // drift transcript is used to keep a declining member here.)
        //
        // The five other non-cis phases (`Unknown`, `Mosaic`, `Chimeric`,
        // `AndOr`, `Products`) take the same non-cis fall-through path; `Trans`
        // is the representative negative case.
        let member_init = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_DRIFT.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(1)),
                NaEdit::Substitution {
                    reference: Base::A,
                    alternative: Base::G,
                },
            ),
        });
        let member_downstream = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_DRIFT.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let allele =
            HgvsVariant::Allele(AlleleVariant::trans(vec![member_init, member_downstream]));
        let proj = vp
            .project_variant(&allele, "NM_DRIFT.1")
            .expect("projection should succeed");
        assert!(
            proj.protein.is_none(),
            "a trans allele must not trigger the cis init-codon collapse; with a downstream \
             member declining under the #625 non-ATG guard the all-or-nothing protein is None, \
             got {:?}",
            proj.protein
        );
    }

    /// #855 (delins.md): two in-cis substitutions affecting ADJACENT residues are
    /// described as a single combined delins, not a bracketed list. Mirrors the
    /// corpus row `c.[274G>T;278A>G]` → `p.(Asp92_Tyr93delinsTyrCys)`.
    /// CDS "ATGGATTATTAA" = Met-Asp-Tyr-Stop; `c.[4G>T;8A>G]` makes Asp2→Tyr and
    /// Tyr3→Cys (adjacent codons 2 and 3).
    #[test]
    fn project_cis_adjacent_substitutions_combine_to_delins() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let m1 = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_DELINS.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::G,
                    alternative: Base::T,
                },
            ),
        });
        let m2 = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_DELINS.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(8)),
                NaEdit::Substitution {
                    reference: Base::A,
                    alternative: Base::G,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![m1, m2]));
        let proj = vp
            .project_variant(&allele, "NM_DELINS.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("adjacent cis subs must report a protein");
        assert_eq!(
            format!("{protein}"),
            "NP_DELINS.1:p.(Asp2_Tyr3delinsTyrCys)"
        );
    }

    /// #2127: a genomic-authored cis allele whose two members sit one nucleotide
    /// apart **within one codon** must project to the merged coding delins — the
    /// same string `normalize` produces for the coding-authored form — not the
    /// split it used to leave. `NM_SEP.1` codon 2 is `GAT` (`c.4_6`, `c.5`
    /// unchanged) at `g.2004_2006`; `g.2004G>C` + `g.2006T>A` give `CAA` (Gln).
    ///
    /// The defect was axis-of-origin dependence: the projector's codon-frame
    /// exon guard resolved the transcript from the *input's* accession, which for
    /// a genomic input is a chromosome carrying no CDS, so `cds_start` was `None`
    /// and every merge was declined. The coding-authored form
    /// (`project_cis_adjacent_substitutions_combine_to_delins`, above) already
    /// merged, so the two routes disagreed on one variant's `c.` string. The
    /// junction-crossing negative control is
    /// `project_cis_intron_split_codon_combines_to_single_missense`, which must
    /// stay split — the guard now declines it on the exon test rather than on a
    /// missing CDS.
    ///
    /// **Read this as a change detector, not as the arming guard.** Measured with
    /// the fix reverted, this end-to-end assertion passes anyway, for two
    /// separate reasons — so do not cite it as evidence the defect is caught.
    /// First, a bare `JsonProvider` answers `ReferenceNotFound` for a contig,
    /// which fires `cached_get_transcript_for_variant`'s fallback and resolves
    /// `NM_SEP.1` regardless; `register_multicodon_contig_as_cds_less_transcript`
    /// closes that half by serving what a real `MultiFastaProvider` serves for a
    /// chromosome accession. Second, and not closable from here: since #2108 the
    /// projector shares its transcript cache with its normalizer, and the
    /// normalizer's own `get_transcript("NM_SEP.1")` populates
    /// `("NM_SEP.1", None)` — the very key the pre-fix variant-aware lookup
    /// computes for a bare `g.` input — *before* the codon guard runs, so the
    /// pre-fix guard reads the right transcript out of the cache and merges.
    ///
    /// The guard that is actually armed against #2127 is
    /// `the_codon_frame_exon_guard_resolves_the_transcript_by_id`, which asks
    /// `codon_pair_is_within_one_exon` on a **cold** projector: measured `false`
    /// pre-fix, `true` after. On the real reference the end-to-end defect is
    /// live either way (`project --axis c` of
    /// `NC_000013.11:g.[32316464C>A;32316466T>G]` onto `NM_000059.4` gave
    /// `c.[4C>A;6T>G]` before and gives `c.4_6delinsACG` after).
    #[test]
    fn project_genomic_cis_same_codon_pair_merges_on_the_coding_axis() {
        let (projector, mut provider) = make_multicodon_provider_and_projector();
        register_multicodon_contig_as_cds_less_transcript(&mut provider);
        let contig_record = provider.get_transcript("chr1").expect(
            "the fixture must serve chr1 as a transcript record, as the real provider does",
        );
        assert!(
            contig_record.cds_start.is_none(),
            "the contig record must carry no CDS, or the pre-fix guard would have resolved one"
        );
        let vp = VariantProjector::new(projector, provider);
        let v1 = crate::parse_hgvs("chr1:g.2004G>C").expect("v1 parse");
        let v2 = crate::parse_hgvs("chr1:g.2006T>A").expect("v2 parse");
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![v1, v2]));
        let proj = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        let coding = proj.coding.as_ref().expect("coding present").to_string();
        assert!(
            coding.contains("c.4_6delinsCAA"),
            "genomic cis same-codon pair must merge on the coding axis, got {coding}"
        );
    }

    /// #2127, at the seam the fix changed: exon membership is a property of the
    /// transcript the `c.` members are numbered on, so
    /// [`VariantProjector::codon_pair_is_within_one_exon`] must resolve it by
    /// `transcript_id` and never from the projected input's accession.
    ///
    /// This is the armed half of the pair — it calls the guard on a **cold**
    /// projector, so no earlier fetch can have cached the right transcript under
    /// the `(transcript_id, None)` key the pre-fix variant-aware lookup computes
    /// for a bare `g.` input. Measured: `false` with the fix reverted (the
    /// contig record's `cds_start` is `None`), `true` with it applied.
    ///
    /// The three negative halves are what the fix must NOT change: a pair
    /// straddling an exon junction stays declined, a pair inside one exon of the
    /// same two-exon transcript is still admitted, and a transcript with no CDS
    /// (a contig, or an `NR_`/`n.` transcript) is still declined rather than
    /// treated as one exon.
    #[test]
    fn the_codon_frame_exon_guard_resolves_the_transcript_by_id() {
        let (projector, mut provider) = make_multicodon_provider_and_projector();
        register_multicodon_contig_as_cds_less_transcript(&mut provider);
        let vp = VariantProjector::new(projector, provider);
        assert!(
            vp.codon_pair_is_within_one_exon("NM_SEP.1", 4, 6),
            "codon 2 of NM_SEP.1 is one exon deep in a single-exon transcript; the guard \
             must read that transcript's exon table, not the contig the input names"
        );
        assert!(
            !vp.codon_pair_is_within_one_exon("chr1", 4, 6),
            "a CDS-less record (a contig, or an NR_ transcript) has no exon basis and \
             must still decline"
        );

        let (projector, provider) = make_intron_split_codon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        assert!(
            !vp.codon_pair_is_within_one_exon("NM_SPLIT.1", 4, 6),
            "NM_SPLIT.1 c.4 ends exon 1 and c.6 sits in exon 2; the pair crosses the \
             junction and must decline"
        );
        assert!(
            vp.codon_pair_is_within_one_exon("NM_SPLIT.1", 5, 7),
            "NM_SPLIT.1 c.5_7 is wholly inside exon 2 and must still be admitted"
        );
    }

    /// Project an in-cis **genomic** substitution allele onto `NM_DELINS.1` and
    /// return its protein consequence as a string. Shared by the #1076 same-codon
    /// tests. Genomic input is essential: the bug is that the genomic axis leaves
    /// the one-nucleotide gap between same-codon members unbridged (a c. allele
    /// would coalesce to a delins during normalization and never reach protein
    /// projection split). In the fixture the mapping is `g.N → c.(N-1000)`, so
    /// codon 2 (`GAT` = Asp, `c.4_6`) occupies `g.1004/1005/1006`. The fixture's
    /// genome and transcript sequences are offset by one, so the genomic ref
    /// bases (`g.1004=A, g.1005=T, g.1006=T`) differ from the transcript codon;
    /// the protein predictor translates the transcript codon with each member's
    /// alt applied, which is what these tests pin.
    fn project_cis_genomic_sub_protein(members: &[&str]) -> String {
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let parsed: Vec<HgvsVariant> = members
            .iter()
            .map(|m| crate::parse_hgvs(m).expect("member parse"))
            .collect();
        let allele = HgvsVariant::Allele(AlleleVariant::cis(parsed));
        let proj = vp
            .project_variant(&allele, "NM_DELINS.1")
            .expect("projection should succeed");
        proj.protein
            .expect("same-codon cis subs must report a protein")
            .to_string()
    }

    /// #1076: two in-cis substitutions in the SAME codon must be translated on
    /// the combined codon, not predicted per-member against the reference codon.
    /// Codon 2 = `GAT` (Asp); genomic `g.[1004A>C;1006T>A]` sets codon bases 1 & 3
    /// (c.4G>C, c.6T>A) → `CAA` = Gln, a single `p.(Asp2Gln)` — NOT the
    /// spec-forbidden per-member `p.[(Asp2His);(Asp2Glu)]` (DNA/delins.md,
    /// protein/substitution.md).
    #[test]
    fn project_cis_same_codon_bases_1_and_3_combine_to_single_missense() {
        let s = project_cis_genomic_sub_protein(&["chr1:g.1004A>C", "chr1:g.1006T>A"]);
        assert_eq!(s, "NP_DELINS.1:p.(Asp2Gln)");
    }

    /// #1076: same-codon bases 1 & 2. Codon 2 `GAT` (Asp); `g.[1004A>C;1005T>C]`
    /// sets c.4G>C, c.5A>C → `CCT` = Pro → single `p.(Asp2Pro)`.
    #[test]
    fn project_cis_same_codon_bases_1_and_2_combine_to_single_missense() {
        let s = project_cis_genomic_sub_protein(&["chr1:g.1004A>C", "chr1:g.1005T>C"]);
        assert_eq!(s, "NP_DELINS.1:p.(Asp2Pro)");
    }

    /// #1076: all three bases of one codon. Codon 2 `GAT` (Asp);
    /// `g.[1004A>T;1005T>G;1006T>G]` sets c.4G>T, c.5A>G, c.6T>G → `TGG` = Trp →
    /// single `p.(Asp2Trp)`.
    #[test]
    fn project_cis_same_codon_all_three_bases_combine_to_single_missense() {
        let s = project_cis_genomic_sub_protein(&[
            "chr1:g.1004A>T",
            "chr1:g.1005T>G",
            "chr1:g.1006T>G",
        ]);
        assert_eq!(s, "NP_DELINS.1:p.(Asp2Trp)");
    }

    /// #1076: same-codon combination can produce a stop. Codon 2 `GAT` (Asp);
    /// `g.[1004A>T;1006T>A]` sets c.4G>T, c.6T>A → `TAA` = Ter → single
    /// `p.(Asp2Ter)` nonsense, not a bracketed pair (a nonsense variant is a
    /// substitution, substitution.md).
    #[test]
    fn project_cis_same_codon_combines_to_nonsense() {
        let s = project_cis_genomic_sub_protein(&["chr1:g.1004A>T", "chr1:g.1006T>A"]);
        assert_eq!(s, "NP_DELINS.1:p.(Asp2Ter)");
    }

    /// #1076: same-codon combination works on the minus strand too. On
    /// `NM_TEST_MINUS.1` (CDS `ATGCGCTAA`, minus strand) codon 2 = `CGC` (Arg)
    /// with `c.4` = `g.1005` and `c.6` = `g.1003`. Genomic `g.[1005G>A;1003G>C]`
    /// reverse-complements to `c.4C>T` + `c.6C>G` → codon `TGG` = Trp → single
    /// `p.(Arg2Trp)`, confirming the combiner consumes the CDS-oriented alt.
    #[test]
    fn project_cis_same_codon_minus_strand_combines_to_single_missense() {
        let (projector, provider) = make_minus_strand_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let v1 = crate::parse_hgvs("chr1:g.1005G>A").expect("v1 parse");
        let v2 = crate::parse_hgvs("chr1:g.1003G>C").expect("v2 parse");
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![v1, v2]));
        let proj = vp
            .project_variant(&allele, "NM_TEST_MINUS.1")
            .expect("projection should succeed");
        let protein = proj.protein.expect("protein present").to_string();
        assert_eq!(protein, "NP_TEST_MINUS.1:p.(Arg2Trp)");
    }

    /// #1076: two members at the SAME base are contradictory in cis (two alts on
    /// one molecule) — the codon combiner must not silently apply one
    /// (last-write-wins). It bails, so the allele keeps the bracketed
    /// all-or-nothing form rather than a bogus single `p.(...)`.
    #[test]
    fn project_cis_same_position_overlap_stays_bracketed() {
        let s = project_cis_genomic_sub_protein(&["chr1:g.1004A>C", "chr1:g.1004A>G"]);
        assert!(
            s.starts_with("NP_DELINS.1") && s.contains("p.[("),
            "contradictory same-base cis members must stay bracketed, got {s}"
        );
    }

    /// #1076 (unit): the codon combiner bails on a same-CDS-position overlap so
    /// the caller falls back rather than pick an arbitrary alt.
    #[test]
    fn combine_by_codon_same_position_overlap_returns_none() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGGATTATTAA", &[(4, Base::C), (4, Base::G)]);
        assert_eq!(s, None);
    }

    /// #1076 (unit): a combined codon that turns a reference STOP into a sense
    /// codon is stop-loss and needs a C-terminal extension (substitution.md: "a
    /// no-stop variant ... is described as an extension"), which this
    /// codon-local function cannot build. It must decline rather than emit a
    /// spec-invalid plain `p.(TerNNNXxx)` substitution.
    ///
    /// Uses a stop codon INTERIOR to the CDS (`ATGTAATATTAA`, codon 2 = `TAA`) —
    /// a member in the *terminal* stop codon is already screened out upstream by
    /// `classify_cis_member` rule 5, so the interior case is the reachable one.
    #[test]
    fn combine_by_codon_stop_loss_returns_none() {
        use crate::hgvs::edit::Base;
        // codon 2 = TAA (Ter); c.4T>C + c.6A>G → CAG = Gln, i.e. Ter→sense.
        let s = combine_by_codon_str("ATGTAATATTAA", &[(4, Base::C), (6, Base::G)]);
        assert_eq!(s, None, "stop-loss must decline, not emit p.(Ter2Gln)");
    }

    /// #1076: a cis allele whose member lands in the TERMINAL stop codon keeps
    /// the per-member path, which renders the proper C-terminal extension for
    /// that member. Guards the upstream `classify_cis_member` rule 5 screen the
    /// stop-loss bail depends on.
    #[test]
    fn project_cis_terminal_stop_member_keeps_extension_form() {
        // CDS "ATGGATTATTAA": stop = c.10-12. c.10 = g.1010.
        let s = project_cis_genomic_sub_protein(&[
            "chr1:g.1004A>C",
            "chr1:g.1006T>A",
            "chr1:g.1010T>G",
        ]);
        assert!(
            s.contains("ext"),
            "stop-codon member must render a C-terminal extension, got {s}"
        );
        assert!(
            !s.contains("Ter4Glu)") || s.contains("extTer"),
            "must not emit a bare Ter→sense substitution, got {s}"
        );
    }

    /// #1076: an intron-split codon. Codon 2 (`GAT`) is split by an intron —
    /// `c.4` ends exon 1, `c.5_6` open exon 2 — so `c.4` (`g.1003`) and `c.6`
    /// (`g.1102`) are ~100 bp apart on the genome and never coalesce into a
    /// delins. They must still combine at the codon level: codon `GAT` with base
    /// 1 `G>C` and base 3 `T>A` gives `CAA` = Gln → single `p.(Asp2Gln)`. This is
    /// exactly the case DNA-level coalescing cannot reach — the fix is codon-level.
    #[test]
    fn project_cis_intron_split_codon_combines_to_single_missense() {
        let (projector, provider) = make_intron_split_codon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.4 = g.1003 (exon 1, ref G), c.6 = g.1102 (exon 2, ref T).
        let v1 = crate::parse_hgvs("chr1:g.1003G>C").expect("v1 parse");
        let v2 = crate::parse_hgvs("chr1:g.1102T>A").expect("v2 parse");
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![v1, v2]));
        let proj = vp
            .project_variant(&allele, "NM_SPLIT.1")
            .expect("projection should succeed");
        // The coding members stay split (different exons, ~100 bp apart): confirm
        // the fix operates codon-level, not via a coding-axis delins coalesce.
        let coding = proj.coding.as_ref().expect("coding present").to_string();
        assert!(
            coding.contains("c.[4G>C;6T>A]"),
            "coding members must stay split across the intron, got {coding}"
        );
        let protein = proj.protein.expect("protein present").to_string();
        assert_eq!(protein, "NP_SPLIT.1:p.(Asp2Gln)");
    }

    /// The exon guard covers **every** candidate pair, not just the first one.
    ///
    /// `merge::apply_coding_codon_exception` walks the whole piece list and
    /// merges each qualifying pair; the projector's guard is what decides
    /// whether that merge may run at all. So a coding allele carrying two
    /// gap-of-one same-codon pairs — the first inside exon 1, the second
    /// straddling the intron — must be declined outright, or the second pair is
    /// merged across the junction with nothing having checked it.
    ///
    /// That is the question `project_cis_intron_split_codon_combines_to_single_missense`
    /// already answers the other way for a single pair: an intron-split codon
    /// combines at the **protein** level and stays split on `c.`. Merging it on
    /// `c.` here would contradict that pin for the same geometry, reached only
    /// because a different pair happened to be first in the allele.
    #[test]
    fn a_second_candidate_pair_crossing_an_exon_junction_declines_the_whole_merge() {
        let (projector, provider) = make_two_pair_split_codon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.4 = g.1003 (ref G) and c.6 = g.1005 (ref T) are codon 2, both in
        // exon 1. c.10 = g.1009 (ref G, last base of exon 1) and c.12 = g.1101
        // (ref T, exon 2) are codon 4, split by the intron.
        let members = [
            "chr1:g.1003G>C",
            "chr1:g.1005T>A",
            "chr1:g.1009G>C",
            "chr1:g.1101T>A",
        ]
        .iter()
        .map(|s| crate::parse_hgvs(s).expect("member parses"))
        .collect::<Vec<_>>();
        let allele = HgvsVariant::Allele(AlleleVariant::cis(members));
        let proj = vp
            .project_variant(&allele, "NM_SPLIT2.1")
            .expect("projection should succeed");
        let coding = proj.coding.as_ref().expect("coding present").to_string();
        assert!(
            coding.contains("c.[4G>C;6T>A;10G>C;12T>A]"),
            "no pair may merge while one of them crosses the exon junction, got {coding}"
        );
    }

    /// The enumeration is narrower than what the re-normalization merges, so an
    /// `all()` over it cannot be the authorization.
    ///
    /// [`super::codon_exception::coding_codon_pairs`] enumerates only pairs of
    /// **lone single-base** `c.` substitutions. The re-normalization is a whole
    /// `normalize` call, so every merge rule in it runs — including the
    /// separation-**zero** adjacency merge
    /// (`delins-adjacent-members-when-both-consume-reference`), which that
    /// predicate does not look at at all.
    ///
    /// Here `c.11_14delinsCAAC` sits flush against `c.10G>C` on the coding axis,
    /// while `c.10` ends exon 1 and `c.11` opens exon 2 — the two are ~91 bases
    /// apart on the genome and their genomic spelling stays split. The only
    /// enumerated pair is `(4, 6)`, wholly inside exon 1, so the `all()` passed
    /// and the merge ran unchecked. Measured either side, same geometry and
    /// opposite answers:
    ///
    /// ```text
    /// without the (4,6) pair  ->  c.[10G>C;11_14delinsCAAC]     (declined: no trigger)
    /// with it                 ->  c.[4_6delinsCAA;10_14delinsCCAAC]
    /// ```
    ///
    /// A junction-crossing merge decided by whether an *unrelated* pair
    /// elsewhere in the allele happened to be enumerable is the same outcome
    /// [`Self::a_second_candidate_pair_crossing_an_exon_junction_declines_the_whole_merge`]
    /// exists to prevent, reached through a shape it does not cover. The whole
    /// merge is therefore declined, which costs the legitimate `(4, 6)` merge —
    /// the conservative direction this rule already takes.
    #[test]
    fn an_unenumerated_merge_crossing_an_exon_junction_declines_the_whole_merge() {
        let (projector, provider) = make_two_pair_split_codon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.4 = g.1003 (ref G) and c.6 = g.1005 (ref T) are codon 2, both in
        // exon 1 — the pair the enumeration DOES see. c.10 = g.1009 is the last
        // base of exon 1; c.11_14 = g.1100_1103 opens exon 2.
        let members = [
            "chr1:g.1003G>C",
            "chr1:g.1005T>A",
            "chr1:g.1009G>C",
            "chr1:g.1100_1103delinsCAAC",
        ]
        .iter()
        .map(|s| crate::parse_hgvs(s).expect("member parses"))
        .collect::<Vec<_>>();
        let allele = HgvsVariant::Allele(AlleleVariant::cis(members));
        let proj = vp
            .project_variant(&allele, "NM_SPLIT2.1")
            .expect("projection should succeed");
        let coding = proj.coding.as_ref().expect("coding present").to_string();
        assert!(
            coding.contains("c.[4G>C;6T>A;10G>C;11_14delinsCAAC]"),
            "a merge the enumeration cannot see must not cross the exon \
             junction, got {coding}"
        );

        // The same allele without the enumerable pair takes no merge at all, so
        // the geometry alone does not decide it — the trigger did.
        let untriggered = [
            crate::parse_hgvs("chr1:g.1009G>C").expect("member parses"),
            crate::parse_hgvs("chr1:g.1100_1103delinsCAAC").expect("member parses"),
        ];
        let proj = vp
            .project_variant(
                &HgvsVariant::Allele(AlleleVariant::cis(untriggered.to_vec())),
                "NM_SPLIT2.1",
            )
            .expect("projection should succeed");
        let coding = proj.coding.as_ref().expect("coding present").to_string();
        assert!(
            coding.contains("c.[10G>C;11_14delinsCAAC]"),
            "control: with no enumerable pair the merge never runs, got {coding}"
        );
    }

    /// Build a bare plus-strand coding [`Transcript`] with the given CDS sequence
    /// (CDS spanning the whole sequence, no UTRs) for unit-testing the pure
    /// codon-level combiner.
    fn tx_with_cds_seq(id: &str, seq: &str) -> Transcript {
        Transcript {
            cds_start_incomplete: false,
            id: id.to_string(),
            gene_symbol: None,
            strand: TxStrand::Plus,
            sequence: Some(seq.to_string()),
            cds_start: Some(1),
            cds_end: Some(seq.len() as u64),
            exons: vec![Exon::new(1, 1, seq.len() as u64)],
            chromosome: None,
            genomic_start: None,
            genomic_end: None,
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        }
    }

    fn combine_by_codon_str(
        seq: &str,
        members: &[(i64, crate::hgvs::edit::Base)],
    ) -> Option<String> {
        let tx = tx_with_cds_seq("NM_X.1", seq);
        combine_cis_substitutions_by_codon(&tx, members, "NP_X.1").map(|v| v.to_string())
    }

    /// #1076 (unit): two subs in one codon translate on the combined codon.
    /// `CDS ATGGATTATTAA`, codon 2 `GAT` (Asp); `c.4G>C` + `c.6T>A` → `CAA` = Gln.
    #[test]
    fn combine_by_codon_same_codon_missense() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGGATTATTAA", &[(4, Base::C), (6, Base::A)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Asp2Gln)"));
    }

    /// #1076 (unit): combined codon can be a stop → nonsense substitution.
    /// codon 2 `GAT`; `c.4G>T` + `c.6T>A` → `TAA` = Ter → `p.(Asp2Ter)`.
    #[test]
    fn combine_by_codon_same_codon_nonsense() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGGATTATTAA", &[(4, Base::T), (6, Base::A)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Asp2Ter)"));
    }

    /// #1076 (unit): a combined codon that stays the same amino acid is silent →
    /// `p.(Arg2=)`. codon 2 `CGA` (Arg); `c.4C>A` + `c.6A>G` → `AGG` = Arg.
    #[test]
    fn combine_by_codon_same_codon_synonymous() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGCGATAA", &[(4, Base::A), (6, Base::G)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Arg2=)"));
    }

    /// #1099 (unit): consecutive silent codons on the CODON-LEVEL path render as
    /// one range identity. CDS `ATGCGACGCTAA`; `c.6A>G` (`CGA`→`CGG`, Arg) and
    /// `c.9C>T` (`CGC`→`CGT`, Arg) rewrite codons 2 and 3, both silent.
    #[test]
    fn combine_by_codon_consecutive_silent_codons_form_a_range() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGCGACGCTAA", &[(6, Base::G), (9, Base::T)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Arg2_Arg3=)"));
    }

    /// #1099 (unit): silent codons separated by an untouched codon stay
    /// individual and are bracketed, on the codon-level path as on the
    /// residue-level one. CDS `ATGCGATGGCGCTAA` (Met-Arg-Trp-Arg-Ter): `c.6A>G`
    /// rewrites codon 2 and `c.12C>T` rewrites codon 4; codon 3 (`TGG`, Trp) is
    /// untouched.
    #[test]
    fn combine_by_codon_separated_silent_codons_are_bracketed() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGCGATGGCGCTAA", &[(6, Base::G), (12, Base::T)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.[(Arg2=);(Arg4=)]"));
    }

    /// #1099 (unit): a member whose alternative base equals the reference
    /// rewrites no triplet, so it contributes no codon. This is the codon-level
    /// twin of `combine_by_residue_ignores_a_member_that_rewrites_nothing`, and
    /// the direct test of the `alt_codon != ref_codon` derivation: keying off
    /// `by_codon` membership instead would wrongly name codon 3.
    #[test]
    fn combine_by_codon_ignores_a_member_that_rewrites_nothing() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGCGACGCTAA", &[(6, Base::G), (9, Base::C)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Arg2=)"));
    }

    /// #1076 (unit): substitutions in ADJACENT codons combine to one delins, not a
    /// bracketed list (delins.md). codon 2 `GAT`→`TAT` (Asp2Tyr), codon 3
    /// `TAT`→`TGT` (Tyr3Cys); `c.4G>T` + `c.8A>G` → `p.(Asp2_Tyr3delinsTyrCys)`.
    #[test]
    fn combine_by_codon_adjacent_codons_form_delins() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGGATTATTGCTAA", &[(4, Base::T), (8, Base::G)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Asp2_Tyr3delinsTyrCys)"));
    }

    /// #1076 (unit): substitutions in codons SEPARATED by an unchanged residue
    /// stay individual (bracketed), not a delins. codon 2 `GAT`→`TAT` (Asp2Tyr),
    /// codon 4 `TGC`→`TAC` (Cys4Tyr), codon 3 unchanged; `c.4G>T` + `c.11G>A`.
    #[test]
    fn combine_by_codon_separated_codons_stay_bracketed() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGGATTATTGCTAA", &[(4, Base::T), (11, Base::A)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.[(Asp2Tyr);(Cys4Tyr)]"));
    }

    /// #1905 (unit): a combined codon that becomes a terminator suppresses every
    /// downstream residue, because nothing is translated past a stop codon
    /// (`frameshift.md:22`). Here codon 2 `GAT`→`TAA` (Asp2Ter) via `c.4G>T` +
    /// `c.6T>A`, and codon 3 `TAT`→`AAT` (Tyr3Asn) via `c.7T>A`. The naive
    /// combined-codon walk names both — `p.(Asp2_Tyr3delinsTerAsn)`, a delins
    /// naming Asn3 past the Ter the same change introduces — but the correct
    /// consequence is the nonsense substitution `p.(Asp2Ter)`.
    ///
    /// Asserted at this arm (unit-level) rather than through `project_variant`
    /// because the public projector normalizes same-codon substitutions before
    /// they reach this path: two adjacent subs coalesce to a `delins` and a
    /// separated sub takes the residue-level combiner
    /// (`combine_cis_members_by_residue`), which already builds the
    /// terminator-moved product (#1899). This
    /// arm is reached with raw single-base subs only where DNA-level coalescing
    /// cannot — e.g. a codon split across an intron — so the invariant "no residue
    /// past an introduced terminator" is pinned here, on the function that owns it.
    #[test]
    fn combine_by_codon_drops_residues_past_an_introduced_terminator() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str(
            "ATGGATTATTGCTAA",
            &[(4, Base::T), (6, Base::A), (7, Base::A)],
        );
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Asp2Ter)"));
    }

    /// #1905 (unit): the same suppression when the downstream change sits in a
    /// codon SEPARATED from the terminator by an unchanged residue — the naive
    /// walk brackets it as `p.[(Asp2Ter);(Cys4Tyr)]`, naming Cys4 past the Ter.
    /// codon 2 `GAT`→`TAA` (Asp2Ter) via `c.4G>T` + `c.6T>A`, codon 4 `TGC`→`TAC`
    /// (Cys4Tyr) via `c.11G>A`, codon 3 unchanged.
    #[test]
    fn combine_by_codon_drops_separated_residue_past_an_introduced_terminator() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str(
            "ATGGATTATTGCTAA",
            &[(4, Base::T), (6, Base::A), (11, Base::A)],
        );
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Asp2Ter)"));
    }

    /// #1905 (unit): a residue changed 5' of the introduced terminator is KEPT —
    /// truncation drops only what lies past the stop, never a residue before it.
    /// codon 2 `GAT`→`AAT` (Asp2Asn) via `c.4G>A`, codon 3 `TAT`→`TAA` (Tyr3Ter)
    /// via `c.9T>A`; the stop is the 3'-most changed residue, so the whole
    /// missense-then-nonsense run survives as `p.(Asp2_Tyr3delinsAsnTer)`. Guards
    /// against an over-eager `truncate` that would also swallow the 5' change.
    #[test]
    fn combine_by_codon_keeps_a_change_before_an_introduced_terminator() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGGATTATTGCTAA", &[(4, Base::A), (9, Base::A)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Asp2_Tyr3delinsAsnTer)"));
    }

    /// #1076 (unit): a same-codon group that stays synonymous drops out while a
    /// separate changed codon is still reported — the synonymous residue is
    /// unchanged context, not a bracket member. codon 2 `CGA`→`AGG` (Arg, silent)
    /// via `c.4C>A`+`c.6A>G`; codon 3 `TAA`? no — use a sequence with a real
    /// codon 3. `CDS ATGCGATGGTAA` (Met-Arg-Trp-Stop): codon 3 `TGG`→`TGT` (Cys)
    /// via `c.9G>T`. Result: only `p.(Trp3Cys)`.
    #[test]
    fn combine_by_codon_synonymous_group_drops_leaving_single() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGCGATGGTAA", &[(4, Base::A), (6, Base::G), (9, Base::T)]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Trp3Cys)"));
    }

    /// #1076 (unit): fewer than two members is out of scope (defer to caller).
    #[test]
    fn combine_by_codon_single_member_returns_none() {
        use crate::hgvs::edit::Base;
        let s = combine_by_codon_str("ATGGATTATTAA", &[(4, Base::C)]);
        assert_eq!(s, None);
    }

    /// Literal `delins` edit over `[lo, hi]` replacing it with `alt`.
    fn delins_edit(alt: &str) -> NaEdit {
        use crate::hgvs::edit::{Base, InsertedSequence, Sequence};
        NaEdit::Delins {
            sequence: InsertedSequence::Literal(Sequence::new(
                alt.chars()
                    .map(|c| Base::from_char(c).expect("ACGT literal"))
                    .collect(),
            )),
            deleted: None,
            deleted_length: None,
            substitution_reference: None,
        }
    }

    /// Run the residue-level in-cis combiner over `seq` (the whole sequence is
    /// the CDS) with `(lo, hi, replacement)` members.
    fn combine_by_residue_str(seq: &str, members: &[(i64, i64, &str)]) -> Option<String> {
        let tx = tx_with_cds_seq("NM_X.1", seq);
        let bundle = RefProteinBundle::from_transcript(&tx).expect("ref bundle");
        let edits: Vec<NaEdit> = members.iter().map(|(_, _, alt)| delins_edit(alt)).collect();
        let spans: Vec<(i64, i64, &NaEdit)> = members
            .iter()
            .zip(edits.iter())
            .map(|((lo, hi, _), edit)| (*lo, *hi, edit))
            .collect();
        // `TerminatorMoved` is deliberately rendered as a readable sentinel
        // rather than folded into `None`: it is not a decline, and a test that
        // reaches it should fail saying so instead of silently reading as "this
        // path declined".
        match combine_cis_members_by_residue(&tx, &bundle, &spans, "NP_X.1") {
            CisResidueRendering::Rendered(v) => Some(v.to_string()),
            CisResidueRendering::TerminatorMoved => {
                Some("<terminator moved: build the combined product>".to_string())
            }
            CisResidueRendering::Declined => None,
        }
    }

    /// #1079 (unit): the reported shape — a decomposed `delins` whose members
    /// touch a shared residue. CDS `ATGGATTATTGCTAA` (Met-Asp-Tyr-Cys-Ter);
    /// members `c.4G>C` (inside codon 2) and `c.6_8delinsAGC` (spanning codons 2
    /// and 3) give the combined CDS `ATG CAA GCT TGC TAA` = Met-Gln-Ala-Cys-Ter.
    /// Both residues are read off the *combined* CDS, never from per-member
    /// predictions against the reference codon.
    #[test]
    fn combine_by_residue_shared_residue_forms_one_delins() {
        let s = combine_by_residue_str("ATGGATTATTGCTAA", &[(4, 4, "C"), (6, 8, "AGC")]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Asp2_Tyr3delinsGlnAla)"));
    }

    /// #1079 (unit): when only ONE residue ends up changed — the other member is
    /// silent — the consequence is a plain substitution, not a delins spanning
    /// the unchanged residue (substitution.md). CDS `ATGCGATGGTAA`
    /// (Met-Arg-Trp-Ter); `c.6A>G` is silent (`CGA`→`CGG`, still Arg) and
    /// `c.9G>T` changes `TGG`→`TGT` (Cys).
    #[test]
    fn combine_by_residue_silent_member_drops_out() {
        let s = combine_by_residue_str("ATGCGATGGTAA", &[(6, 6, "G"), (9, 9, "T")]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Trp3Cys)"));
    }

    /// #1099 (unit): an all-silent combination names **every** codon it rewrote,
    /// grouped into runs — not the 5'-most touched residue alone, which is what
    /// #1079 originally emitted and what this issue was filed on. CDS
    /// `ATGCGACGCTAA`: `c.6A>G` (`CGA`→`CGG`, Arg) rewrites codon 2 and `c.9C>T`
    /// (`CGC`→`CGT`, Arg) rewrites codon 3; both are silent and consecutive, so
    /// they render as one range identity (`DNA/other.md:29-37`).
    #[test]
    fn combine_by_residue_all_silent_names_every_rewritten_codon() {
        let s = combine_by_residue_str("ATGCGACGCTAA", &[(6, 6, "G"), (9, 9, "T")]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Arg2_Arg3=)"));
    }

    /// #1099 (unit): a member whose alternative base equals the reference
    /// rewrites no triplet, so it contributes no codon — the discriminator
    /// against deriving the affected set from member spans or `by_codon`
    /// membership. Same CDS as above; `c.9C>C` leaves codon 3 byte-identical, so
    /// only codon 2 is named.
    #[test]
    fn combine_by_residue_ignores_a_member_that_rewrites_nothing() {
        let s = combine_by_residue_str("ATGCGACGCTAA", &[(6, 6, "G"), (9, 9, "C")]);
        assert_eq!(s.as_deref(), Some("NP_X.1:p.(Arg2=)"));
    }

    /// #1079 (unit): residues separated by an UNCHANGED residue are described
    /// individually (delins.md), so the combiner declines and the caller keeps
    /// its existing bracketed allele. CDS `ATGGATTATTGCTAA`: codon 2 `GAT`→`TAT`
    /// and codon 4 `TGC`→`TAC`, codon 3 untouched.
    #[test]
    fn combine_by_residue_separated_residues_decline() {
        let s = combine_by_residue_str("ATGGATTATTGCTAA", &[(4, 4, "T"), (11, 11, "A")]);
        assert_eq!(s, None);
    }

    /// #1079 (unit): a length-changing combination is out of scope — the in-frame
    /// indel path (`try_project_cis_combined`) owns those forms.
    #[test]
    fn combine_by_residue_length_change_declines() {
        let s = combine_by_residue_str("ATGGATTATTGCTAA", &[(4, 6, ""), (8, 8, "G")]);
        assert_eq!(s, None);
    }

    /// #1079 (unit): overlapping members are contradictory in cis (two alts on one
    /// molecule) and a single member has nothing to combine — both decline.
    #[test]
    fn combine_by_residue_overlap_and_single_member_decline() {
        assert_eq!(
            combine_by_residue_str("ATGGATTATTGCTAA", &[(4, 6, "CAT"), (5, 5, "G")]),
            None
        );
        assert_eq!(
            combine_by_residue_str("ATGGATTATTGCTAA", &[(4, 4, "C")]),
            None
        );
    }

    /// #1588: a cis allele whose members compose to a **net frameshift** has a
    /// computable protein consequence, and it must be the same one the
    /// single-member spelling of that identical sequence change gets. Ferro used
    /// to answer `p.?` here (#855) purely because the allele had more than one
    /// member, which made the protein axis a function of member arity rather
    /// than of the sequence.
    ///
    /// `NM_SEP.1` CDS is `ATGGATTATTGCTAA` (Met-Asp-Tyr-Cys-Ter). The two
    /// spellings below both denote `ATGTATTATTCTAA`:
    /// - `c.[4G>T;11del]` — NON-adjacent members, so normalization does not merge
    ///   them and the cis-allele path is what answers;
    /// - `c.4_12delinsTATTATTC` — the same nine reference bases replaced wholesale.
    ///
    /// **This is a same-path pin, NOT an equivalence proof — measured, do not
    /// read the equality assertions below as comparing two implementations.**
    /// `project_variant` normalizes before projecting, and the delins re-partitions
    /// straight back into `c.[4G>T;11del]`: probed, both sides report
    /// `single.coding == multi.coding == "NM_SEP.1:c.[4G>T;11del]"`. The two
    /// `assert_eq!`s are therefore self-comparisons, and only the pinned strings
    /// do work here. That is unavoidable at this layer rather than a defect in the
    /// test — any single delins denoting this sequence normalizes to the same two
    /// members — so the genuine cross-implementation equivalence is asserted at
    /// the builder seam instead, by
    /// `cis_combined_frameshift_arm_matches_the_single_member_builder` and
    /// `cis_combined_frameshift_stopping_in_the_3utr_matches_the_single_member_builder`
    /// in `protein::indel`. The equalities are kept because they cost nothing and
    /// would catch the two sides diverging if normalization ever stopped
    /// re-partitioning.
    ///
    /// The pinned terminus is `Ter?` because `NM_SEP.1` has `cds_end == 15 ==
    /// sequence.len()` — there is **no 3'UTR at all**, so the read-through scan
    /// has nothing to read and no downstream stop exists (`frameshift.md:44`).
    ///
    /// Adjudicated-correct, authority `protein/frameshift.md:24`: "the
    /// (predicted) amino acid changes of additional variants on the same allele
    /// (in cis) downstream of the frameshift are not described unless they change
    /// the amino acid sequence or length of the shifted reading frame". The spec
    /// names this exact shape and prescribes one description of the shifted
    /// product — not a whole-protein unknown.
    #[test]
    fn project_cis_net_frameshift_agrees_with_the_single_member_spelling() {
        use crate::hgvs::edit::{Base, InsertedSequence, NaEdit, Sequence};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let sub = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::G,
                    alternative: Base::T,
                },
            ),
        });
        let del = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(11)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![sub, del]));
        let multi_member = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        let multi_member_protein = multi_member
            .protein
            .expect("an in-cis frameshift allele must report a protein consequence");

        let single_member = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(4), CdsPos::new(12)),
                NaEdit::Delins {
                    sequence: InsertedSequence::Literal(Sequence::new(vec![
                        Base::T,
                        Base::A,
                        Base::T,
                        Base::T,
                        Base::A,
                        Base::T,
                        Base::T,
                        Base::C,
                    ])),
                    deleted: None,
                    deleted_length: None,
                    substitution_reference: None,
                },
            ),
        });
        let single = vp
            .project_variant(&single_member, "NM_SEP.1")
            .expect("projection should succeed");
        let single_protein = single
            .protein
            .expect("a single-member frameshift must report a protein consequence");

        assert_eq!(
            format!("{multi_member_protein}"),
            format!("{single_protein}"),
            "the same sequence change must get the same protein consequence \
             whether it is spelled as one member or as two"
        );
        assert_eq!(
            format!("{multi_member_protein}"),
            "NP_SEP.1:p.(Asp2TyrfsTer?)"
        );
        // The flag is part of the same arity-independence invariant: both
        // spellings derive it from the consequence they built, so neither may
        // read it off the number of members.
        assert_eq!(
            multi_member.is_frameshift, single.is_frameshift,
            "the two spellings must also agree on the frameshift flag"
        );
        assert!(multi_member.is_frameshift, "net -1 over the members");
    }

    /// #1070: an in-cis compound whose members individually shift the frame but
    /// together net to an in-frame length is NOT a frameshift. On one molecule
    /// the members' frame shifts compose: `c.[4del;11_12del]` is −1 then −2 =
    /// −3 ≡ 0 (mod 3), so the reading frame is restored before the stop and
    /// translation reaches the reference stop. Aggregation must be phase-aware —
    /// cis judges the cumulative net frame, not the per-member OR — so the flag
    /// is `false` and the protein consequence is a bounded in-frame form, never
    /// the `p.?` (#855) frameshift collapse. CDS = "ATGGATTATTGCTAA".
    #[test]
    fn project_cis_net_in_frame_allele_is_not_frameshift() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let del1 = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let del2 = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(11), CdsPos::new(12)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![del1, del2]));
        let proj = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        assert!(
            !proj.is_frameshift,
            "cis members netting to −3 restore the frame → not a frameshift"
        );
        let protein = proj
            .protein
            .expect("an in-frame cis allele must report a protein consequence");
        // Combined mutated CDS = "ATGATTATTTAA" (delete c.4=G, c.11_12=GC) →
        // Met-Ile-Ile-Ter; vs ref Met-Asp-Tyr-Cys → a single bounded in-frame
        // delins of Asp2..Cys4 by IleIle. Must be neither `fs` nor `p.?`.
        let rendered = format!("{protein}");
        assert_eq!(rendered, "NP_SEP.1:p.(Asp2_Cys4delinsIleIle)");
        assert!(!rendered.contains("fs"), "must not be a frameshift form");
    }

    /// #1070: the SAME two edits in *trans* (`c.[4del];[11_12del]`) are on
    /// different molecules, so each haplotype independently frameshifts (−1 and
    /// −2). Phase-aware aggregation keeps the per-member OR for trans, so the
    /// allele flag is `true`. This is the counterpart to the cis test above —
    /// the phase split is what distinguishes the two.
    #[test]
    fn project_trans_net_shifting_allele_is_frameshift() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let del1 = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let del2 = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(11), CdsPos::new(12)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::trans(vec![del1, del2]));
        let proj = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        assert!(
            proj.is_frameshift,
            "trans members on different molecules each frameshift independently"
        );
    }

    // ── #1070 test helpers ────────────────────────────────────────────────────

    fn cds_del(acc: &str, lo: i64, hi: i64) -> HgvsVariant {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        HgvsVariant::Cds(CdsVariant {
            accession: parse_accession(acc),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(lo), CdsPos::new(hi)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        })
    }

    /// #1070 / delins.md:21: two in-cis deletions that are each individually
    /// in-frame (`c.[4_6del;10_12del]`, −3 and −3) and separated by unchanged
    /// residues must NOT be merged into one delins — neither member frameshifts,
    /// so the combined-translation gate is never entered and they stay on the
    /// existing bracketed/individual path. `!is_frameshift`.
    #[test]
    fn project_cis_separated_inframe_deletions_stay_individual() {
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![
            cds_del("NM_SEP.1", 4, 6),
            cds_del("NM_SEP.1", 10, 12),
        ]));
        let proj = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        assert!(!proj.is_frameshift, "each member is individually in-frame");
        // Stays a bracketed/individual form (each an in-frame codon deletion),
        // NOT merged into a single delins (delins.md:21).
        assert_eq!(
            format!("{}", proj.protein.expect("protein expected")),
            "NP_SEP.1:p.[(Asp2del);(Cys4del)]"
        );
    }

    /// #1070: overlapping cis members that individually frameshift
    /// (`c.[4del;4_5del]`, −1 and −2, net −3) hit the overlap guard in
    /// `try_project_cis_combined` → `Err` → conservative fallback. The
    /// flag is decoupled from protein-buildability: base net%3 (`−3 → false`),
    /// protein `p.?`. No panic.
    #[test]
    fn project_cis_overlapping_frameshift_members_fall_back() {
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![
            cds_del("NM_SEP.1", 4, 4),
            cds_del("NM_SEP.1", 4, 5),
        ]));
        let proj = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        assert!(
            !proj.is_frameshift,
            "overlap fallback uses the base net%3 flag (−3 → not frameshift), not any()"
        );
        assert_eq!(
            format!("{}", proj.protein.expect("protein")),
            "NP_SEP.1:p.?"
        );
    }

    /// #1070: a cis pair with an **insertion** member netting in-frame with a
    /// deletion (`c.[4del;6_7insGGGG]`, −1 and +4, net +3) exercises the
    /// insertion-anchor collapse in the combined build. `!is_frameshift`, and a
    /// single bounded in-frame consequence.
    ///
    /// The protein expectation moved with #1235's `dup` typing — see the
    /// comments at the assertions. The `!is_frameshift` half, which is what
    /// #1070 is about, did not.
    #[test]
    fn project_cis_insertion_member_nets_in_frame() {
        use crate::hgvs::edit::{Base, InsertedSequence, NaEdit, Sequence};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let del = cds_del("NM_SEP.1", 4, 4);
        let ins = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(6), CdsPos::new(7)),
                NaEdit::Insertion {
                    sequence: InsertedSequence::Literal(Sequence::new(vec![
                        Base::G,
                        Base::G,
                        Base::G,
                        Base::G,
                    ])),
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![del, ins]));
        let proj = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        // #1070's load-bearing property, and it is unmoved: net +3 restores the
        // frame however the allele is spelled.
        assert!(!proj.is_frameshift, "net +3 restores the frame");
        // Asserted so the protein expectation below cannot be read without the
        // nucleotide form that produces it. `ATGGATTATTGCTAA` →
        // `ATGATGGGGTATTGCTAA` has a *single-gap* explanation of the same weight
        // as the input's two-gap one (five changed columns either way), and the
        // sequence-first pass takes it. It partitions the trimmed block
        // `GAT -> ATGGGG` into an insertion and a two-base replacement one
        // unchanged base apart, and `general.md:35` then merges them: `c.4`,
        // `c.5` and `c.6` are one codon, so this is exactly "two variants
        // separated by one nucleotide, together affecting one amino acid".
        //
        // It used to read `c.[1_3dup;5_6delinsGG]`, before
        // `coalesce_coding_frame_separation` applied that exception on the live
        // path. That split is the reason the protein expectation below moved
        // twice: it reached the initiation codon, which forced `p.(Met1?)` for a
        // variant whose 5'-most changed base is `c.4`.
        //
        // #1835 — RE-PINNED BY THE PARTITION DEFAULT FLIP, to
        // `c.[4del;6_7insGGGG]`.
        //
        // The paragraph above explains the merge by `general.md:35`: the
        // sequence-first pass partitioned the trimmed block into an insertion and
        // a two-base replacement ONE unchanged base apart, and `c.4`/`c.5`/`c.6`
        // being one codon made that "two variants separated by one nucleotide,
        // together affecting one amino acid". The default arm derives a different
        // partition — a deletion at `c.4` and an insertion at the junction 6|7 —
        // whose members are TWO unchanged bases apart (`c.5` and `c.6`).
        // `general.md:35`'s precondition is a separation of exactly one, so the
        // exception no longer reaches this block and `general.md:34` describes the
        // members individually.
        //
        // So the merge did not stop being licensed; the shape it was licensed for
        // stopped being the shape that is derived.
        // `separation-is-a-property-of-the-spelling-not-of-the-variant` (decided)
        // is what says the separation is read off the re-derived partition rather
        // than off the input.
        //
        // The harm the paragraph above names is NOT reintroduced. That harm was a
        // partition walking a change onto the initiation codon and then reporting
        // the start as unpredictable; the answer here reaches `c.4` at the 5'-most
        // and touches nothing in `c.1_3`, so `affects_init` stays false and the
        // protein consequence stays computable — both asserted immediately below.
        //
        // **The protein string does not move at all**: it is still
        // `NP_SEP.1:p.(Asp2delinsMetGly)`, byte-identical across the flip. So this
        // row moves a nucleotide representation and no consequence, which is the
        // outcome `delins.md:47`'s protein-level ground actually cares about and
        // is the reason this re-pin costs a downstream consumer nothing beyond the
        // `c.` string itself.
        assert_eq!(
            format!("{}", proj.coding.as_ref().expect("coding expected")),
            "NM_SEP.1:c.[4del;6_7insGGGG]"
        );
        // The 5'-most base this variant changes is `c.4`, so the initiation
        // codon is untouched and the consequence is the bounded in-frame one:
        // codon 2 (`Asp`) replaced by `Met` and `Gly`.
        //
        // This assertion has moved twice, and the second move undoes the first.
        // While the derivation split the block into `c.[1_3dup;5_6delinsGG]` the
        // `dup` reached `c.1_3`, `affects_init` was true, and the report was
        // `p.(Met1?)` — an honest answer *about that description*, since a
        // duplicated `ATG` leaves two in-frame start codons and nothing says
        // which the ribosome uses. But the description was the problem: nothing
        // in `c.[4del;6_7insGGGG]` touches `c.1_3`, and a partition that walks a
        // change onto the initiation codon and then reports the start as
        // unpredictable is `delins.md:47`'s harm exactly — "software tools
        // making incorrect predictions for the consequences on protein level".
        // With `general.md:35` applied on the live path the block stays one
        // member and the consequence is computable again.
        assert!(
            !proj.affects_init,
            "c.4_6delinsATGGGG does not reach the initiation codon"
        );
        assert_eq!(
            format!("{}", proj.protein.expect("protein expected")),
            "NP_SEP.1:p.(Asp2delinsMetGly)"
        );
    }

    /// #1070: a cis member reaching the initiation codon (`c.[2del;8del]`) is
    /// classified Opaque (rule 3) and `cis_init_unknown` wins first — the
    /// combined path is never entered, and the protein is the init-unknown
    /// `p.(Met1?)` on an ATG-start transcript.
    #[test]
    fn project_cis_init_member_wins_over_combined() {
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![
            cds_del("NM_SEP.1", 2, 2),
            cds_del("NM_SEP.1", 8, 8),
        ]));
        let proj = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        assert_eq!(
            format!("{}", proj.protein.expect("protein expected")),
            "NP_SEP.1:p.(Met1?)"
        );
    }

    /// #1070 Finding A: an innocuous pure-intron deletion co-occurring with the
    /// headline in-frame pair must NOT disable the fix. On NM_INTR.1
    /// (CDS `ATGCGCAAAGGGTAACCC`) `c.[4del;7_8del]` is −1 then −2 = −3 (frame
    /// restored); the added deep-intron member `c.10+2_10+4del` is
    /// ProteinIrrelevant (contributes 0, does not block the gate). Result:
    /// `!is_frameshift` and a bounded in-frame delins (not `p.?`).
    #[test]
    fn project_cis_inframe_with_pure_intron_member() {
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        let intron_del = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_INTR.1"),
            gene_symbol: None,
            loc_edit: crate::hgvs::variant::LocEdit::new(
                CdsInterval::new(CdsPos::with_offset(10, 2), CdsPos::with_offset(10, 4)),
                crate::hgvs::edit::NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![
            cds_del("NM_INTR.1", 4, 4),
            cds_del("NM_INTR.1", 7, 8),
            intron_del,
        ]));
        let proj = vp
            .project_variant(&allele, "NM_INTR.1")
            .expect("projection should succeed");
        assert!(
            !proj.is_frameshift,
            "the pure-intron member must not disable the #1070 in-frame fix"
        );
        // c.4del (Arg2 codon CGC) + c.7_8del (Lys3 codon AAA), net −3 →
        // Arg2-Lys3 replaced by a single Ala; pure-intron member ignored.
        assert_eq!(
            format!("{}", proj.protein.expect("protein expected")),
            "NP_INTR.1:p.(Arg2_Lys3delinsAla)"
        );
    }

    /// #1070 B2 / #1588: a cis pair that nets in-frame (`c.[4del;10dup]`, −1 and
    /// +1, net 0) but whose −1 shift hits an *early* stop before the +1 restores
    /// the frame is NOT an in-frame delins. `net%3 == 0` alone would wrongly call
    /// it in-frame; the combined translation detects the shifted-window stop
    /// (`stop_base < window_end`) and takes the `Frameshift` arm. On NM_FSSTOP.1
    /// (CDS `ATGGTAAAAGGGCCCTAA`) the combined product is `ATGTAA…` = Met-Ter, so
    /// the first changed residue is itself the terminator — which
    /// `frameshift.md:22` forbids spelling `fsTer1` and requires as the nonsense
    /// substitution `p.(Val2Ter)`.
    ///
    /// That is the case where taking the `Frameshift` arm does **not** imply a
    /// frameshift *consequence*, so this is also the regression guard for reading
    /// `is_frameshift` off the built consequence rather than off the arm.
    ///
    /// # The divergence this used to pin is CLOSED, and the pin is what closed it
    ///
    /// The single-variant spelling of the identical sequence change
    /// (`c.4_12delinsTAAAAGGGG`) is projected here too. This test used to assert
    /// the two were **not** byte-identical, because measured they were not: the
    /// projector normalizes first, and the pair fell through to the per-member
    /// bracket `p.[(Val2Ter);(Lys3=)]` — naming a silent residue **downstream of
    /// a terminator the pair itself introduces**. `Lys3` is not translated in a
    /// product that stops at residue 2, so the bracket described a protein that
    /// does not exist. That was a defect on `main`, pinned here as a divergence
    /// precisely so a fix would have to come past this test rather than change
    /// one side silently. It has — and **two separate changes each close it, for
    /// different reasons**, which a later reader removing one of them needs to
    /// know.
    ///
    /// **The dispatch fix (#1616) is the one that addresses the defect.**
    /// `combined_cis_residue_changes` reported "the combined protein changes
    /// length" as the same `None` as every other decline, and the caller's
    /// decline path is to describe the members separately. It now reports
    /// `CisResidueOutcome::TerminatorMoved`, which routes to
    /// `try_project_cis_combined` — the same builder the net-frameshift arm above
    /// uses, and the one `cis_combined_frameshift_arm_matches_the_single_member_builder`
    /// (`protein::indel`) already pinned as agreeing with the single-member
    /// builder. Both routes land on `frameshift.md:22`'s required nonsense
    /// substitution.
    ///
    /// **The partition default flip (#1835) only removes one route INTO the
    /// defect.** It re-derives the block instead of cutting it into three
    /// isolated substitutions, so this input no longer reaches the
    /// substitution-combination path at all. That makes the two spellings agree
    /// even without the dispatch fix — but it repairs nothing, because any other
    /// input still reaching the broken arm would still get a bracket naming a
    /// residue past its own terminator. Do not read the flip as having made the
    /// dispatch fix redundant.
    ///
    /// Why it surfaced on the cis pair only after #1616: with the input-relative
    /// weight bound in place, `c.[4del;10dup]` was refused re-derivation and kept
    /// its authored members, which took the net-frameshift arm and answered
    /// `p.(Val2Ter)` correctly. Deleting that bound converged the two spellings
    /// on one DNA description — which is the point — and that description reached
    /// the broken dispatch arm.
    #[test]
    fn project_cis_net_in_frame_but_mid_shift_stop_takes_the_frameshift_arm() {
        use crate::hgvs::edit::{Base, InsertedSequence, NaEdit, Sequence};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_frameshift_stop_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let dup = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_FSSTOP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(10)),
                NaEdit::Duplication {
                    sequence: None,
                    length: None,
                    uncertain_extent: None,
                },
            ),
        });
        let allele =
            HgvsVariant::Allele(AlleleVariant::cis(vec![cds_del("NM_FSSTOP.1", 4, 4), dup]));
        let proj = vp
            .project_variant(&allele, "NM_FSSTOP.1")
            .expect("projection should succeed");

        // The single-variant spelling of the identical sequence change:
        // `c.4_12delinsTAAAAGGGG` replaces `GTAAAAGGG` with `TAAAAGGGG`, giving
        // the same `ATGTAAAAGGGGCCCTAA` the two members compose to.
        let single_member = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_FSSTOP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(4), CdsPos::new(12)),
                NaEdit::Delins {
                    sequence: InsertedSequence::Literal(Sequence::new(vec![
                        Base::T,
                        Base::A,
                        Base::A,
                        Base::A,
                        Base::A,
                        Base::G,
                        Base::G,
                        Base::G,
                        Base::G,
                    ])),
                    deleted: None,
                    deleted_length: None,
                    substitution_reference: None,
                },
            ),
        });
        let single = vp
            .project_variant(&single_member, "NM_FSSTOP.1")
            .expect("projection should succeed");

        // #1588: the consequence is described from the combined product, not
        // collapsed to `p.?`.
        let multi_protein = format!("{}", proj.protein.expect("protein expected"));
        assert_eq!(multi_protein, "NP_FSSTOP.1:p.(Val2Ter)");

        // Closed: the two spellings of one sequence change now get one protein
        // consequence. Closed TWICE OVER and by different mechanisms — the #1616
        // dispatch fix, which repairs the defect, and the #1835 partition
        // default, which stops this particular input reaching it. See the doc
        // comment above before removing either.
        //
        // Asserted as an EQUALITY between the two spellings rather than as two
        // string pins, so a future change that moves them apart fails on the
        // divergence rather than on whichever pin it happened to touch.
        let single_protein = format!("{}", single.protein.expect("protein expected"));
        assert_eq!(single_protein, "NP_FSSTOP.1:p.(Val2Ter)");
        assert_eq!(
            single_protein, multi_protein,
            "the same sequence change must get the same protein consequence \
             whether it is spelled as one member or as two — and neither may be \
             a bracket naming a residue past the terminator the change introduces"
        );

        // `build_frameshift_variant` emitted a NONSENSE substitution here, not a
        // frameshift form, so `is_frameshift` must be `false` — derived from the
        // consequence exactly as the single-member path derives it
        // (`frameshift_flag_from_consequence`). Hardcoding `true` on the
        // `Frameshift` arm made the flag depend on member arity, which is the
        // defect #1588 removes from the protein string.
        assert_eq!(
            proj.is_frameshift, single.is_frameshift,
            "the two spellings must agree on the frameshift flag even where \
             they still disagree on the string"
        );
        assert!(
            !proj.is_frameshift,
            "an immediate stop in the shifted frame is a nonsense substitution, \
             not a frameshift consequence (frameshift.md:22 forbids `fsTer1`)"
        );
    }

    /// #1070 rule-8 catch-all: an exon-boundary member with exactly one offset
    /// endpoint (`c.10_10+2del` on NM_INTR.1) removes intronic bases the
    /// combined CDS splice cannot place, so it is classified Opaque, which blocks the
    /// combined gate. The allele takes the conservative fallback: flag via the
    /// per-member OR and protein `p.?` — NOT a wrong in-frame delins. No panic.
    #[test]
    fn project_cis_exon_boundary_member_forces_fallback() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        let boundary = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_INTR.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(10), CdsPos::with_offset(10, 2)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![
            cds_del("NM_INTR.1", 4, 4),
            cds_del("NM_INTR.1", 7, 8),
            boundary,
        ]));
        let proj = vp
            .project_variant(&allele, "NM_INTR.1")
            .expect("projection should succeed (no panic on the Opaque member)");
        // Opaque member → gate blocked → conservative fallback. The two headline
        // members individually frameshift, so the per-member OR flag is true and
        // the protein collapses to `p.?` (never the in-frame delins).
        assert!(proj.is_frameshift, "Opaque member forces the fallback flag");
        assert_eq!(
            format!("{}", proj.protein.expect("protein expected")),
            "NP_INTR.1:p.?"
        );
    }

    /// #1588 guard: widening the combined gate to net-frameshift alleles must NOT
    /// widen it past an `Opaque` member. `c.[4del;10_10+2del]` on NM_INTR.1 pairs
    /// a plain −1 deletion with an exon-boundary member that removes intronic
    /// bases the combined CDS splice cannot place, so the CDS-frame net is indeterminate and no
    /// combined CDS can be spliced. There is no honest `p.(…fs…)` to emit — the
    /// frame breaks somewhere the classifier cannot locate — so the whole-protein
    /// unknown `p.?` (#855) is still the right answer.
    ///
    /// Scope, so this is not over-read: it is an end-to-end pin, not a guard on
    /// the `!has_opaque` conjunct specifically. An `Opaque` member makes
    /// `cds_frame_net` `None`, so both `net_in_frame` and `net_frameshift` are
    /// already `false` and the gate is closed by the `matches!(…, Some(n) …)`
    /// shape alone — deleting `!has_opaque` would not fail this test. That
    /// redundancy predates this change and is kept as defence in depth.
    #[test]
    fn project_cis_net_frameshift_with_opaque_member_still_collapses_to_unknown() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_intronic_test_data();
        let vp = VariantProjector::new(projector, provider);
        let boundary = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_INTR.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(10), CdsPos::with_offset(10, 2)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![
            cds_del("NM_INTR.1", 4, 4),
            boundary,
        ]));
        let proj = vp
            .project_variant(&allele, "NM_INTR.1")
            .expect("projection should succeed (no panic on the Opaque member)");
        assert!(proj.is_frameshift, "the c.4del member frameshifts");
        assert_eq!(
            format!("{}", proj.protein.expect("protein expected")),
            "NP_INTR.1:p.?",
            "an Opaque member must still collapse to the whole-protein unknown"
        );
    }

    /// #1070 classifier guard: a both-intronic member is `ProteinIrrelevant`
    /// only when it provably spans a single intron; a multi-exon-spanning
    /// intronic deletion (real frame effect) must be `Opaque` so it forces the
    /// conservative fallback instead of being silently ignored in the combined
    /// build.
    #[test]
    fn classify_cis_member_intronic_span() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        // Build a minimal projection carrying just the coding form the classifier
        // reads; the intronic-span endpoints drive the classification.
        let proj_with_del = |lo: CdsPos, hi: CdsPos| VariantProjection {
            genomic: None,
            coding: Some(HgvsVariant::Cds(CdsVariant {
                accession: parse_accession("NM_X.1"),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    CdsInterval::new(lo, hi),
                    NaEdit::Deletion {
                        sequence: None,
                        length: None,
                    },
                ),
            })),
            noncoding: None,
            protein: None,
            rna: None,
            transcript_id: "NM_X.1".to_string(),
            gene_symbol: None,
            is_frameshift: false,
            is_intronic: true,
            is_utr: false,
            affects_init: false,
            normalization_warnings: Vec::new(),
            axis_decline_reasons: AxisDeclineReasons::default(),
        };
        // Multi-exon-spanning: c.5+10_20-10del deletes exon(s) between bases 5 and
        // 20 → Opaque (not ProteinIrrelevant).
        let multi = proj_with_del(CdsPos::with_offset(5, 10), CdsPos::with_offset(20, -10));
        assert!(
            matches!(classify_cis_member(&multi, 60), CisMemberClass::Opaque),
            "multi-exon-spanning intronic deletion must be Opaque"
        );
        // Single intron between consecutive bases 5 and 6 → ProteinIrrelevant.
        let one = proj_with_del(CdsPos::with_offset(5, 10), CdsPos::with_offset(6, -10));
        assert!(
            matches!(
                classify_cis_member(&one, 60),
                CisMemberClass::ProteinIrrelevant
            ),
            "single-intron deletion removes no CDS bases"
        );
        // Same anchor base (one intron) → ProteinIrrelevant.
        let same = proj_with_del(CdsPos::with_offset(5, 10), CdsPos::with_offset(5, 20));
        assert!(matches!(
            classify_cis_member(&same, 60),
            CisMemberClass::ProteinIrrelevant
        ));
    }

    /// #1070 (three-member reconvergence): two frame-restoring members
    /// (`c.4del` −1, `c.6_7insT` +1) followed by an in-frame nonsense delins
    /// (`c.10_12delinsTGA`, codon 4 → stop) must NOT be a frameshift. After the
    /// first two members restore the frame, the delins introduces the stop
    /// **in-frame**, so the cumulative frame phase at the terminating stop is 0.
    /// The bare `stop_base < window_end` proxy mislabels this as a frameshift;
    /// the cumulative-phase walk classifies it in-frame → a bounded `…Ter`
    /// stop-delins, not `p.?`. Combined CDS `ATGATTTATTGACCCGGGTAA` →
    /// Met-Ile-Tyr-Ter.
    #[test]
    fn project_cis_three_member_inframe_nonsense_is_not_frameshift() {
        use crate::hgvs::edit::{Base, InsertedSequence, NaEdit, Sequence};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_three_member_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let ins = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TRIP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(6), CdsPos::new(7)),
                NaEdit::Insertion {
                    sequence: InsertedSequence::Literal(Sequence::new(vec![Base::T])),
                },
            ),
        });
        let delins = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TRIP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(10), CdsPos::new(12)),
                NaEdit::Delins {
                    sequence: InsertedSequence::Literal(Sequence::new(vec![
                        Base::T,
                        Base::G,
                        Base::A,
                    ])),
                    deleted: None,
                    deleted_length: None,
                    substitution_reference: None,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![
            cds_del("NM_TRIP.1", 4, 4),
            ins,
            delins,
        ]));
        let proj = vp
            .project_variant(&allele, "NM_TRIP.1")
            .expect("projection should succeed");
        assert!(
            !proj.is_frameshift,
            "the frame is restored before the in-frame nonsense stop → not a frameshift"
        );
        let rendered = format!("{}", proj.protein.expect("protein expected"));
        // Bounded in-frame consequence ending in a stop; must not be `p.?` and
        // must not be a frameshift (`fs`) form.
        assert!(
            !rendered.contains("fs") && rendered != "NP_TRIP.1:p.?",
            "expected a bounded in-frame stop consequence, got {rendered}"
        );
        assert!(
            rendered.contains("Ter") || rendered.contains('*'),
            "expected a terminating stop in the consequence, got {rendered}"
        );
    }

    /// #855 regression guard (delins.md): two in-cis substitutions SEPARATED by an
    /// unchanged residue stay individual (bracketed), NOT merged into a delins.
    /// CDS "ATGGATTATTGCTAA" = Met-Asp-Tyr-Cys-Stop; `c.[4G>T;11G>A]` makes
    /// Asp2→Tyr and Cys4→Tyr (codons 2 and 4; codon 3 Tyr is unchanged).
    #[test]
    fn project_cis_separated_substitutions_stay_bracketed() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_multicodon_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let m1 = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::G,
                    alternative: Base::T,
                },
            ),
        });
        let m2 = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_SEP.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::new(11)),
                NaEdit::Substitution {
                    reference: Base::G,
                    alternative: Base::A,
                },
            ),
        });
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![m1, m2]));
        let proj = vp
            .project_variant(&allele, "NM_SEP.1")
            .expect("projection should succeed");
        let protein = proj
            .protein
            .expect("separated cis subs must report a protein");
        // Separated subs stay an Allele; the Allele Display hoists the shared gene
        // symbol (unchanged pre-existing behavior). The point of this guard is that
        // they are NOT merged into a single delins.
        assert_eq!(format!("{protein}"), "NP_SEP.1:p.[(Asp2Tyr);(Cys4Tyr)]");
    }

    #[test]
    fn project_bare_nm_substitution_populates_noncoding_axis() {
        // c↔n axis: a bare-NM_ c. SNV carries an n. (transcript-relative) form
        // even with no genome alignment. The n. edit matches the c. edit; only
        // the coordinate frame reframes.
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_TEST.1:c.4C>A — bare, no genomic_context parent.
        let variant = make_coding_variant("NM_TEST.1", None);
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare-NM_ projection should succeed");
        assert!(proj.coding.is_some(), "coding (c.) form should be present");
        let n = proj
            .noncoding
            .as_ref()
            .expect("noncoding (n.) axis should be populated for a coding transcript");
        assert!(
            matches!(n, HgvsVariant::Tx(_)),
            "noncoding form should be an n. (Tx) variant, got {n:?}"
        );
        let n_str = n.to_string();
        assert!(
            n_str.starts_with("NM_TEST.1"),
            "n. form should render on the transcript accession, got {n_str}"
        );
        // NM_TEST.1's CDS begins at transcript position 1 (sequence ATGCGCTAA,
        // no 5'UTR), so c.4 → n.4 and the edit is unchanged.
        assert!(
            n_str.contains(":n.4C>A"),
            "c.4C>A should reframe to n.4C>A (cds_start at tx pos 1), got {n_str}"
        );
    }

    #[test]
    fn project_rejects_versioned_request_on_silent_substitution() {
        // Issue #785: projection normalizes first (#637), and normalization now
        // declines an EXPLICITLY-versioned c./n./r. request whose exact version
        // the reference does not serve but a sibling does (a silent
        // substitution). Every downstream axis — coding coordinates included —
        // would otherwise be computed against the sibling's frame, a mapping
        // whose stated reference and frame disagree. So the whole projection
        // declines with `TranscriptVersionNotExact` rather than emit a
        // confidently-wrong coding form. This extends the protein-only gate of
        // #505 to the coordinate axes for versioned requests.
        let (projector, mut provider) = make_test_provider_and_projector();
        // NM_TEST.2 is absent; a request for it is silently served the .1 bases.
        provider.mark_version_substitution("NM_TEST.2", "NM_TEST.1");
        let vp = VariantProjector::new(projector, provider);
        let variant = make_coding_variant("NM_TEST.2", None);
        let err = vp
            .project_variant(&variant, "NM_TEST.2")
            .expect_err("an explicitly-versioned silent substitution must decline wholesale");
        assert!(
            matches!(err, FerroError::TranscriptVersionNotExact { ref requested } if requested == "NM_TEST.2"),
            "expected TranscriptVersionNotExact for NM_TEST.2, got {err:?}"
        );
    }

    #[test]
    fn project_declines_protein_but_keeps_coding_for_bare_non_version_exact() {
        // Issue #505 (still in force for BARE requests): a bare (unversioned)
        // accession keeps lenient "latest version" resolution, so the #785
        // version-substitution gate does NOT apply — coding still projects
        // against the resolved transcript. But the protein path reads the CDS
        // bases directly, so when the resolved bases are not version-exact it
        // must still decline to predict a protein rather than attribute a
        // possibly-wrong product to the request. Protein is declined; the coding
        // axis is unaffected.
        let (projector, mut provider) = make_test_provider_and_projector();
        provider.mark_non_version_exact("NM_TEST");
        let vp = VariantProjector::new(projector, provider);
        // Bare NM_TEST (no .version) — not gated by #785.
        let variant = make_coding_variant("NM_TEST", None);
        let proj = vp
            .project_variant(&variant, "NM_TEST")
            .expect("a bare request must still project; only protein prediction declines");
        assert!(
            proj.protein.is_none(),
            "protein must be declined for a non-version-exact transcript, got {:?}",
            proj.protein
        );
        assert!(
            proj.coding.is_some(),
            "coding form should still be present for a bare request despite the protein gate"
        );
    }

    #[test]
    fn project_bare_nm_inframe_deletion_predicts_protein_without_genome() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_TEST.1:c.4_6del — delete codon 2 (CGC = Arg) from ATG|CGC|TAA,
        // an in-frame single-residue deletion ⇒ p.(Arg2del). Bare, no parent.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(4), CdsPos::new(6)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare-NM_ deletion projection should succeed via the direct path");
        assert!(
            proj.genomic.is_none(),
            "bare-NM_ projection has no genomic form"
        );
        let protein = proj.protein.expect("protein should be predicted");
        assert_eq!(format!("{protein}"), "NP_TEST.1:p.(Arg2del)");
    }

    #[test]
    fn project_bare_nm_intronic_has_no_protein() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_TEST.1:c.4+5A>G — intronic offset on a bare NM_. Without a
        // genome alignment the intronic position cannot be placed, so
        // protein prediction is not attempted: protein = None, no panic.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::with_offset(4, 5)),
                NaEdit::Substitution {
                    reference: Base::A,
                    alternative: Base::G,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare-NM_ intronic projection should succeed (no protein)");
        assert!(proj.genomic.is_none());
        assert!(
            proj.protein.is_none(),
            "intronic variant should not predict a protein consequence"
        );
        assert!(proj.is_intronic, "is_intronic flag should be set");
    }

    #[test]
    fn project_whole_exon_deletion_predicts_inframe() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.4-1_6+1del: both endpoints intronic, brackets the exonic span c.4_6
        // (codon 2, CGC = Arg). Clamp [4, 6] → in-frame single-residue deletion.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::with_offset(4, -1), CdsPos::with_offset(6, 1)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("whole-exon deletion projection should succeed");
        let protein = proj.protein.expect("protein should be predicted");
        assert_eq!(format!("{protein}"), "NP_TEST.1:p.(Arg2del)");
    }

    #[test]
    fn project_pure_intron_deletion_has_no_protein() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.4+1_4+9del: both offsets on base 4 → lo 5 > hi 4 → no exonic CDS → None.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::with_offset(4, 1), CdsPos::with_offset(4, 9)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("pure-intron deletion projection should succeed (no protein)");
        assert!(
            proj.protein.is_none(),
            "pure-intron deletion must not predict a protein"
        );
    }

    #[test]
    fn project_partial_exon_deletion_has_no_protein() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.4-1_5del: one exonic endpoint (c.5) → partial-exon / splice → None.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::with_offset(4, -1), CdsPos::new(5)),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("partial-exon deletion projection should succeed (no protein)");
        assert!(
            proj.protein.is_none(),
            "partial-exon deletion must not predict a protein"
        );
    }

    // ------------------------------------------------------------------
    // `.genomic` is derived from inner projections, never the raw input
    // allele (#508 review). A transcript-coordinate (c./n./r.) allele has a
    // non-genomic `original`, and a bare-NM_ inner projection has no genomic
    // form at all — so the aggregated `.genomic` must come from the inner
    // projections' `.genomic` fields, dropping to `None` when any member
    // lacks one.
    // ------------------------------------------------------------------

    #[test]
    fn project_bare_nm_coding_allele_has_no_genomic() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // [c.4C>A;c.7T>A] on a bare NM_ (no genomic_context parent): each member
        // projects via the direct c.→p. path with genomic = None, so the
        // aggregated allele must report genomic = None rather than the input
        // c. allele.
        let mk = |base: i64, r: Base, a: Base| {
            HgvsVariant::Cds(CdsVariant {
                accession: parse_accession("NM_TEST.1"),
                gene_symbol: None,
                loc_edit: LocEdit::new(
                    CdsInterval::point(CdsPos::new(base)),
                    NaEdit::Substitution {
                        reference: r,
                        alternative: a,
                    },
                ),
            })
        };
        let allele = HgvsVariant::Allele(AlleleVariant::cis(vec![
            mk(4, Base::C, Base::A),
            mk(7, Base::T, Base::A),
        ]));
        let proj = vp
            .project_variant(&allele, "NM_TEST.1")
            .expect("bare-NM_ coding allele should project via the direct path");
        assert!(
            proj.genomic.is_none(),
            "bare-NM_ coding allele must report genomic = None, got {:?}",
            proj.genomic
        );
        assert!(proj.coding.is_some(), "coding allele should be present");
    }

    #[test]
    fn project_empty_allele_reports_no_genomic() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // An empty allele has no inner variant to derive a genomic form from,
        // so `.genomic` must be None (consistent with coding/protein, which are
        // already None for the empty allele) rather than the input allele.
        let empty = HgvsVariant::Allele(AlleleVariant::cis(vec![]));
        let proj = vp
            .project_variant(&empty, "NM_TEST.1")
            .expect("empty allele on a known transcript should project");
        assert!(
            proj.genomic.is_none(),
            "empty allele must report genomic = None, got {:?}",
            proj.genomic
        );
        assert!(proj.coding.is_none(), "empty allele has no coding form");
        assert!(proj.protein.is_none(), "empty allele has no protein form");
    }

    #[test]
    fn project_bare_nm_unknown_position_is_unsupported_not_invalid() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::uncertainty::Mu;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // A bare coding input whose position is the `?` sentinel
        // (`Single(Mu::Unknown)`) must classify as UnsupportedProjection — the
        // same contract `project_to_genomic` preserves — not InvalidCoordinates,
        // which is reserved for a genuinely missing/range coordinate (#508).
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::with_uncertainty(Mu::Unknown, Mu::Unknown),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        // Use `project_normalized` to exercise the boundary classification in
        // `project_coding_direct` directly, without the normalizer rewriting the
        // `?` position first.
        let err = vp
            .project_normalized(&variant, "NM_TEST.1")
            .expect_err("bare c.? must not project");
        assert!(
            matches!(err, FerroError::UnsupportedProjection { .. }),
            "bare c.? should be UnsupportedProjection, got {err:?}"
        );
    }

    #[test]
    fn project_bare_nm_concrete_unknown_sentinel_is_unsupported_not_utr() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // A programmatically-built `CdsPos::unknown(None)` carries the `base == 0`
        // sentinel inside a `Mu::Certain` (not `Mu::Unknown`), so it slips past
        // `resolve_uncertain_boundary`. Without an explicit `is_unknown()` guard
        // the direct path would treat `base <= 0` as 5'UTR and return `Ok`,
        // diverging from `project_to_genomic`, which rejects the sentinel as
        // `UnsupportedProjection` (#508 review).
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::unknown(None)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let err = vp
            .project_normalized(&variant, "NM_TEST.1")
            .expect_err("concrete `?` sentinel must not project as UTR");
        assert!(
            matches!(err, FerroError::UnsupportedProjection { .. }),
            "concrete `?` sentinel should be UnsupportedProjection, got {err:?}"
        );
    }

    // -------------------------------------------------------------------------
    // Issue #504: CDS-boundary edits that reach the initiation codon
    // -------------------------------------------------------------------------

    /// Bare-`NM_` coding transcript with a 5 nt 5'UTR ("GCACC") preceding the
    /// CDS "ATGTACTAA" (Met-Tyr-Stop). The 5'UTR lets `c.-1` exist so an edit
    /// can span the 5'UTR→CDS boundary into the translation initiation codon.
    ///
    /// Full transcript sequence: "GCACCATGTACTAA" (14 nt).
    ///   tx 1-5  = 5'UTR  G C A C C   → c.-5 c.-4 c.-3 c.-2 c.-1
    ///   tx 6-8  = ATG    (initiation codon) → c.1 c.2 c.3
    ///   tx 9-14 = TACTAA (Tyr-Stop)
    /// So `c.-1`=C(tx5), `c.1`=A(tx6), `c.2`=T(tx7), `c.3`=G(tx8).
    fn make_utr5_provider_and_projector() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_UTR5.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TESTGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                // [genome_start(0-based), genome_end(0-based excl), tx_start(1-based), tx_end]
                exons: vec![[1000, 1014, 0, 14]],
                cds_start: Some(5), // 0-based: CDS starts at tx_pos 5 (5 nt 5'UTR)
                cds_end: Some(14),  // 0-based exclusive
                gene_id: None,
                protein: Some("NP_UTR5.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NM_UTR5.1".to_string(),
            gene_symbol: Some("TESTGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("GCACCATGTACTAA".to_string()),
            cds_start: Some(6), // 1-based inclusive: first CDS base (A of ATG)
            cds_end: Some(14),
            exons: vec![Exon::new(1, 1, 14)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1013),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: Some("NP_UTR5.1".to_string()),
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{}{}{}", prefix, "GCACCATGTACTAA", suffix));
        (projector, provider)
    }

    /// A boundary-spanning duplication whose span reaches into the initiation
    /// codon (CDS 1–3) has an unpredictable protein consequence and must be
    /// reported as `p.(Met1?)` — even though its 5' end is in the 5'UTR
    /// (`c.-1`, CDS base ≤ 0). Before #504 the coarse `is_utr` gate dropped it
    /// to "no protein predicted" (`None`). Exercised via `project_normalized`
    /// so the canonical boundary-spanning form is fed straight to the gate.
    #[test]
    fn boundary_dup_reaching_initiation_codon_is_met1_unknown() {
        let (projector, provider) = make_utr5_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.-1_2dup duplicates c.-1,c.1,c.2 — the copy is inserted between c.2
        // and c.3, splitting the ATG initiation codon.
        let v = crate::parse_hgvs("NM_UTR5.1:c.-1_2dup").expect("parse c.-1_2dup");
        let result = vp
            .project_normalized(&v, "NM_UTR5.1")
            .expect("projection should succeed");
        let p = result
            .protein
            .as_ref()
            .map(|p| p.to_string())
            .expect("a boundary edit reaching the initiation codon must predict a protein");
        assert_eq!(p, "NP_UTR5.1:p.(Met1?)");
    }

    /// A 5'UTR edit that does **not** reach the initiation codon (both
    /// endpoints have CDS base ≤ 0) has no predictable CDS consequence, so the
    /// refined gate must still report `None` — not a spurious `p.(Met1?)`.
    /// Guards against #504 widening the gate too far.
    #[test]
    fn pure_5utr_edit_not_reaching_initiation_codon_predicts_no_protein() {
        let (projector, provider) = make_utr5_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.-3_-2del deletes two 5'UTR bases; the CDS is untouched.
        let v = crate::parse_hgvs("NM_UTR5.1:c.-3_-2del").expect("parse c.-3_-2del");
        let result = vp
            .project_normalized(&v, "NM_UTR5.1")
            .expect("projection should succeed");
        assert!(
            result.protein.is_none(),
            "pure-5'UTR edit must not predict a protein, got {:?}",
            result.protein.map(|p| p.to_string())
        );
    }

    /// A substitution in the initiation codon proper (CDS base 1–3, not UTR)
    /// also funnels through the gate's initiation-codon short-circuit, yielding
    /// `p.(Met1?)`. Confirms #504's refactor did not regress the in-CDS
    /// start-codon path (#512).
    #[test]
    fn in_cds_initiation_codon_substitution_is_met1_unknown() {
        let (projector, provider) = make_utr5_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // c.1A>G changes the first base of the ATG start codon.
        let v = crate::parse_hgvs("NM_UTR5.1:c.1A>G").expect("parse c.1A>G");
        let result = vp
            .project_normalized(&v, "NM_UTR5.1")
            .expect("projection should succeed");
        let p = result
            .protein
            .as_ref()
            .map(|p| p.to_string())
            .expect("a start-codon substitution must predict a protein");
        assert_eq!(p, "NP_UTR5.1:p.(Met1?)");
    }

    // -------------------------------------------------------------------------
    // Direct c.→p. path: special positions (pter/qter/cen) must be rejected
    // as UnsupportedProjection — not silently mis-classified as 5'UTR because
    // `base == 0` satisfies `cds_start.base <= 0`.
    // -------------------------------------------------------------------------

    #[test]
    fn project_bare_nm_special_pter_is_unsupported_not_5utr() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // A `pter` CDS position has `base == 0` and `special == Some(Pter)`.
        // Without the `is_special()` guard, `cds_start.base <= 0` evaluates to
        // `true` and the variant is silently classified as 5'UTR, producing a
        // wrong protein consequence. The guard must reject it as
        // `UnsupportedProjection` (#488).
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::point(CdsPos::pter()),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let err = vp
            .project_normalized(&variant, "NM_TEST.1")
            .expect_err("pter sentinel must not project as 5'UTR");
        assert!(
            matches!(err, FerroError::UnsupportedProjection { .. }),
            "pter sentinel should be UnsupportedProjection, got {err:?}"
        );
    }

    #[test]
    fn project_bare_nm_special_qter_is_unsupported() {
        use crate::hgvs::edit::NaEdit;
        use crate::hgvs::variant::{CdsVariant, LocEdit};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // `qter` endpoint: base == 0, special == Some(Qter). Same bug path as
        // pter — must be rejected rather than silently misclassified.
        let variant = HgvsVariant::Cds(CdsVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                CdsInterval::new(CdsPos::new(1), CdsPos::qter()),
                NaEdit::Deletion {
                    sequence: None,
                    length: None,
                },
            ),
        });
        let err = vp
            .project_normalized(&variant, "NM_TEST.1")
            .expect_err("qter sentinel must not project as UTR");
        assert!(
            matches!(err, FerroError::UnsupportedProjection { .. }),
            "qter sentinel should be UnsupportedProjection, got {err:?}"
        );
    }

    // ------------------------------------------------------------------
    // Direct n./r.→CDS→p. path for bare transcript inputs (#506)
    //
    // A bare non-coding (`n.`) or RNA (`r.`) input on a coding transcript
    // (no `genomic_context` parent) carries no genome alignment, so the
    // c.→g.→CDS roundtrip cannot run. But an `n.` base is a 1-based
    // transcript position: convert it to a CDS position via the
    // transcript's `cds_start` (exon/CIGAR-aware `tx_to_cds`), then run the
    // same protein-consequence prediction the coding path uses. The
    // resulting projection has `genomic = None`.
    // ------------------------------------------------------------------

    /// A non-coding transcript (no CDS) for the "no protein on n. input"
    /// guard. Sequence "ACGTACGTAC" (10 nt), exon tx 1..10, plus strand, no
    /// `cds_start`/`cds_end`.
    fn make_noncoding_provider_and_projector() -> (Projector, MockProvider) {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NR_TEST.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("NCGENE".to_string()),
                contig: "chr1".to_string(),
                strand: ProvStrand::Plus,
                exons: vec![[1000, 1010, 0, 10]],
                cds_start: None,
                cds_end: None,
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        let projector = Projector::new(cdot);

        let mut provider = MockProvider::new();
        provider.add_transcript(Transcript {
            cds_start_incomplete: false,
            id: "NR_TEST.1".to_string(),
            gene_symbol: Some("NCGENE".to_string()),
            strand: TxStrand::Plus,
            sequence: Some("ACGTACGTAC".to_string()),
            cds_start: None,
            cds_end: None,
            exons: vec![Exon::new(1, 1, 10)],
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1009),
            genome_build: Default::default(),
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        });
        let prefix = "N".repeat(999);
        let suffix = "N".repeat(100);
        provider.add_genomic_sequence("chr1", format!("{}{}{}", prefix, "ACGTACGTAC", suffix));
        (projector, provider)
    }

    #[test]
    fn project_bare_n_substitution_predicts_protein_without_genome() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{LocEdit, TxVariant};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NM_TEST.1's CDS begins at transcript position 1 (sequence ATGCGCTAA,
        // no 5'UTR), so n.4 == c.4. n.4C>A: codon 2 CGC(Arg) → AGC(Ser).
        let variant = HgvsVariant::Tx(TxVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare n. input should project via the direct n.→CDS→p. path");
        assert!(
            proj.genomic.is_none(),
            "bare n. input should report genomic = None, got {:?}",
            proj.genomic
        );
        // The non-coding axis is the input itself; the coding axis is derived.
        assert!(
            proj.noncoding.is_some(),
            "noncoding (n.) form should be present"
        );
        let protein = proj.protein.expect("protein should be predicted");
        assert_eq!(format!("{protein}"), "NP_TEST.1:p.(Arg2Ser)");
    }

    #[test]
    fn project_bare_n_populates_coding_axis() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{LocEdit, TxVariant};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // n.4C>A → c.4C>A (cds_start at tx pos 1). The coding form reframes the
        // transcript-relative position to CDS-relative; the edit is unchanged.
        let variant = HgvsVariant::Tx(TxVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare n. input should project");
        let coding = proj
            .coding
            .as_ref()
            .expect("coding (c.) axis should be derived for a coding transcript");
        assert!(
            matches!(coding, HgvsVariant::Cds(_)),
            "coding form should be a c. (Cds) variant, got {coding:?}"
        );
        assert!(
            coding.to_string().contains(":c.4C>A"),
            "n.4C>A should reframe to c.4C>A, got {coding}"
        );
    }

    #[test]
    fn project_bare_r_substitution_predicts_protein_without_genome() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::RnaInterval;
        use crate::hgvs::location::RnaPos;
        use crate::hgvs::variant::{LocEdit, RnaVariant};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // r.4c>a mirrors n.4C>A on the sense strand. The RNA edit carries
        // `Base::U`-style RNA bases (here `c`/`a`, which are DNA-compatible);
        // the direct path translates U→T before reading the DNA CDS, so the
        // protein consequence matches the coding path: p.(Arg2Ser).
        let variant = HgvsVariant::Rna(RnaVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                RnaInterval::point(RnaPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare r. input should project via the direct r.→CDS→p. path");
        assert!(
            proj.genomic.is_none(),
            "bare r. input should report genomic = None, got {:?}",
            proj.genomic
        );
        let protein = proj.protein.expect("protein should be predicted");
        assert_eq!(format!("{protein}"), "NP_TEST.1:p.(Arg2Ser)");
    }

    #[test]
    fn project_bare_r_with_u_base_predicts_protein() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::RnaInterval;
        use crate::hgvs::location::RnaPos;
        use crate::hgvs::variant::{LocEdit, RnaVariant};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // r.2u>a: tx pos 2 is the `T` of ATG (RNA reads `u`). The U→T
        // translation must run so the ref base matches the DNA CDS. c.2T>A
        // changes the initiation codon ATG→AAG ⇒ p.(Met1?).
        let variant = HgvsVariant::Rna(RnaVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                RnaInterval::point(RnaPos::new(2)),
                NaEdit::Substitution {
                    reference: Base::U,
                    alternative: Base::A,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare r. input with a U base should project");
        let protein = proj
            .protein
            .expect("a start-codon r. substitution should predict a protein");
        assert_eq!(format!("{protein}"), "NP_TEST.1:p.(Met1?)");
    }

    #[test]
    fn project_bare_n_intronic_has_no_protein() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{LocEdit, TxVariant};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // n.4+5A>G — intronic offset on a bare NM_. Without a genome alignment
        // the intronic position cannot be placed, so protein prediction is not
        // attempted: protein = None, no panic.
        let variant = HgvsVariant::Tx(TxVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::with_offset(4, 5)),
                NaEdit::Substitution {
                    reference: Base::A,
                    alternative: Base::G,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_TEST.1")
            .expect("bare n. intronic projection should succeed (no protein)");
        assert!(proj.genomic.is_none());
        assert!(
            proj.protein.is_none(),
            "intronic n. variant should not predict a protein consequence"
        );
        assert!(proj.is_intronic, "is_intronic flag should be set");
    }

    #[test]
    fn project_bare_n_on_noncoding_transcript_has_no_protein() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{LocEdit, TxVariant};
        let (projector, provider) = make_noncoding_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // NR_TEST.1 has no CDS, so an n. variant on it has no protein
        // consequence — the projection succeeds with protein = None.
        let variant = HgvsVariant::Tx(TxVariant {
            accession: parse_accession("NR_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::T,
                    alternative: Base::G,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NR_TEST.1")
            .expect("bare n. on a non-coding transcript should project (no protein)");
        assert!(proj.genomic.is_none());
        assert!(
            proj.protein.is_none(),
            "n. on a non-coding transcript must not predict a protein, got {:?}",
            proj.protein
        );
        // The non-coding axis still carries the input n. form.
        assert!(proj.noncoding.is_some(), "noncoding form should be present");
    }

    #[test]
    fn project_bare_n_utr_has_no_protein() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{LocEdit, TxVariant};
        // NM_UTR5.1: 5 nt 5'UTR then CDS at tx pos 6. n.3 lies in the 5'UTR
        // (c.-3) and does not reach the initiation codon, so no protein.
        let (projector, provider) = make_utr5_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        let variant = HgvsVariant::Tx(TxVariant {
            accession: parse_accession("NM_UTR5.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(3)),
                NaEdit::Substitution {
                    reference: Base::A,
                    alternative: Base::G,
                },
            ),
        });
        let proj = vp
            .project_variant(&variant, "NM_UTR5.1")
            .expect("bare n. 5'UTR projection should succeed (no protein)");
        assert!(proj.genomic.is_none());
        assert!(
            proj.is_utr,
            "is_utr flag should be set for a 5'UTR n. position"
        );
        assert!(
            proj.protein.is_none(),
            "pure-5'UTR n. position must not predict a protein, got {:?}",
            proj.protein
        );
    }

    #[test]
    fn project_bare_n_transcript_id_mismatch_is_rejected() {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::location::TxPos;
        use crate::hgvs::variant::{LocEdit, TxVariant};
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // An n. input on NM_TEST.1 projected against a different transcript
        // must be rejected, mirroring the coding path's guard.
        let variant = HgvsVariant::Tx(TxVariant {
            accession: parse_accession("NM_TEST.1"),
            gene_symbol: None,
            loc_edit: LocEdit::new(
                TxInterval::point(TxPos::new(4)),
                NaEdit::Substitution {
                    reference: Base::C,
                    alternative: Base::A,
                },
            ),
        });
        let err = vp
            .project_normalized(&variant, "NM_OTHER.1")
            .expect_err("transcript_id mismatch must be rejected");
        assert!(
            matches!(err, FerroError::UnsupportedProjection { .. }),
            "transcript_id mismatch should be UnsupportedProjection, got {err:?}"
        );
    }

    #[test]
    fn project_variant_unrelated_transcript_id_mismatch_is_rejected() {
        let (projector, provider) = make_test_provider_and_projector();
        let vp = VariantProjector::new(projector, provider);
        // A bare `c.` input on NM_TEST.1 projected against an unrelated transcript
        // must still error, exercising `reconcile_self_projection_target`'s
        // fallthrough on the `project_variant` path: the variant carries no
        // genomic_context, so reconciliation returns the requested target
        // unchanged and the `project_coding_direct` guard rejects the genuine
        // mismatch (#783).
        let variant = make_coding_variant("NM_TEST.1", None);
        let err = vp
            .project_variant(&variant, "NM_NOATG.1")
            .expect_err("unrelated transcript_id mismatch must be rejected");
        assert!(
            matches!(err, FerroError::UnsupportedProjection { .. }),
            "transcript_id mismatch should be UnsupportedProjection, got {err:?}"
        );
    }

    /// Guard test: `MockProvider` (no assembly-report table) must return the same
    /// build inference as the bare hardcoded free function for an NC_ accession —
    /// i.e. routing through the provider is behavior-preserving (#716).
    #[test]
    fn infer_input_build_routes_through_provider() {
        use crate::hgvs::variant::Accession;
        let provider = crate::reference::mock::MockProvider::new();
        let acc = Accession::new("NC", "000017", Some(11));
        assert_eq!(
            provider.infer_genome_build(&acc),
            crate::liftover::aliases::infer_genome_build_from_accession(&acc)
        );
    }

    /// A provider that delegates everything to an inner [`MockProvider`] but
    /// reports a deliberately *different* build than the hardcoded heuristic for
    /// one accession. Used to prove a projector path observes the provider's
    /// `infer_genome_build` rather than the hardcoded free function (#716).
    #[derive(Clone)]
    struct BuildOverrideProvider {
        inner: MockProvider,
    }

    impl ReferenceProvider for BuildOverrideProvider {
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            self.inner.get_transcript(id)
        }

        fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
            self.inner.get_sequence(id, start, end)
        }

        fn infer_genome_build(&self, accession: &Accession) -> Option<&'static str> {
            // NC_000017.11 is GRCh38 under the hardcoded heuristic; force GRCh37
            // so a test can tell the provider's answer apart from the fallback.
            if accession.full() == "NC_000017.11" {
                Some("GRCh37")
            } else {
                self.inner.infer_genome_build(accession)
            }
        }
    }

    /// Override test: the projector must consult the provider's
    /// `infer_genome_build`, not the hardcoded helper. With a provider that
    /// deliberately classifies the `NC_000017.11` parent as GRCh37 (the heuristic
    /// says GRCh38), `infer_input_build` must observe the provider's GRCh37 — if
    /// it regressed to the hardcoded helper it would return GRCh38 and this would
    /// fail (#716).
    #[test]
    fn infer_input_build_observes_provider_override() {
        let parent = Accession::new("NC", "000017", Some(11));
        // Sanity-check the premise: the hardcoded helper disagrees with the
        // override, so the assertion below genuinely distinguishes the two paths.
        assert_eq!(
            crate::liftover::aliases::infer_genome_build_from_accession(&parent),
            Some("GRCh38"),
        );
        let provider = BuildOverrideProvider {
            inner: MockProvider::new(),
        };
        let vp = VariantProjector::new(Projector::new(CdotMapper::new()), provider);
        // A bare NM (no inherent build) whose genomic_context is the NC_ parent —
        // `infer_input_build` falls through to consult the parent via the provider.
        let variant = make_coding_variant("NM_TEST.1", Some(parent));
        assert_eq!(vp.infer_input_build(&variant), Some("GRCh37"));
    }

    // ------------------------------------------------------------------
    // #693: reframe_rna_from_input
    // ------------------------------------------------------------------

    /// Build a bare predicted RNA `NM_x:r.(<...>)` carrying a synthesized gene
    /// symbol, as `predict_rna` produces on the genome-pivot / direct paths.
    fn synthesized_rna(accession: &str, gene: Option<&str>) -> HgvsVariant {
        use crate::hgvs::edit::{Base, NaEdit};
        use crate::hgvs::interval::RnaInterval;
        use crate::hgvs::location::RnaPos;
        use crate::hgvs::variant::{LocEdit, RnaVariant};
        let pos = RnaPos {
            base: 41,
            offset: None,
            utr3: false,
        };
        let edit = NaEdit::Substitution {
            reference: Base::A,
            alternative: Base::C,
        };
        HgvsVariant::Rna(RnaVariant {
            accession: parse_accession(accession),
            gene_symbol: gene.map(str::to_string),
            loc_edit: LocEdit::new_predicted(RnaInterval::new(pos, pos), edit),
        })
    }

    /// An `NG_(NM_)` input re-frames the predicted RNA under its genomic parent
    /// and drops the synthesized gene symbol — `NM_x(GENE):r.(…)` →
    /// `NG_y(NM_x):r.(…)` (#693).
    #[test]
    fn reframe_rna_carries_input_genomic_context() {
        let input = crate::parse_hgvs("NG_009299.1(NM_017668.3):c.41A>C").unwrap();
        let rna = synthesized_rna("NM_017668.3", Some("NDE1"));
        let reframed = VariantProjector::<MockProvider>::reframe_rna_from_input(Some(rna), &input)
            .expect("some");
        assert_eq!(reframed.to_string(), "NG_009299.1(NM_017668.3):r.(41a>c)");
    }

    /// A bare input (no genomic context, no input gene symbol) strips any
    /// synthesized gene symbol so the RNA renders bare — `NM_x(GENE):r.(…)` →
    /// `NM_x:r.(…)` (#693, #121: never fabricate a selector absent from input).
    #[test]
    fn reframe_rna_strips_synthesized_gene_for_bare_input() {
        let input = crate::parse_hgvs("NM_017668.3:c.41A>C").unwrap();
        let rna = synthesized_rna("NM_017668.3", Some("NDE1"));
        let reframed = VariantProjector::<MockProvider>::reframe_rna_from_input(Some(rna), &input)
            .expect("some");
        assert_eq!(reframed.to_string(), "NM_017668.3:r.(41a>c)");
    }

    /// A predicted RNA allele re-frames every member so the first-member-derived
    /// compact prefix carries the input's genomic context (#693).
    #[test]
    fn reframe_rna_reframes_allele_members() {
        let input = crate::parse_hgvs("NG_012337.1(NM_003002.2):c.[274G>T;278A>G]").unwrap();
        let members = vec![
            synthesized_rna("NM_003002.2", Some("SDHD")),
            synthesized_rna("NM_003002.2", Some("SDHD")),
        ];
        let allele = HgvsVariant::Allele(AlleleVariant::new_uncertain(members, AllelePhase::Cis));
        let reframed =
            VariantProjector::<MockProvider>::reframe_rna_from_input(Some(allele), &input)
                .expect("some");
        // First-member prefix carries NG_; predicted wrapper inside the bracket.
        assert!(
            reframed
                .to_string()
                .starts_with("NG_012337.1(NM_003002.2):r.["),
            "got {reframed}"
        );
        // The compact prefix only reflects the first member, so assert every RNA
        // member is reframed: each carries the NG_ parent and no synthesized gene
        // symbol. Guards against a regression that leaves later members bare.
        let HgvsVariant::Allele(allele) = &reframed else {
            panic!("expected RNA allele, got {reframed}");
        };
        for member in &allele.variants {
            let HgvsVariant::Rna(r) = member else {
                panic!("expected RNA member, got {member}");
            };
            assert_eq!(
                r.accession.genomic_context.as_deref().map(|a| a.full()),
                Some("NG_012337.1".to_string()),
                "member was not framed under the NG_ parent: {member}"
            );
            assert!(
                r.gene_symbol.is_none(),
                "member kept a synthesized gene symbol: {member}"
            );
        }
    }

    /// An allele input that carries a user-provided gene selector on its members
    /// (e.g. `NM_x(GENE):c.[...]`) keeps that selector on the predicted `r.`
    /// allele. `gene_symbol()` returns `None` for an `Allele`, so without
    /// deriving the symbol from the members the selector would be wrongly
    /// stripped (#693).
    #[test]
    fn reframe_rna_preserves_allele_member_gene_symbol() {
        let input = crate::parse_hgvs("NM_003002.2(SDHD):c.[274G>T;278A>G]").unwrap();
        // The synthesized RNA members deliberately carry a *different* selector
        // (`SYNTH`) than the input's `SDHD`. `reframe_rna_from_input` derives the
        // output selector from the INPUT allele members, not the predicted ones,
        // so the output must show `SDHD`. Asserting `SDHD` here (rather than the
        // synthesized `SYNTH`) pins the input-derived path: a regression that
        // read the predicted-member symbol would surface `SYNTH` and fail.
        let members = vec![
            synthesized_rna("NM_003002.2", Some("SYNTH")),
            synthesized_rna("NM_003002.2", Some("SYNTH")),
        ];
        let allele = HgvsVariant::Allele(AlleleVariant::new_uncertain(members, AllelePhase::Cis));
        let reframed =
            VariantProjector::<MockProvider>::reframe_rna_from_input(Some(allele), &input)
                .expect("some");
        let HgvsVariant::Allele(allele) = &reframed else {
            panic!("expected RNA allele, got {reframed}");
        };
        for member in &allele.variants {
            let HgvsVariant::Rna(r) = member else {
                panic!("expected RNA member, got {member}");
            };
            assert!(
                r.accession.genomic_context.is_none(),
                "member fabricated a genomic context: {member}"
            );
            assert_eq!(
                r.gene_symbol.as_deref(),
                Some("SDHD"),
                "member dropped the input gene selector: {member}"
            );
        }
    }

    /// When allele members disagree on a gene selector, none is carried onto the
    /// predicted `r.` allele rather than picking the first member's (#693).
    #[test]
    fn reframe_rna_drops_disagreeing_allele_gene_symbols() {
        // Disagreement must live on the INPUT allele members: the first parses
        // with `SDHD`, then the second's selector is forced to `OTHER`. The
        // selector is derived from these input members, so unanimity fails and
        // no symbol is carried. (The synthesized members keep a consistent
        // `SDHD`, proving the drop is driven by input disagreement, not the
        // predicted-member symbols — which `reframe_rna_from_input` ignores.)
        let mut input = crate::parse_hgvs("NM_003002.2(SDHD):c.[274G>T;278A>G]").unwrap();
        {
            let HgvsVariant::Allele(input_allele) = &mut input else {
                panic!("expected input allele, got {input}");
            };
            let [_, second] = input_allele.variants.as_mut_slice() else {
                panic!("expected two input members, got {input}");
            };
            let HgvsVariant::Cds(cds) = second else {
                panic!("expected Cds input member, got {second}");
            };
            cds.gene_symbol = Some("OTHER".to_string());
        }
        let members = vec![
            synthesized_rna("NM_003002.2", Some("SDHD")),
            synthesized_rna("NM_003002.2", Some("SDHD")),
        ];
        let allele = HgvsVariant::Allele(AlleleVariant::new_uncertain(members, AllelePhase::Cis));
        let reframed =
            VariantProjector::<MockProvider>::reframe_rna_from_input(Some(allele), &input)
                .expect("some");
        let HgvsVariant::Allele(allele) = &reframed else {
            panic!("expected RNA allele, got {reframed}");
        };
        for member in &allele.variants {
            let HgvsVariant::Rna(r) = member else {
                panic!("expected RNA member, got {member}");
            };
            assert!(
                r.gene_symbol.is_none(),
                "member kept a gene selector despite disagreement: {member}"
            );
        }
    }

    /// `None` (axis unavailable) passes through unchanged.
    #[test]
    fn reframe_rna_passes_none_through() {
        let input = crate::parse_hgvs("NM_017668.3:c.41A>C").unwrap();
        assert!(VariantProjector::<MockProvider>::reframe_rna_from_input(None, &input).is_none());
    }
}
