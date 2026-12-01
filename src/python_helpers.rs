//! Helper functions for Python bindings
//!
//! These functions are separated from the PyO3 code so they can be unit tested
//! without requiring the Python runtime.

use crate::hgvs::edit::{InsertedSequence, NaEdit};
use crate::hgvs::interval::Interval;
use crate::hgvs::location::{CdsPos, GenomePos, RnaPos, TxPos};
use crate::hgvs::uncertainty::Mu;
use crate::hgvs::variant::HgvsVariant;
use crate::reference::provider::ReferenceProvider;

/// Get the variant type as a string
///
/// Returns a human-readable string describing the type of HGVS variant.
///
/// # Examples
///
/// ```
/// use ferro_hgvs::python_helpers::variant_type_str;
/// use ferro_hgvs::parse_hgvs;
///
/// let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
/// assert_eq!(variant_type_str(&variant), "genomic");
///
/// let variant = parse_hgvs("NM_000088.3:c.100A>G").unwrap();
/// assert_eq!(variant_type_str(&variant), "coding");
/// ```
pub fn variant_type_str(variant: &HgvsVariant) -> &'static str {
    match variant {
        HgvsVariant::Genome(_) => "genomic",
        HgvsVariant::Cds(_) => "coding",
        HgvsVariant::Tx(_) => "non_coding",
        HgvsVariant::Protein(_) => "protein",
        HgvsVariant::Rna(_) => "rna",
        HgvsVariant::Mt(_) => "mitochondrial",
        HgvsVariant::Circular(_) => "circular",
        HgvsVariant::RnaFusion(_) => "rna_fusion",
        HgvsVariant::GenomeRing(_) => "genome_ring",
        HgvsVariant::Supernumerary(_) => "supernumerary",
        HgvsVariant::Allele(_) => "allele",
        HgvsVariant::NullAllele => "null_allele",
        HgvsVariant::UnknownAllele => "unknown_allele",
    }
}

/// Get the edit type as a string from an NaEdit
///
/// Returns a human-readable string describing the type of nucleic acid edit.
///
/// # Examples
///
/// ```
/// use ferro_hgvs::python_helpers::na_edit_type_str;
/// use ferro_hgvs::hgvs::edit::{NaEdit, Base};
///
/// let edit = NaEdit::Substitution { reference: Base::A, alternative: Base::G };
/// assert_eq!(na_edit_type_str(&edit), "substitution");
/// ```
pub fn na_edit_type_str(edit: &NaEdit) -> &'static str {
    match edit {
        NaEdit::Substitution { .. } => "substitution",
        NaEdit::SubstitutionNoRef { .. } => "substitution",
        NaEdit::Deletion { .. } => "deletion",
        NaEdit::NPaddedDeletion { .. } => "deletion",
        NaEdit::Duplication { .. } => "duplication",
        NaEdit::DupIns { .. } => "dupins",
        NaEdit::Insertion { .. } => "insertion",
        NaEdit::BreakpointInsertion { .. } => "breakpoint_insertion",
        NaEdit::Delins { .. } => "delins",
        NaEdit::Inversion { .. } => "inversion",
        NaEdit::Repeat { .. } => "repeat",
        NaEdit::MultiRepeat { .. } => "multi_repeat",
        NaEdit::Identity { .. } => "identity",
        NaEdit::Conversion { .. } => "conversion",
        NaEdit::Unknown { .. } => "unknown",
        NaEdit::Methylation { .. } => "methylation",
        NaEdit::CopyNumber { .. } => "copy_number",
        NaEdit::Splice { .. } => "splice",
        NaEdit::NoProduct => "no_product",
        NaEdit::PositionOnly => "position_only",
    }
}

// `parse_direction` was removed with the ten Python `direction=` keywords it
// backed (`normalization-rules.md` rule 6: there are no user options for normalization
// form). #1016's property — reject an unrecognized spelling rather than
// silently defaulting to 3' — is preserved and strengthened by the removal:
// PyO3 raises `TypeError` for a keyword it does not know, so no spelling of
// `direction=` reaches ferro at all. Its unit tests moved to
// `normalize::config`, re-pointed at the retained internal `FromStr` impl.

/// Get the reference accession from a variant
///
/// Returns the accession string for variants that have one, or an error message
/// for variants that don't support accessions.
///
/// # Examples
///
/// ```
/// use ferro_hgvs::python_helpers::get_variant_reference;
/// use ferro_hgvs::parse_hgvs;
///
/// let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
/// assert_eq!(get_variant_reference(&variant).unwrap(), "NC_000001.11");
/// ```
pub fn get_variant_reference(variant: &HgvsVariant) -> Result<String, &'static str> {
    match variant {
        HgvsVariant::Genome(v) => Ok(v.accession.to_string()),
        HgvsVariant::Cds(v) => Ok(v.accession.to_string()),
        HgvsVariant::Tx(v) => Ok(v.accession.to_string()),
        HgvsVariant::Protein(v) => Ok(v.accession.to_string()),
        HgvsVariant::Rna(v) => Ok(v.accession.to_string()),
        HgvsVariant::Mt(v) => Ok(v.accession.to_string()),
        HgvsVariant::Circular(v) => Ok(v.accession.to_string()),
        HgvsVariant::RnaFusion(v) => Ok(v.five_prime.accession.to_string()),
        HgvsVariant::GenomeRing(g) => Ok(g.accession.to_string()),
        HgvsVariant::Supernumerary(inner) => get_variant_reference(inner),
        HgvsVariant::Allele(a) => {
            if let Some(first) = a.variants.first() {
                get_variant_reference(first)
            } else {
                Err("Empty allele")
            }
        }
        HgvsVariant::NullAllele | HgvsVariant::UnknownAllele => {
            Err("No reference for null/unknown allele")
        }
    }
}

/// Get the edit type from a Mu-wrapped NaEdit
///
/// Handles the uncertainty wrapper, returning "unknown" for Mu::Unknown.
pub fn mu_na_edit_type_str(edit: &Mu<NaEdit>) -> &'static str {
    match edit.inner() {
        Some(e) => na_edit_type_str(e),
        None => "unknown",
    }
}

/// Get the edit type string for any HgvsVariant
///
/// Returns a string describing the type of edit in the variant.
pub fn get_variant_edit_type(variant: &HgvsVariant) -> &'static str {
    match variant {
        HgvsVariant::Genome(v) => mu_na_edit_type_str(&v.loc_edit.edit),
        HgvsVariant::Cds(v) => mu_na_edit_type_str(&v.loc_edit.edit),
        HgvsVariant::Tx(v) => mu_na_edit_type_str(&v.loc_edit.edit),
        HgvsVariant::Rna(v) => mu_na_edit_type_str(&v.loc_edit.edit),
        HgvsVariant::Mt(v) => mu_na_edit_type_str(&v.loc_edit.edit),
        HgvsVariant::Circular(v) => mu_na_edit_type_str(&v.loc_edit.edit),
        HgvsVariant::Protein(_) => "protein",
        HgvsVariant::RnaFusion(_) => "fusion",
        HgvsVariant::GenomeRing(_) => "ring",
        HgvsVariant::Supernumerary(_) => "supernumerary",
        HgvsVariant::Allele(_) => "allele",
        HgvsVariant::NullAllele => "null",
        HgvsVariant::UnknownAllele => "unknown",
    }
}

// ============== Position Accessors ==============

/// Extract the start base position from a genome interval
fn genome_interval_start(interval: &Interval<GenomePos>) -> Option<i64> {
    interval.start.inner().map(|pos| pos.base as i64)
}

/// Extract the end base position from a genome interval
fn genome_interval_end(interval: &Interval<GenomePos>) -> Option<i64> {
    interval.end.inner().map(|pos| pos.base as i64)
}

/// Extract the start base position from a CDS interval
fn cds_interval_start(interval: &Interval<CdsPos>) -> Option<i64> {
    interval.start.inner().map(|pos| pos.base)
}

/// Extract the end base position from a CDS interval
fn cds_interval_end(interval: &Interval<CdsPos>) -> Option<i64> {
    interval.end.inner().map(|pos| pos.base)
}

/// Extract the start base position from a transcript interval
fn tx_interval_start(interval: &Interval<TxPos>) -> Option<i64> {
    interval.start.inner().map(|pos| pos.base)
}

/// Extract the end base position from a transcript interval
fn tx_interval_end(interval: &Interval<TxPos>) -> Option<i64> {
    interval.end.inner().map(|pos| pos.base)
}

/// Extract the start base position from an RNA interval
fn rna_interval_start(interval: &Interval<RnaPos>) -> Option<i64> {
    interval.start.inner().map(|pos| pos.base)
}

/// Extract the end base position from an RNA interval
fn rna_interval_end(interval: &Interval<RnaPos>) -> Option<i64> {
    interval.end.inner().map(|pos| pos.base)
}

/// Get the start position (base only, no offset) for any variant.
///
/// Returns the 1-based start position for genomic, coding, non-coding, RNA, and
/// mitochondrial variants. For single-element alleles, delegates to that
/// sub-variant. Returns None for protein, RNA fusion, null/unknown allele
/// variants, and alleles with multiple sub-variants (whose start is ambiguous).
///
/// Note: 5' UTR (`c.-5A>G`) and 3' UTR (`c.*5A>G`) positions are returned as
/// raw base values and are indistinguishable from CDS positions at the same
/// numeric value. Callers needing to distinguish these cases should inspect
/// the variant string or AST directly.
pub fn get_variant_start(variant: &HgvsVariant) -> Option<i64> {
    match variant {
        HgvsVariant::Genome(v) => genome_interval_start(&v.loc_edit.location),
        HgvsVariant::Cds(v) => cds_interval_start(&v.loc_edit.location),
        HgvsVariant::Tx(v) => tx_interval_start(&v.loc_edit.location),
        HgvsVariant::Rna(v) => rna_interval_start(&v.loc_edit.location),
        HgvsVariant::Mt(v) => genome_interval_start(&v.loc_edit.location),
        HgvsVariant::Circular(v) => genome_interval_start(&v.loc_edit.location),
        HgvsVariant::Allele(a) => match a.variants.as_slice() {
            [single] => get_variant_start(single),
            _ => None,
        },
        HgvsVariant::Protein(_)
        | HgvsVariant::RnaFusion(_)
        | HgvsVariant::GenomeRing(_)
        | HgvsVariant::Supernumerary(_)
        | HgvsVariant::NullAllele
        | HgvsVariant::UnknownAllele => None,
    }
}

/// Get the end position (base only, no offset) for any variant.
///
/// Returns the 1-based end position (inclusive). For point variants, end == start.
/// For single-element alleles, delegates to that sub-variant. Returns None for
/// protein, RNA fusion, null/unknown allele variants, and alleles with multiple
/// sub-variants (whose end is ambiguous).
pub fn get_variant_end(variant: &HgvsVariant) -> Option<i64> {
    match variant {
        HgvsVariant::Genome(v) => genome_interval_end(&v.loc_edit.location),
        HgvsVariant::Cds(v) => cds_interval_end(&v.loc_edit.location),
        HgvsVariant::Tx(v) => tx_interval_end(&v.loc_edit.location),
        HgvsVariant::Rna(v) => rna_interval_end(&v.loc_edit.location),
        HgvsVariant::Mt(v) => genome_interval_end(&v.loc_edit.location),
        HgvsVariant::Circular(v) => genome_interval_end(&v.loc_edit.location),
        HgvsVariant::Allele(a) => match a.variants.as_slice() {
            [single] => get_variant_end(single),
            _ => None,
        },
        HgvsVariant::Protein(_)
        | HgvsVariant::RnaFusion(_)
        | HgvsVariant::GenomeRing(_)
        | HgvsVariant::Supernumerary(_)
        | HgvsVariant::NullAllele
        | HgvsVariant::UnknownAllele => None,
    }
}

/// Get the intronic offset of the start position for CDS, transcript, and RNA
/// variants.
///
/// For `c.93+1G>T`, returns `Some(1)`. For exonic positions (no offset), returns
/// `None`. Returns `None` for variant types without intronic offsets (genomic,
/// mitochondrial, circular, protein, fusion, allele, null/unknown).
pub fn get_variant_offset(variant: &HgvsVariant) -> Option<i64> {
    match variant {
        HgvsVariant::Cds(v) => v.loc_edit.location.start.inner().and_then(|pos| pos.offset),
        HgvsVariant::Tx(v) => v.loc_edit.location.start.inner().and_then(|pos| pos.offset),
        HgvsVariant::Rna(v) => v.loc_edit.location.start.inner().and_then(|pos| pos.offset),
        _ => None,
    }
}

// ============== Edit Accessors ==============

/// Get the NaEdit from a variant, if it has one.
fn get_na_edit(variant: &HgvsVariant) -> Option<&NaEdit> {
    match variant {
        HgvsVariant::Genome(v) => v.loc_edit.edit.inner(),
        HgvsVariant::Cds(v) => v.loc_edit.edit.inner(),
        HgvsVariant::Tx(v) => v.loc_edit.edit.inner(),
        HgvsVariant::Rna(v) => v.loc_edit.edit.inner(),
        HgvsVariant::Mt(v) => v.loc_edit.edit.inner(),
        HgvsVariant::Circular(v) => v.loc_edit.edit.inner(),
        _ => None,
    }
}

/// Get the substitution reference and alternative bases.
///
/// Returns `Some(('A', 'G'))` for a substitution, `None` for other edit types.
pub fn get_substitution_bases(variant: &HgvsVariant) -> Option<(char, char)> {
    match get_na_edit(variant)? {
        NaEdit::Substitution {
            reference,
            alternative,
        } => Some((reference.to_char(), alternative.to_char())),
        _ => None,
    }
}

/// Check if the variant represents an identity (no-change, `=`) edit.
pub fn is_identity(variant: &HgvsVariant) -> bool {
    matches!(get_na_edit(variant), Some(NaEdit::Identity { .. }))
}

/// One endpoint of a `c.`/`n.`/`r.` interval, reduced to what span arithmetic
/// needs: the base, the intronic offset (`None` when exonic), and whether the
/// base is counted from the far end (`c.*N` / `r.*N`, or `n.*N`).
#[derive(Clone, Copy)]
struct TxFrameEndpoint {
    base: i64,
    offset: Option<i64>,
    star: bool,
}

/// The endpoints of a `c.`/`n.`/`r.` variant's interval, or `None` for any
/// other variant type, a missing endpoint, an unknown base (`c.?`, a 0
/// sentinel) or a special position (`pter`/`qter`/`cen`).
fn tx_frame_endpoints(variant: &HgvsVariant) -> Option<(TxFrameEndpoint, TxFrameEndpoint)> {
    // A zero offset is exonic (`is_intronic` is `false` for `Some(0)`), so it
    // must read as no offset in the span arithmetic.
    fn exonic_as_none(offset: Option<i64>) -> Option<i64> {
        offset.filter(|&o| o != 0)
    }
    fn cds(pos: &CdsPos) -> Option<TxFrameEndpoint> {
        (pos.base != 0 && !pos.is_special()).then_some(TxFrameEndpoint {
            base: pos.base,
            offset: exonic_as_none(pos.offset),
            star: pos.utr3,
        })
    }
    fn tx(pos: &TxPos) -> Option<TxFrameEndpoint> {
        (pos.base != 0).then_some(TxFrameEndpoint {
            base: pos.base,
            offset: exonic_as_none(pos.offset),
            star: pos.downstream,
        })
    }
    fn rna(pos: &RnaPos) -> Option<TxFrameEndpoint> {
        (pos.base != 0).then_some(TxFrameEndpoint {
            base: pos.base,
            offset: exonic_as_none(pos.offset),
            star: pos.utr3,
        })
    }
    match variant {
        HgvsVariant::Cds(v) => {
            let loc = &v.loc_edit.location;
            Some((cds(loc.start.inner()?)?, cds(loc.end.inner()?)?))
        }
        HgvsVariant::Tx(v) => {
            let loc = &v.loc_edit.location;
            Some((tx(loc.start.inner()?)?, tx(loc.end.inner()?)?))
        }
        HgvsVariant::Rna(v) => {
            let loc = &v.loc_edit.location;
            Some((rna(loc.start.inner()?)?, rna(loc.end.inner()?)?))
        }
        _ => None,
    }
}

/// Number of nucleotides covered by a `c.`/`n.`/`r.` interval, or `None` when
/// that cannot be known without the transcript's structure (#2317).
///
/// `end.base - start.base + 1` is only right when both endpoints are exonic
/// and in the same numbering zone. Measured on `origin/main` at `f1a4c197e`,
/// it was wrong three ways:
///
/// - HGVS has no position 0, so `c.-1_1` covers 2 nucleotides, not 3. A range
///   from a negative base to a positive one is `end - start`.
/// - Intronic offsets are positions too. On one shared base the offsets alone
///   give the span (`c.100+5_100+7` is 3, `c.101-2_101` is 3). Across two
///   different bases an offset makes the span depend on the exon structure:
///   `c.100+1_101-1` needs the intron length, and `c.99_100+1` is 3 only if no
///   exon junction lies between `c.99` and `c.100`. Both are `None`.
/// - `*N` counts from the stop codon (or transcript end), so a range with one
///   `*` endpoint and one plain one (`c.4398_*2`) needs the CDS length: `None`.
///
/// Unknown offsets (`+?`/`-?`) carry no distance and give `None`, as does an
/// interval whose end precedes its start.
///
/// `None` means unknown, and the crate-wide `is_frameshift` reads it as
/// `false`. `VariantProjection.is_frameshift` does not stop there: it falls
/// back to the length of the variant's `g.` form. `ferro annotate-vcf` falls
/// back to the pre-#2317 arithmetic ([`get_indel_length_base_arithmetic`]).
fn tx_frame_span(start: TxFrameEndpoint, end: TxFrameEndpoint) -> Option<i64> {
    use crate::hgvs::parser::position::is_unknown_offset;
    if start.star != end.star {
        return None;
    }
    if start.offset.is_some_and(is_unknown_offset) || end.offset.is_some_and(is_unknown_offset) {
        return None;
    }
    let span = if start.base == end.base {
        end.offset
            .unwrap_or(0)
            .checked_sub(start.offset.unwrap_or(0))?
            .checked_add(1)?
    } else if start.offset.is_some() || end.offset.is_some() {
        return None;
    } else if start.base < 0 && end.base > 0 {
        // No position 0 between `-1` and `1`.
        end.base.checked_sub(start.base)?
    } else {
        end.base.checked_sub(start.base)?.checked_add(1)?
    };
    (span >= 1).then_some(span)
}

/// Read genomic endpoints without narrowing their unsigned coordinates.
fn genomic_span_endpoints(variant: &HgvsVariant) -> Option<(u64, u64)> {
    let location = match variant {
        HgvsVariant::Genome(v) => &v.loc_edit.location,
        HgvsVariant::Mt(v) => &v.loc_edit.location,
        HgvsVariant::Circular(v) => &v.loc_edit.location,
        _ => return None,
    };
    Some((location.start.inner()?.base, location.end.inner()?.base))
}

/// Inclusive linear span, retaining signed reversed-interval behavior on `g.`.
fn linear_genomic_span(start: u64, end: u64) -> Option<i64> {
    i64::try_from(i128::from(end) - i128::from(start) + 1).ok()
}

/// Compute the span of the affected region from the interval.
///
/// Used for deletion/duplication/delins length calculations; not used for
/// insertions, whose length comes from the inserted sequence rather than the
/// flanking positions.
///
/// `c.`/`n.`/`r.` intervals go through [`tx_frame_span`], which accounts for
/// the missing position 0, intronic offsets and `*N` numbering, and returns
/// `None` where the span needs the transcript's structure.
///
/// Returns `None` for mitochondrial (`m.`) and circular (`o.`) variants where
/// `end < start`, which represent origin-crossing intervals whose span depends
/// on the contig length (not available here — see [`compute_span_with_provider`]).
fn compute_span(variant: &HgvsVariant) -> Option<i64> {
    if matches!(
        variant,
        HgvsVariant::Cds(_) | HgvsVariant::Tx(_) | HgvsVariant::Rna(_)
    ) {
        let (start, end) = tx_frame_endpoints(variant)?;
        return tx_frame_span(start, end);
    }
    let (start, end) = genomic_span_endpoints(variant)?;
    if end < start && matches!(variant, HgvsVariant::Circular(_) | HgvsVariant::Mt(_)) {
        return None;
    }
    linear_genomic_span(start, end)
}

/// Compute the net indel length (bases gained or lost) for a variant.
///
/// - Substitution: 0 (same number of bases)
/// - Deletion: -(span)
/// - Insertion: +(inserted length), or None if length is unknowable
/// - Delins: inserted_length - span, or None if inserted length is unknowable
/// - Duplication: +(span)
/// - DupIns: +(span + inserted_length), or None if the length is unknown or overflows
/// - Inversion: 0
/// - Identity: 0
///
/// Returns None if the indel length cannot be determined (e.g., uncertain inserted
/// sequence length, protein variants, unknown edits, or a `c.`/`n.`/`r.` range
/// whose span needs the transcript's structure — see [`tx_frame_span`]).
/// A deterministic net length outside the `i64` range also returns `None`.
pub fn get_indel_length(variant: &HgvsVariant) -> Option<i64> {
    indel_length_from_span(variant, compute_span)
}

/// The net indel length with `span` supplying the number of nucleotides the
/// interval covers. Shared by [`get_indel_length`], its provider sibling and
/// [`get_indel_length_base_arithmetic`], which differ only in the span, and by
/// the projector's frameshift fallback, which supplies a genome-frame span.
pub(crate) fn indel_length_from_span(
    variant: &HgvsVariant,
    span: impl Fn(&HgvsVariant) -> Option<i64>,
) -> Option<i64> {
    match get_na_edit(variant)? {
        NaEdit::Substitution { .. }
        | NaEdit::SubstitutionNoRef { .. }
        | NaEdit::Inversion { .. }
        | NaEdit::Identity { .. } => Some(0),
        NaEdit::Deletion { .. } => span(variant)?.checked_neg(),
        // N-padded deletion: size is a count of unknown bases — no deterministic
        // indel length.
        NaEdit::NPaddedDeletion { .. } => None,
        NaEdit::Duplication { .. } => Some(span(variant)?),
        NaEdit::Insertion { sequence } => inserted_sequence_len(sequence),
        NaEdit::BreakpointInsertion { sequence } => inserted_sequence_len(sequence),
        NaEdit::Delins { sequence, .. } => {
            // A counted payload can exceed i64 even when its net length fits.
            let inserted = i128::try_from(sequence.len()?).ok()?;
            let net = inserted.checked_sub(i128::from(span(variant)?))?;
            i64::try_from(net).ok()
        }
        // DupIns is a duplication of the interval span followed by an
        // insertion: net = duplicated span + inserted length, when both are
        // deterministic (the inserted length is unknown for non-literal
        // payloads, so `inserted_sequence_len` returns None there).
        NaEdit::DupIns { sequence } => span(variant)?.checked_add(inserted_sequence_len(sequence)?),
        _ => None,
    }
}

/// The net indel length computed with the span `end.base - start.base + 1` on
/// every axis, ignoring intronic offsets, the missing position 0 and `*N`
/// numbering — the arithmetic [`get_indel_length`] used before #2317.
///
/// This is **not** a correct nucleotide count for `c.`/`n.`/`r.` ranges (it reads
/// `c.-1_1del` as -3 and `c.100+5_100+7del` as -1). It exists only as the
/// fallback `ferro annotate-vcf`'s consequence classifier reads where
/// [`get_indel_length`] is `None` (a CDS-to-`*N` span), so those rows keep
/// their pre-#2317 consequence; changing them is out of scope for #2317. Do
/// not use it elsewhere.
pub(crate) fn get_indel_length_base_arithmetic(variant: &HgvsVariant) -> Option<i64> {
    if matches!(
        variant,
        HgvsVariant::Genome(_) | HgvsVariant::Mt(_) | HgvsVariant::Circular(_)
    ) {
        return get_indel_length(variant);
    }
    indel_length_from_span(variant, |v| {
        let start = get_variant_start(v)?;
        let end = get_variant_end(v)?;
        if end < start && matches!(v, HgvsVariant::Circular(_) | HgvsVariant::Mt(_)) {
            return None;
        }
        end.checked_sub(start)?.checked_add(1)
    })
}

/// Like [`compute_span`] but uses a provider to compute the wraparound length on
/// `m.`/`o.` ranges where `end < start`.
///
/// Wraparound span = `(L − start + 1) + end` where `L` is the contig length returned by
/// [`ReferenceProvider::get_sequence_length`]. Returns `None` if the variant has no
/// accession, no positions, or the provider has no length for the accession.
fn compute_span_with_provider<P: ReferenceProvider + ?Sized>(
    variant: &HgvsVariant,
    provider: &P,
) -> Option<i64> {
    if matches!(
        variant,
        HgvsVariant::Cds(_) | HgvsVariant::Tx(_) | HgvsVariant::Rna(_)
    ) {
        // The transcript-frame axes need no provider (#2317).
        return compute_span(variant);
    }
    let (start, end) = genomic_span_endpoints(variant)?;
    if end >= start {
        return linear_genomic_span(start, end);
    }
    if !matches!(variant, HgvsVariant::Circular(_) | HgvsVariant::Mt(_)) {
        return None;
    }
    let acc = variant.accession()?;
    let length = provider.get_sequence_length(&acc.to_string()).ok()?;
    // Wraparound is only meaningful when both endpoints are positive 1-based
    // positions and `start` lies within the contig. Out-of-range inputs
    // (e.g. `m.16600_5del` on a 16569 bp contig) would otherwise produce a
    // zero/negative span from `(L − start + 1) + end`.
    if start < 1 || end < 1 || start > length {
        return None;
    }
    i64::try_from(i128::from(length) - i128::from(start) + 1 + i128::from(end)).ok()
}

/// Like [`get_indel_length`] but uses a provider so wraparound `m.`/`o.` ranges compute
/// the spec-correct circular span via [`compute_span_with_provider`].
pub fn get_indel_length_with_provider<P: ReferenceProvider + ?Sized>(
    variant: &HgvsVariant,
    provider: &P,
) -> Option<i64> {
    indel_length_from_span(variant, |v| compute_span_with_provider(v, provider))
}

/// Get the length of an inserted sequence, if deterministic and representable as `i64`.
fn inserted_sequence_len(seq: &InsertedSequence) -> Option<i64> {
    i64::try_from(seq.len()?).ok()
}

/// Re-export of `crate::hgvs::variant::is_frameshift`. Lives in `hgvs::variant`
/// so core code (e.g. `crate::project`) does not need to depend on the
/// Python-bindings helper module.
///
/// Note: `is_frameshift` calls [`get_indel_length`] (the no-provider path),
/// which returns `None` for wraparound `m.`/`o.` ranges — so `is_frameshift`
/// returns `false` on those variants. For provider-backed wraparound-aware
/// detection, use [`is_frameshift_with_provider`] instead.
pub use crate::hgvs::variant::{is_frameshift, is_frameshift_with_provider};

/// Get the number of sub-variants in an allele, or 1 for simple variants.
pub fn get_num_variants(variant: &HgvsVariant) -> usize {
    match variant {
        HgvsVariant::Allele(a) => a.variants.len(),
        _ => 1,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hgvs::edit::{Base, MethylationStatus};
    use crate::parse_hgvs;

    // ===== variant_type_str Tests =====

    #[test]
    fn test_variant_type_str_genomic() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(variant_type_str(&variant), "genomic");
    }

    #[test]
    fn test_variant_type_str_coding() {
        let variant = parse_hgvs("NM_000088.3:c.100A>G").unwrap();
        assert_eq!(variant_type_str(&variant), "coding");
    }

    #[test]
    fn test_variant_type_str_non_coding() {
        let variant = parse_hgvs("NR_000001.1:n.100A>G").unwrap();
        assert_eq!(variant_type_str(&variant), "non_coding");
    }

    #[test]
    fn test_variant_type_str_protein() {
        let variant = parse_hgvs("NP_000001.1:p.Val100Glu").unwrap();
        assert_eq!(variant_type_str(&variant), "protein");
    }

    #[test]
    fn test_variant_type_str_rna() {
        let variant = parse_hgvs("NM_000088.3:r.100a>g").unwrap();
        assert_eq!(variant_type_str(&variant), "rna");
    }

    #[test]
    fn test_variant_type_str_mitochondrial() {
        let variant = parse_hgvs("NC_012920.1:m.100A>G").unwrap();
        assert_eq!(variant_type_str(&variant), "mitochondrial");
    }

    #[test]
    fn test_variant_type_str_circular() {
        let variant = parse_hgvs("NC_001416.1:o.100A>G").unwrap();
        assert_eq!(variant_type_str(&variant), "circular");
    }

    #[test]
    fn test_variant_type_str_supernumerary() {
        let variant = parse_hgvs("NC_000023.11:g.pter_qtersup").unwrap();
        assert_eq!(variant_type_str(&variant), "supernumerary");
    }

    #[test]
    fn test_variant_type_str_null_allele() {
        let variant = HgvsVariant::NullAllele;
        assert_eq!(variant_type_str(&variant), "null_allele");
    }

    #[test]
    fn test_variant_type_str_unknown_allele() {
        let variant = HgvsVariant::UnknownAllele;
        assert_eq!(variant_type_str(&variant), "unknown_allele");
    }

    // ===== na_edit_type_str Tests =====

    #[test]
    fn test_na_edit_type_str_substitution() {
        let edit = NaEdit::Substitution {
            reference: Base::A,
            alternative: Base::G,
        };
        assert_eq!(na_edit_type_str(&edit), "substitution");
    }

    #[test]
    fn test_na_edit_type_str_deletion() {
        let edit = NaEdit::Deletion {
            sequence: None,
            length: None,
        };
        assert_eq!(na_edit_type_str(&edit), "deletion");
    }

    #[test]
    fn test_na_edit_type_str_duplication() {
        let edit = NaEdit::Duplication {
            sequence: None,
            length: None,
            uncertain_extent: None,
        };
        assert_eq!(na_edit_type_str(&edit), "duplication");
    }

    #[test]
    fn test_na_edit_type_str_insertion() {
        use crate::hgvs::edit::{InsertedSequence, Sequence};
        use std::str::FromStr;
        let edit = NaEdit::Insertion {
            sequence: InsertedSequence::Literal(Sequence::from_str("ATG").unwrap()),
        };
        assert_eq!(na_edit_type_str(&edit), "insertion");
    }

    #[test]
    fn test_na_edit_type_str_delins() {
        use crate::hgvs::edit::{InsertedSequence, Sequence};
        use std::str::FromStr;
        let edit = NaEdit::Delins {
            sequence: InsertedSequence::Literal(Sequence::from_str("ATG").unwrap()),
            deleted: None,
            deleted_length: None,
            substitution_reference: None,
        };
        assert_eq!(na_edit_type_str(&edit), "delins");
    }

    #[test]
    fn test_na_edit_type_str_inversion() {
        let edit = NaEdit::Inversion {
            sequence: None,
            length: None,
        };
        assert_eq!(na_edit_type_str(&edit), "inversion");
    }

    #[test]
    fn test_na_edit_type_str_repeat() {
        use crate::hgvs::edit::RepeatCount;
        let edit = NaEdit::Repeat {
            sequence: None,
            count: RepeatCount::Exact(10),
            additional_counts: Vec::new(),
            trailing: None,
        };
        assert_eq!(na_edit_type_str(&edit), "repeat");
    }

    #[test]
    fn test_na_edit_type_str_identity() {
        let edit = NaEdit::Identity {
            sequence: None,
            whole_entity: false,
        };
        assert_eq!(na_edit_type_str(&edit), "identity");
    }

    #[test]
    fn test_na_edit_type_str_unknown() {
        let edit = NaEdit::Unknown {
            whole_entity: false,
        };
        assert_eq!(na_edit_type_str(&edit), "unknown");
    }

    #[test]
    fn test_na_edit_type_str_methylation() {
        let edit = NaEdit::Methylation {
            status: MethylationStatus::GainOfMethylation,
        };
        assert_eq!(na_edit_type_str(&edit), "methylation");
    }

    #[test]
    fn test_na_edit_type_str_npadded_deletion() {
        use crate::hgvs::edit::RepeatCount;
        let edit = NaEdit::NPaddedDeletion {
            count: RepeatCount::Exact(15),
        };
        assert_eq!(na_edit_type_str(&edit), "deletion");
    }

    #[test]
    fn test_get_indel_length_npadded_deletion() {
        // N-padded deletion has an uncertain count of deleted bases, so
        // get_indel_length must return None (not Some(0) or any deterministic value).
        let variant = parse_hgvs("NM_000333.3:c.(4_246)delN[15]").expect("must parse delN[15]");
        assert_eq!(get_indel_length(&variant), None);
    }

    // The four `test_parse_direction_*` tests that stood here moved to
    // `normalize::config`'s test module when `parse_direction` was deleted
    // with the Python `direction=` keywords. They are re-pointed at the
    // retained internal `FromStr` impl, so the coverage is relocated rather
    // than dropped; `test_parse_direction_unrecognized_is_none` became
    // `test_parse_direction_unrecognized_is_err`, since `FromStr` reports the
    // same refusal as an `Err` rather than a `None`.

    // ===== get_variant_reference Tests =====

    #[test]
    fn test_get_variant_reference_genomic() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(get_variant_reference(&variant).unwrap(), "NC_000001.11");
    }

    #[test]
    fn test_get_variant_reference_coding() {
        let variant = parse_hgvs("NM_000088.3:c.100A>G").unwrap();
        assert_eq!(get_variant_reference(&variant).unwrap(), "NM_000088.3");
    }

    #[test]
    fn test_get_variant_reference_protein() {
        let variant = parse_hgvs("NP_000001.1:p.Val100Glu").unwrap();
        assert_eq!(get_variant_reference(&variant).unwrap(), "NP_000001.1");
    }

    #[test]
    fn test_get_variant_reference_null_allele() {
        let variant = HgvsVariant::NullAllele;
        assert!(get_variant_reference(&variant).is_err());
    }

    #[test]
    fn test_get_variant_reference_unknown_allele() {
        let variant = HgvsVariant::UnknownAllele;
        assert!(get_variant_reference(&variant).is_err());
    }

    // ===== get_variant_edit_type Tests =====

    #[test]
    fn test_get_variant_edit_type_substitution() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(get_variant_edit_type(&variant), "substitution");
    }

    #[test]
    fn test_get_variant_edit_type_deletion() {
        let variant = parse_hgvs("NC_000001.11:g.12345del").unwrap();
        assert_eq!(get_variant_edit_type(&variant), "deletion");
    }

    #[test]
    fn test_get_variant_edit_type_duplication() {
        let variant = parse_hgvs("NC_000001.11:g.12345dup").unwrap();
        assert_eq!(get_variant_edit_type(&variant), "duplication");
    }

    #[test]
    fn test_get_variant_edit_type_insertion() {
        let variant = parse_hgvs("NC_000001.11:g.12345_12346insATG").unwrap();
        assert_eq!(get_variant_edit_type(&variant), "insertion");
    }

    #[test]
    fn test_get_variant_edit_type_delins() {
        let variant = parse_hgvs("NC_000001.11:g.12345_12350delinsATG").unwrap();
        assert_eq!(get_variant_edit_type(&variant), "delins");
    }

    #[test]
    fn test_get_variant_edit_type_inversion() {
        let variant = parse_hgvs("NC_000001.11:g.12345_12350inv").unwrap();
        assert_eq!(get_variant_edit_type(&variant), "inversion");
    }

    #[test]
    fn test_get_variant_edit_type_protein() {
        let variant = parse_hgvs("NP_000001.1:p.Val100Glu").unwrap();
        assert_eq!(get_variant_edit_type(&variant), "protein");
    }

    #[test]
    fn test_get_variant_edit_type_null() {
        let variant = HgvsVariant::NullAllele;
        assert_eq!(get_variant_edit_type(&variant), "null");
    }

    #[test]
    fn test_get_variant_edit_type_unknown() {
        let variant = HgvsVariant::UnknownAllele;
        assert_eq!(get_variant_edit_type(&variant), "unknown");
    }

    // ===== Position Accessor Tests =====

    #[test]
    fn test_get_variant_start_genomic() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(get_variant_start(&variant), Some(12345));
    }

    #[test]
    fn test_get_variant_start_coding() {
        let variant = parse_hgvs("NM_000088.3:c.100A>G").unwrap();
        assert_eq!(get_variant_start(&variant), Some(100));
    }

    #[test]
    fn test_get_variant_start_coding_intronic() {
        let variant = parse_hgvs("NM_000088.3:c.93+1G>T").unwrap();
        assert_eq!(get_variant_start(&variant), Some(93));
    }

    #[test]
    fn test_get_variant_end_range() {
        let variant = parse_hgvs("NC_000001.11:g.12345_12350del").unwrap();
        assert_eq!(get_variant_start(&variant), Some(12345));
        assert_eq!(get_variant_end(&variant), Some(12350));
    }

    #[test]
    fn test_get_variant_end_point() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(get_variant_end(&variant), Some(12345));
    }

    #[test]
    fn test_get_variant_offset_intronic() {
        let variant = parse_hgvs("NM_000088.3:c.93+1G>T").unwrap();
        assert_eq!(get_variant_offset(&variant), Some(1));
    }

    #[test]
    fn test_get_variant_offset_exonic() {
        let variant = parse_hgvs("NM_000088.3:c.100A>G").unwrap();
        assert_eq!(get_variant_offset(&variant), None);
    }

    #[test]
    fn test_get_variant_offset_genomic() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(get_variant_offset(&variant), None);
    }

    #[test]
    fn test_get_variant_start_allele_multi() {
        // Multi-sub-variant alleles have ambiguous start; return None.
        let variant = parse_hgvs("NM_000088.3:c.[100A>G;200C>T]").unwrap();
        assert_eq!(get_variant_start(&variant), None);
        assert_eq!(get_variant_end(&variant), None);
    }

    #[test]
    fn test_get_variant_start_allele_single() {
        // Single-sub-variant alleles delegate to that sub-variant.
        let variant = parse_hgvs("NM_000088.3:c.[100A>G]").unwrap();
        assert_eq!(get_variant_start(&variant), Some(100));
        assert_eq!(get_variant_end(&variant), Some(100));
    }

    #[test]
    fn test_get_variant_start_noncoding() {
        let variant = parse_hgvs("NR_046018.2:n.100A>G").unwrap();
        assert_eq!(get_variant_start(&variant), Some(100));
        assert_eq!(get_variant_end(&variant), Some(100));
    }

    #[test]
    fn test_get_variant_offset_noncoding_intronic() {
        let variant = parse_hgvs("NR_046018.2:n.100+5A>G").unwrap();
        assert_eq!(get_variant_start(&variant), Some(100));
        assert_eq!(get_variant_offset(&variant), Some(5));
    }

    #[test]
    fn test_get_variant_start_rna() {
        let variant = parse_hgvs("NM_000088.3:r.100a>g").unwrap();
        assert_eq!(get_variant_start(&variant), Some(100));
        assert_eq!(get_variant_end(&variant), Some(100));
    }

    #[test]
    fn test_get_variant_offset_rna_intronic() {
        let variant = parse_hgvs("NM_000088.3:r.100+5a>g").unwrap();
        assert_eq!(get_variant_offset(&variant), Some(5));
    }

    #[test]
    fn test_get_variant_start_utr3() {
        // c.*5A>G (3' UTR) returns the same base value as c.5A>G — the `*`
        // marker is not exposed by start/end.
        let utr = parse_hgvs("NM_000088.3:c.*5A>G").unwrap();
        let cds = parse_hgvs("NM_000088.3:c.5A>G").unwrap();
        assert_eq!(get_variant_start(&utr), Some(5));
        assert_eq!(get_variant_start(&cds), Some(5));
    }

    #[test]
    fn test_get_variant_start_protein_is_none() {
        let variant = parse_hgvs("NP_000001.1:p.Val100Glu").unwrap();
        assert_eq!(get_variant_start(&variant), None);
        assert_eq!(get_variant_end(&variant), None);
        assert_eq!(get_variant_offset(&variant), None);
        assert_eq!(get_indel_length(&variant), None);
    }

    #[test]
    fn test_get_variant_start_null_allele_is_none() {
        let variant = HgvsVariant::NullAllele;
        assert_eq!(get_variant_start(&variant), None);
        assert_eq!(get_variant_end(&variant), None);
    }

    #[test]
    fn test_get_variant_start_unknown_allele_is_none() {
        let variant = HgvsVariant::UnknownAllele;
        assert_eq!(get_variant_start(&variant), None);
        assert_eq!(get_variant_end(&variant), None);
    }

    // ===== Edit Accessor Tests =====

    #[test]
    fn test_get_substitution_bases() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(get_substitution_bases(&variant), Some(('A', 'G')));
    }

    #[test]
    fn test_get_substitution_bases_not_sub() {
        let variant = parse_hgvs("NC_000001.11:g.12345del").unwrap();
        assert_eq!(get_substitution_bases(&variant), None);
    }

    #[test]
    fn test_is_identity_true() {
        let variant = parse_hgvs("NM_000088.3:c.100=").unwrap();
        assert!(is_identity(&variant));
    }

    #[test]
    fn test_is_identity_false() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert!(!is_identity(&variant));
    }

    // ===== Indel Length Tests =====

    #[test]
    fn test_indel_length_substitution() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(get_indel_length(&variant), Some(0));
    }

    #[test]
    fn test_indel_length_deletion_point() {
        let variant = parse_hgvs("NC_000001.11:g.12345del").unwrap();
        assert_eq!(get_indel_length(&variant), Some(-1));
    }

    #[test]
    fn test_indel_length_deletion_range() {
        let variant = parse_hgvs("NC_000001.11:g.12345_12350del").unwrap();
        assert_eq!(get_indel_length(&variant), Some(-6));
    }

    #[test]
    fn test_indel_length_insertion() {
        let variant = parse_hgvs("NC_000001.11:g.12345_12346insATG").unwrap();
        assert_eq!(get_indel_length(&variant), Some(3));
    }

    #[test]
    fn test_indel_length_delins() {
        // delins replaces 6 bases with 4 bases → net -2
        let variant = parse_hgvs("NC_000001.11:g.12345_12350delinsATTT").unwrap();
        assert_eq!(get_indel_length(&variant), Some(-2));
    }

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn test_indel_length_counted_delins_checked_net() {
        let provider = crate::reference::MockProvider::new();
        for (count, expected) in [
            (9_223_372_036_854_775_809_u64, Some(i64::MAX - 1)),
            (9_223_372_036_854_775_810, Some(i64::MAX)),
            (9_223_372_036_854_775_811, None),
            (u64::MAX, None),
        ] {
            for location in [
                "NM_000088.3:c.100+5_100+7",
                "NR_046018.2:n.100+5_100+7",
                "NM_000088.3:r.100+5_100+7",
                "NC_000001.11:g.100_102",
            ] {
                let input = format!("{location}delins{count}");
                let variant = parse_hgvs(&input).unwrap();
                assert_eq!(get_indel_length(&variant), expected, "{input}");
                assert_eq!(
                    get_indel_length_with_provider(&variant, &provider),
                    expected,
                    "{input} with provider"
                );
            }
        }
    }

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn test_indel_length_counted_insertions_do_not_wrap() {
        use crate::hgvs::uncertainty::Mu;

        let original = parse_hgvs("NM_000088.3:c.100_101ins9223372036854775808").unwrap();
        let Some(NaEdit::Insertion { sequence }) = get_na_edit(&original) else {
            panic!("expected insertion");
        };
        let provider = crate::reference::MockProvider::new();
        for edit in [
            NaEdit::Insertion {
                sequence: sequence.clone(),
            },
            NaEdit::BreakpointInsertion {
                sequence: sequence.clone(),
            },
            NaEdit::DupIns {
                sequence: sequence.clone(),
            },
        ] {
            let mut variant = original.clone();
            let HgvsVariant::Cds(v) = &mut variant else {
                panic!("expected coding variant");
            };
            v.loc_edit.edit = Mu::Certain(edit);
            assert_eq!(get_indel_length(&variant), None);
            assert_eq!(get_indel_length_with_provider(&variant, &provider), None);
        }
    }

    #[test]
    fn test_indel_length_duplication_point() {
        let variant = parse_hgvs("NC_000001.11:g.12345dup").unwrap();
        assert_eq!(get_indel_length(&variant), Some(1));
    }

    #[test]
    fn test_indel_length_duplication_range() {
        let variant = parse_hgvs("NC_000001.11:g.12345_12347dup").unwrap();
        assert_eq!(get_indel_length(&variant), Some(3));
    }

    #[test]
    fn test_indel_length_inversion() {
        let variant = parse_hgvs("NC_000001.11:g.12345_12350inv").unwrap();
        assert_eq!(get_indel_length(&variant), Some(0));
    }

    /// Build a coding variant whose interval spans `c.100_102` (span 3) carrying
    /// the given `DupIns` inserted sequence. `dupins` cannot be parsed (the
    /// parser rejects it via `validate_no_dupins`), and it is only ever
    /// constructed internally as a normalization intermediate — so we parse a
    /// real coding `dup` over the same interval and swap in the `DupIns` edit.
    fn make_cds_dupins(inserted: &str) -> HgvsVariant {
        use crate::hgvs::edit::Sequence;
        use crate::hgvs::uncertainty::Mu;
        use std::str::FromStr;

        let mut variant = parse_hgvs("NM_000088.3:c.100_102dup").unwrap();
        let edit = NaEdit::DupIns {
            sequence: InsertedSequence::Literal(Sequence::from_str(inserted).unwrap()),
        };
        match &mut variant {
            HgvsVariant::Cds(v) => v.loc_edit.edit = Mu::Certain(edit),
            _ => panic!("expected a coding variant"),
        }
        variant
    }

    #[test]
    fn test_indel_length_dupins_frameshift() {
        // DupIns net length = duplicated interval span (3) + inserted length (2)
        // = 5, which is not a multiple of 3 → frameshift.
        let variant = make_cds_dupins("AT");
        assert_eq!(get_indel_length(&variant), Some(5));
        assert!(is_frameshift(&variant));
    }

    #[test]
    fn test_indel_length_dupins_inframe() {
        // DupIns net length = duplicated interval span (3) + inserted length (3)
        // = 6, a multiple of 3 → in-frame (not a frameshift).
        let variant = make_cds_dupins("ATG");
        assert_eq!(get_indel_length(&variant), Some(6));
        assert!(!is_frameshift(&variant));
    }

    #[test]
    fn test_indel_length_dupins_checked_boundary() {
        use crate::hgvs::interval::CdsInterval;
        use crate::hgvs::location::CdsPos;

        let provider = crate::reference::MockProvider::new();
        for (inserted, expected) in [("A", Some(i64::MAX)), ("AT", None)] {
            let mut variant = make_cds_dupins(inserted);
            let HgvsVariant::Cds(v) = &mut variant else {
                panic!("expected a coding variant");
            };
            v.loc_edit.location = CdsInterval::new(
                CdsPos::with_offset(100, 1),
                CdsPos::with_offset(100, i64::MAX - 1),
            );
            assert_eq!(get_indel_length(&variant), expected, "{inserted}");
            assert_eq!(
                get_indel_length_with_provider(&variant, &provider),
                expected,
                "{inserted} with provider"
            );
        }
    }

    #[test]
    fn test_indel_length_insertion_count_is_none() {
        // ins10 specifies a count, not a literal sequence — but the count is
        // a known length, so we still report it.
        let variant = parse_hgvs("NC_000001.11:g.12345_12346ins10").unwrap();
        assert_eq!(get_indel_length(&variant), Some(10));
    }

    #[test]
    fn test_indel_length_insertion_range_is_none() {
        // ins(10_20) has unknown exact length — must return None.
        let variant = parse_hgvs("NC_000001.11:g.12345_12346ins(10_20)").unwrap();
        assert_eq!(get_indel_length(&variant), None);
    }

    /// Exercise unsigned endpoints without allocating a genomic reference.
    #[test]
    fn test_indel_length_extreme_genomic_spans() {
        use crate::hgvs::interval::Interval;
        use crate::hgvs::location::GenomePos;

        let provider = crate::reference::MockProvider::new();
        let max = i64::MAX as u64;
        for axis in ["g", "m", "o"] {
            for (start, end, span) in [
                (max - 1, max + 2, Some(4_i64)),
                (max + 10, max + 12, Some(3)),
                (u64::MAX - 3, u64::MAX, Some(4)),
                (1, max, Some(i64::MAX)),
                (1, max + 1, None),
                (1, u64::MAX, None),
            ] {
                for (edit, expected) in [
                    ("del", span.and_then(i64::checked_neg)),
                    ("dup", span),
                    ("delinsA", span.and_then(|n| 1_i64.checked_sub(n))),
                ] {
                    let input = format!("NC_000001.11:{axis}.1_4{edit}");
                    let mut variant = parse_hgvs(&input).unwrap();
                    let location = match &mut variant {
                        HgvsVariant::Genome(v) => &mut v.loc_edit.location,
                        HgvsVariant::Mt(v) => &mut v.loc_edit.location,
                        HgvsVariant::Circular(v) => &mut v.loc_edit.location,
                        _ => panic!("expected genomic coordinates"),
                    };
                    *location = Interval::new(GenomePos::new(start), GenomePos::new(end));
                    let label = format!("{axis}.{start}_{end}{edit}");
                    assert_eq!(get_indel_length(&variant), expected, "{label}");
                    assert_eq!(
                        get_indel_length_with_provider(&variant, &provider),
                        expected,
                        "{label} with provider"
                    );
                    assert_eq!(
                        get_indel_length_base_arithmetic(&variant),
                        expected,
                        "{label} legacy"
                    );
                }
            }
        }
    }

    #[test]
    fn test_indel_length_reversed_genomic_spans() {
        use crate::hgvs::interval::Interval;
        use crate::hgvs::location::GenomePos;

        let provider = crate::reference::MockProvider::new();
        for axis in ["g", "m", "o"] {
            for (start, end, span) in [
                (10_u64, 4_u64, Some(-5_i64)),
                (i64::MAX as u64 + 2, i64::MAX as u64 - 1, Some(-2)),
                (i64::MAX as u64 + 4, 2, Some(i64::MIN)),
                (u64::MAX, 1, None),
            ] {
                for (edit, net) in [("dup", span), ("del", span.and_then(i64::checked_neg))] {
                    let mut variant =
                        parse_hgvs(&format!("NC_000001.11:{axis}.1_4{edit}")).unwrap();
                    let location = match &mut variant {
                        HgvsVariant::Genome(v) => &mut v.loc_edit.location,
                        HgvsVariant::Mt(v) => &mut v.loc_edit.location,
                        HgvsVariant::Circular(v) => &mut v.loc_edit.location,
                        _ => panic!("expected genomic coordinates"),
                    };
                    *location = Interval::new(GenomePos::new(start), GenomePos::new(end));
                    let expected = if axis == "g" { net } else { None };
                    assert_eq!(
                        get_indel_length(&variant),
                        expected,
                        "{axis} {start} {end} {edit}"
                    );
                    assert_eq!(
                        get_indel_length_base_arithmetic(&variant),
                        expected,
                        "{axis} legacy"
                    );
                    assert_eq!(
                        get_indel_length_with_provider(&variant, &provider),
                        None,
                        "{axis} provider"
                    );
                }
            }
        }
    }

    #[test]
    fn test_indel_length_extreme_circular_provider_spans() {
        use crate::hgvs::interval::Interval;
        use crate::hgvs::location::GenomePos;
        use crate::reference::Transcript;
        use crate::FerroError;
        use std::sync::Arc;

        struct LengthOnly(u64);
        impl ReferenceProvider for LengthOnly {
            fn get_transcript(&self, _id: &str) -> Result<Arc<Transcript>, FerroError> {
                panic!("span must not fetch a transcript")
            }
            fn get_sequence(
                &self,
                _id: &str,
                _start: u64,
                _end: u64,
            ) -> Result<String, FerroError> {
                panic!("span must not allocate reference bases")
            }
            fn get_sequence_length(&self, _id: &str) -> Result<u64, FerroError> {
                Ok(self.0)
            }
        }

        for axis in ["m", "o"] {
            for (length, start, end, expected) in [
                (100, 90, 5, Some(-16)),
                (u64::MAX, u64::MAX - 2, 2, Some(-5)),
                (i64::MAX as u64 + 10, i64::MAX as u64 + 8, 2, Some(-5)),
                (u64::MAX, i64::MAX as u64 + 2, i64::MAX as u64 - 1, None),
                (10, 11, 2, None),
                (10, 5, 0, None),
            ] {
                let mut variant = parse_hgvs(&format!("NC_000001.11:{axis}.1_4del")).unwrap();
                let location = match &mut variant {
                    HgvsVariant::Mt(v) => &mut v.loc_edit.location,
                    HgvsVariant::Circular(v) => &mut v.loc_edit.location,
                    _ => panic!("expected circular coordinates"),
                };
                *location = Interval::new(GenomePos::new(start), GenomePos::new(end));
                assert_eq!(
                    get_indel_length(&variant),
                    None,
                    "{axis} needs contig length"
                );
                assert_eq!(
                    get_indel_length_with_provider(&variant, &LengthOnly(length)),
                    expected,
                    "{axis} length={length}, start={start}, end={end}"
                );
            }
        }
    }

    #[test]
    fn test_indel_length_circular_normal() {
        // Non-wrap-around circular variants compute span normally.
        let variant = parse_hgvs("NC_001416.1:o.100_105del").unwrap();
        assert_eq!(get_indel_length(&variant), Some(-6));
    }

    #[test]
    fn test_indel_length_circular_wraparound_is_none() {
        // Origin-crossing circular intervals (end < start) have an unknowable
        // span without contig length, so indel_length must be None. The parser
        // currently rejects wrap-around at the syntax level, but this guard is
        // defensive for programmatic construction or future parser changes.
        let mut variant = parse_hgvs("NC_001416.1:o.197_4344del").unwrap();
        if let HgvsVariant::Circular(ref mut v) = variant {
            std::mem::swap(&mut v.loc_edit.location.start, &mut v.loc_edit.location.end);
        } else {
            panic!("expected Circular variant");
        }
        assert_eq!(get_variant_start(&variant), Some(4344));
        assert_eq!(get_variant_end(&variant), Some(197));
        assert_eq!(get_indel_length(&variant), None);
        assert!(!is_frameshift(&variant));
    }

    // ===== Transcript-frame span Tests (#2317) =====

    /// `(input, expected indel_length)` for `c.`/`n.`/`r.` ranges whose span
    /// is not `end.base - start.base + 1`: HGVS has no position 0, intronic
    /// offsets count, and `*N` / intron-crossing ranges need transcript
    /// structure (`None`). Apart from the controls, every row was measured
    /// wrong on `origin/main` at `f1a4c197e`; most come from #2317's table.
    /// The expected values are the spec's nucleotide counts.
    const TX_FRAME_SPAN_CASES: &[(&str, Option<i64>)] = &[
        // Controls that were already right.
        ("NM_000088.3:c.1_2del", Some(-2)),
        ("NM_000088.3:c.*1_*3del", Some(-3)),
        ("NM_000088.3:c.-3_-1del", Some(-3)),
        ("NM_000088.3:c.100del", Some(-1)),
        // 5'UTR -> CDS: no c.0 between c.-1 and c.1.
        ("NM_000088.3:c.-1_1del", Some(-2)),
        ("NM_000088.3:c.-1_1delGT", Some(-2)),
        ("NM_000088.3:c.-2_1del", Some(-3)),
        ("NM_000088.3:c.-1_2del", Some(-3)),
        ("NM_000088.3:c.-1_1dup", Some(2)),
        ("NM_000088.3:c.-1_1delinsA", Some(-1)),
        // Offsets on one shared base: the offsets are the positions.
        ("NM_000088.3:c.100+5_100+6del", Some(-2)),
        ("NM_000088.3:c.100+5_100+7del", Some(-3)),
        ("NM_000088.3:c.100+5_100+6dup", Some(2)),
        ("NM_000088.3:c.100_100+1del", Some(-2)),
        ("NM_000088.3:c.101-2_101del", Some(-3)),
        ("NM_000088.3:c.-5+1_-5+3del", Some(-3)),
        // Need the intron length or the CDS length: unknowable here.
        ("NM_000088.3:c.100+1_101-1del", None),
        ("NM_000088.3:c.99_100+1del", None),
        ("NM_000088.3:c.4398_*2del", None),
        ("NM_000088.3:c.-2_*2del", None),
        // Exon-boundary, cross-anchor: the span depends on where the exon
        // junction falls, for every edit that reads the span.
        ("NM_000088.3:c.101-1_102del", None),
        ("NM_000088.3:c.101-1_102delinsA", None),
        ("NM_000088.3:c.101-1_102dup", None),
        // `*N` with offsets: one shared `*` base, so the offsets give the span;
        // a plain base paired with an offset `*` base still needs the CDS length.
        ("NM_000088.3:c.*1+1_*1+3del", Some(-3)),
        ("NM_000088.3:c.*5-3_*5-1del", Some(-3)),
        ("NM_000088.3:c.*1+1_*1+3dup", Some(3)),
        ("NM_000088.3:c.4398_*1+1del", None),
        // Unknown offsets carry no distance, on either end.
        ("NM_000088.3:c.100+?_100+5del", None),
        ("NM_000088.3:c.100+5_100+?del", None),
        ("NM_000088.3:c.100-?_100+5del", None),
        // Reversed on one shared anchor: the end precedes the start.
        ("NM_000088.3:c.100+5_100+3del", None),
        // n. and r. share the arithmetic.
        ("NR_046018.2:n.-1_1del", Some(-2)),
        ("NR_046018.2:n.100+5_100+6del", Some(-2)),
        ("NR_046018.2:n.100+1_101-1del", None),
        ("NM_000088.3:r.-1_1del", Some(-2)),
        ("NM_000088.3:r.100+5_100+6del", Some(-2)),
        ("NM_000088.3:r.100+1_101-1del", None),
    ];

    #[test]
    fn test_indel_length_tx_frame_spans() {
        // An empty provider: the transcript-frame arms must not need it.
        let provider = crate::reference::mock::MockProvider::new();
        let mut wrong = Vec::new();
        for &(input, expected) in TX_FRAME_SPAN_CASES {
            let variant = parse_hgvs(input).unwrap_or_else(|e| panic!("{input}: {e}"));
            let got = get_indel_length(&variant);
            let got_provider = get_indel_length_with_provider(&variant, &provider);
            if got != expected || got_provider != expected {
                wrong.push(format!(
                    "{input}: expected {expected:?}, got {got:?} / with_provider {got_provider:?}"
                ));
            }
            // `is_frameshift` is `len % 3 != 0` on a known, non-zero length.
            let fs = matches!(expected, Some(n) if n % 3 != 0);
            if is_frameshift(&variant) != fs
                || is_frameshift_with_provider(&variant, &provider) != fs
            {
                wrong.push(format!("{input}: is_frameshift should be {fs}"));
            }
        }
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    }

    /// A zero offset is exonic (`CdsPos::is_intronic` is `false` for
    /// `Some(0)`), so it must not make a cross-base span unknown. Parsing never
    /// produces `Some(0)`, but a programmatically built position can.
    #[test]
    fn test_tx_frame_span_zero_offset_is_exonic() {
        let mut v = parse_hgvs("NM_000088.3:c.99_100del").unwrap();
        let HgvsVariant::Cds(cds) = &mut v else {
            unreachable!()
        };
        cds.loc_edit.location.start =
            crate::hgvs::interval::UncertainBoundary::certain(CdsPos::with_offset(99, 0));
        assert_eq!(get_indel_length(&v), Some(-2));
        let mut v = parse_hgvs("NR_046018.2:n.99_100del").unwrap();
        let HgvsVariant::Tx(tx) = &mut v else {
            unreachable!()
        };
        tx.loc_edit.location.end =
            crate::hgvs::interval::UncertainBoundary::certain(TxPos::with_offset(100, 0));
        assert_eq!(get_indel_length(&v), Some(-2));
    }

    /// Invariants over a grid of `c.` endpoint shapes, independent of the
    /// table above: whenever a span is known, a deletion loses exactly the
    /// bases a duplication of the same interval gains, a one-base delins nets
    /// `1 - span`, and the span is at least 1. Endpoints mix the 5'UTR, the
    /// CDS, `*N` and intronic offsets, so every arm of `tx_frame_span` is hit,
    /// including the reversed and cross-zone pairs that must give `None`.
    #[test]
    fn test_tx_frame_span_edit_invariants() {
        let points = [
            "-3", "-1", "1", "2", "100", "-5+1", "-5+3", "100+1", "100+5", "100-2", "101-1", "*1",
            "*3", "*1+1", "*1-2",
        ];
        let mut known = 0;
        for start in points {
            for end in points {
                let del = parse_hgvs(&format!("NM_000088.3:c.{start}_{end}del"));
                let dup = parse_hgvs(&format!("NM_000088.3:c.{start}_{end}dup"));
                let delins = parse_hgvs(&format!("NM_000088.3:c.{start}_{end}delinsA"));
                let (Ok(del), Ok(dup), Ok(delins)) = (del, dup, delins) else {
                    continue;
                };
                let d = get_indel_length(&del);
                assert_eq!(d.map(|n| -n), get_indel_length(&dup), "{start}_{end}");
                assert_eq!(d.map(|n| 1 + n), get_indel_length(&delins), "{start}_{end}");
                if let Some(n) = d {
                    assert!(n <= -1, "{start}_{end}: deletion length {n}");
                    known += 1;
                }
            }
        }
        // The grid must exercise the known-span arms, not only the `None` ones.
        assert!(known >= 30, "only {known} known spans in the grid");
    }

    /// An independent check of the span: lay out a synthetic three-exon
    /// transcript base by base, label every genomic position with its HGVS
    /// `c.` name, and count. For every pair of labels whose span
    /// `get_indel_length` reports, a deletion must remove exactly the bases
    /// between them: the exonic positions for two exonic endpoints (`c.`
    /// numbering is transcript numbering), the genomic positions otherwise
    /// (the reported spans with an offset all sit on one anchor, so no exon
    /// interrupts them). A reversed pair must be `None` (or not parse). `origin/main`'s
    /// `c.-1_1` (3) and `c.3+1_3+3` (1) both fail this.
    #[test]
    fn test_tx_frame_span_counts_positions_in_a_synthetic_layout() {
        // Exon 1: c.-3..c.3; intron 1: 6 bases; exon 2: c.4..c.9 then c.*1..c.*2;
        // intron 2: 5 bases; exon 3: c.*3..c.*5. Intron bases take `+k` from the
        // upstream exon for the first half and `-k` from the downstream one
        // for the rest.
        fn exon(labels: &mut Vec<(String, bool)>, names: &[&str]) {
            labels.extend(names.iter().map(|n| (n.to_string(), true)));
        }
        fn intron(labels: &mut Vec<(String, bool)>, up: &str, down: &str, len: i64) {
            let plus = (len + 1) / 2;
            labels.extend((1..=plus).map(|k| (format!("{up}+{k}"), false)));
            labels.extend(
                (1..=len - plus)
                    .rev()
                    .map(|k| (format!("{down}-{k}"), false)),
            );
        }
        let mut labels = Vec::new();
        exon(&mut labels, &["-3", "-2", "-1", "1", "2", "3"]);
        intron(&mut labels, "3", "4", 6);
        exon(&mut labels, &["4", "5", "6", "7", "8", "9", "*1", "*2"]);
        intron(&mut labels, "*2", "*3", 5);
        exon(&mut labels, &["*3", "*4", "*5"]);

        let mut known = 0;
        for (i, (a, a_exonic)) in labels.iter().enumerate() {
            for (j, (b, b_exonic)) in labels.iter().enumerate() {
                // The parser itself rejects some reversed plain ranges.
                let Ok(v) = parse_hgvs(&format!("NM_000088.3:c.{a}_{b}del")) else {
                    assert!(j < i, "c.{a}_{b}del should parse");
                    continue;
                };
                let got = get_indel_length(&v);
                if j < i {
                    assert_eq!(got, None, "reversed c.{a}_{b}");
                    continue;
                }
                let Some(n) = got else { continue };
                let expected = if *a_exonic && *b_exonic {
                    labels[i..=j].iter().filter(|(_, e)| *e).count()
                } else {
                    j - i + 1
                };
                assert_eq!(-n, expected as i64, "c.{a}_{b}");
                known += 1;
            }
        }
        // Spans crossing c.-1/c.1, on one intronic anchor, at an exon edge and
        // within *N must all be among the known ones.
        assert!(known >= 100, "only {known} known spans");
    }

    /// `get_indel_length_base_arithmetic` is the pre-#2317 arithmetic, kept as
    /// `ferro annotate-vcf`'s fallback: `end.base - start.base + 1` on every axis, offsets
    /// and `*` ignored. The rows are the shapes where it and
    /// [`get_indel_length`] disagree, valued as `origin/main` at `f1a4c197e`
    /// valued them.
    #[test]
    fn test_indel_length_base_arithmetic_matches_pre_2317() {
        for (input, expected) in [
            ("NM_000088.3:c.-1_1del", Some(-3)),
            ("NM_000088.3:c.100+5_100+7del", Some(-1)),
            ("NM_000088.3:c.152_*2delCGTA", Some(149)),
            ("NM_000088.3:c.152_*1delCGT", Some(150)),
            ("NM_000088.3:c.100+1_101-1del", Some(-2)),
            ("NM_000088.3:c.1_2del", Some(-2)),
            ("NC_000001.11:g.100_102del", Some(-3)),
            ("NC_012920.1:m.16560_10del", None),
        ] {
            let v = parse_hgvs(input).unwrap();
            assert_eq!(get_indel_length_base_arithmetic(&v), expected, "{input}");
        }
    }

    // ===== Frameshift Tests =====

    #[test]
    fn test_is_frameshift_true() {
        // 1bp deletion is frameshift
        let variant = parse_hgvs("NC_000001.11:g.12345del").unwrap();
        assert!(is_frameshift(&variant));
    }

    #[test]
    fn test_is_frameshift_false_in_frame() {
        // 3bp deletion is in-frame
        let variant = parse_hgvs("NC_000001.11:g.12345_12347del").unwrap();
        assert!(!is_frameshift(&variant));
    }

    #[test]
    fn test_is_frameshift_false_substitution() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert!(!is_frameshift(&variant));
    }

    // ===== Num Variants Tests =====

    #[test]
    fn test_num_variants_simple() {
        let variant = parse_hgvs("NC_000001.11:g.12345A>G").unwrap();
        assert_eq!(get_num_variants(&variant), 1);
    }

    #[test]
    fn test_num_variants_allele() {
        let variant = parse_hgvs("NM_000088.3:c.[100A>G;200C>T]").unwrap();
        assert_eq!(get_num_variants(&variant), 2);
    }
}
