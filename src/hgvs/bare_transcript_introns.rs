//! `docs/recommendations/checklist.md:20` — an intronic position stated on a
//! **bare** transcript reference, with no genomic reference to annotate it on.
//!
//! # The clause
//!
//! > an `NM_` reference sequence can only be used to describe variants in
//! > introns using a `c.` prefix when a genomic reference sequence is given on
//! > which the coding DNA reference sequence is annotated
//!
//! The reason is definitional rather than stylistic: a coding or non-coding DNA
//! reference sequence *is* the spliced transcript, so it contains no introns for
//! an offset to name. `NM_000088.3:c.589-1G>T` states a position one nucleotide
//! 5' of an exon boundary on a sequence that has no such nucleotide. The
//! wrapper forms the clause asks for — `NG_(NM_)`, `NC_(NM_)` — supply the
//! genomic sequence the offset is measured on, which is why they are accepted
//! here and the bare form is not.
//!
//! # This is a CONDITIONAL clause, and the mode split follows from that
//!
//! `rulings[bare-transcript-intronic-position]` decided this, and nothing in
//! this module reopens it. Two things make the clause conditional in form
//! rather than an absolute prohibition on a shape:
//!
//! - It says "can only be used … **when**", which states a condition on the
//!   reference sequence rather than banning a spelling.
//! - The spec reads a bare-`c.` intronic description itself, four items later:
//!   `checklist.md:45` glosses `c.12-14del` as "a deletion of nucleotide -14 in
//!   the intron directly 5' of nucleotide `c.12`", with no genomic wrapper in
//!   sight. A clause the spec does not apply to its own worked gloss cannot be
//!   read as an absolute bar.
//!
//! So strict input hygiene refuses the bare form and lenient accepts it. That
//! is the ruling; the corpus classifies these rows `Strength::Conditional` for
//! the same reason.
//!
//! # Enforcement stage
//!
//! Per the decided `rulings[absolute-prohibition-enforcement-stage]`, the stage
//! is **mode-dependent** and the check belongs at **parse**:
//!
//! - **strict** refuses at parse, because strict validates input conformance
//!   rather than merely parseability
//!   ([`apply_bare_transcript_intron_rule`](crate::hgvs::parser::parse_hgvs_with_config));
//! - **lenient** accepts at parse with a `W4007` warning, and **silent**
//!   accepts without one.
//!
//! That record's census named this clause's stage as the third of the three
//! things it had to fix — "`checklist.md:20`'s refusal is at normalize, not at
//! parse … moving the stage is cosmetic there, but it should move for
//! uniformity" — and #1630 is where it moved. The ground it gives is the
//! general one: "whether the INPUT conforms is answered before the input is
//! accepted, not part-way through normalizing it."
//!
//! **The normalize-stage rung is kept, and is not redundant.** It answers for a
//! caller who reaches the normalizer through some *other* door — the
//! config-less `parse_hgvs`, or a lenient parse followed by a strict
//! `Normalizer` — and it is the rung that carries the `EINTRONIC` tag the
//! Mutalyzer conformance map keys off. The two rungs answer for two different
//! callers and neither subsumes the other.
//!
//! # There is no repair arm
//!
//! Re-expressing a bare `NM_…:c.20+2del` on a genomic reference needs a
//! genomic accession and an exon table, neither of which the parser holds — and
//! choosing *which* genomic parent is a question with more than one answer for
//! any transcript with several placements. `rulings[bare-transcript-intronic-
//! position]` also settles the direction: "An input that already names one is
//! still left as authored", so a repair here would re-spell a description the
//! ruling says to leave alone. Ferro does re-parent an intronic offset it
//! *manufactured* itself (#1704), which is a different question decided on
//! provenance the normalizer has and the parser does not.

use crate::hgvs::interval::UncertainBoundary;
use crate::hgvs::location::{CdsPos, TxPos};
use crate::hgvs::variant::{Accession, HgvsVariant};

/// A bare-transcript intronic position found in a description.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BareTranscriptIntron {
    /// The coordinate system it was found on — `"c"` or `"n"`.
    pub coordinate_system: &'static str,
}

impl BareTranscriptIntron {
    /// The clause this finding cites.
    pub fn clause(&self) -> &'static str {
        "checklist.md:20"
    }

    /// A genomic-wrapper example on the same axis as the finding, so the
    /// message names a form the caller can actually write.
    pub fn wrapper_example(&self) -> &'static str {
        parent_example(self.coordinate_system, false)
    }

    /// The refusal sentence, shared by the parse and lenient-warning arms so
    /// the two cannot state the clause differently.
    pub fn refusal(&self) -> String {
        self.refusal_for(false)
    }

    /// [`Self::refusal`], worded for the offending accession: `lrg_record` is
    /// true when it is a non-transcript LRG accession (`LRG_<N>`,
    /// `LRG_<N>p<k>`), whose spec-correct counterpart is the LRG transcript
    /// rather than an `NG_`/`NC_` wrapper (`refseq.md:48`–`:49`). See
    /// [`names_lrg_record`].
    pub(crate) fn refusal_for(&self, lrg_record: bool) -> String {
        format!(
            "{}; {} says a transcript reference may describe an intronic variant only when a \
             genomic reference sequence is given on which it is annotated, e.g. {}",
            refusal_lead(self.coordinate_system, lrg_record),
            self.clause(),
            parent_example(self.coordinate_system, lrg_record),
        )
    }
}

/// The opening phrase of every `W4007` message: what was found, on which axis.
///
/// The parse refusal, the lenient warning and the strict normalize refusal all
/// open with it, so the three cannot describe the finding differently. For the
/// LRG genomic record it does not say "transcript reference", which that record
/// is not.
pub(crate) fn refusal_lead(coordinate_system: &str, lrg_record: bool) -> String {
    if lrg_record {
        format!(
            "intronic offset in a {coordinate_system}. description of the LRG genomic record \
             rather than one of its transcripts"
        )
    } else {
        format!("intronic offset on a bare {coordinate_system}. transcript reference")
    }
}

/// The spec-correct form to suggest instead, on the finding's axis.
///
/// For a RefSeq transcript that is a genomic wrapper (`checklist.md:20`). For
/// the LRG genomic record it is the LRG transcript: `refseq.md:48` lists
/// `LRG_199:c.357+1G>A` as not correct and `refseq.md:49` lists
/// `LRG_199t1:c.357+1G>A` as correct, so the wrapper is not the repair the spec
/// gives for that input.
pub(crate) fn parent_example(coordinate_system: &str, lrg_record: bool) -> &'static str {
    match (lrg_record, coordinate_system) {
        (true, _) => "an LRG transcript LRG_<N>t<k> (refseq.md:49)",
        (false, "n") => "NG_(NR_)/NC_(NR_)",
        (false, _) => "NG_(NM_)/NC_(NM_)",
    }
}

/// Whether the first bare-transcript intronic finding in `variant` (the one
/// [`bare_transcript_intron`] reports) is on a non-transcript LRG accession.
///
/// The only LRG accessions in the clause's scope are `LRG_<N>` and
/// `LRG_<N>p<k>`, so an LRG finding is always on one of those.
pub(crate) fn names_lrg_record(variant: &HgvsVariant) -> bool {
    match variant {
        HgvsVariant::Allele(allele) => allele
            .variants
            .iter()
            .find(|member| bare_transcript_intron(member).is_some())
            .is_some_and(names_lrg_record),
        HgvsVariant::Supernumerary(inner) => names_lrg_record(inner),
        leaf => {
            bare_transcript_intronic_axis(leaf).is_some()
                && transcript_intronic_leaf(leaf).is_some_and(|(accession, _)| accession.is_lrg())
        }
    }
}

/// [`names_lrg_record`] for a `W4007` warning, which carries the offending
/// leaf's rendered description rather than the variant. The warning is emitted
/// per leaf, and a leaf renders its accession first, so an `LRG_` prefix there
/// is the finding's accession.
pub(crate) fn display_names_lrg_record(variant_display: &str) -> bool {
    variant_display.starts_with("LRG_")
}

/// Find a bare-transcript intronic position anywhere in `variant`, walking
/// allele members.
///
/// This is the **description-wide** entry, used by the parse-stage rule: a
/// hygiene check that runs once per description rather than once per member
/// stops firing exactly on an allele, which is why the walk is here rather than
/// left to the caller. It delegates to [`bare_transcript_intronic_leaf`] so the
/// clause has one reading; see that function's note on why the split matters.
pub fn bare_transcript_intron(variant: &HgvsVariant) -> Option<BareTranscriptIntron> {
    match variant {
        HgvsVariant::Allele(allele) => allele.variants.iter().find_map(bare_transcript_intron),
        HgvsVariant::Supernumerary(inner) => bare_transcript_intron(inner),
        leaf => bare_transcript_intronic_leaf(leaf),
    }
}

/// The **per-leaf** predicate: the coordinate system (`"c"` or `"n"`) whose bare
/// transcript reference `variant` names an intronic position on, or `None`.
///
/// In scope: a bare coding transcript (`NM_`/`XM_`) used with `c.`, and a bare
/// non-coding transcript (`NR_`/`XR_` via `is_noncoding_rna()`) used with `n.`,
/// in both cases with `Accession.genomic_context == None`. The spec's "a
/// (non-)coding DNA reference sequence does not contain introns" rule applies
/// equally to curated (`NM_`/`NR_`) and predicted (`XM_`/`XR_`) references. A
/// non-transcript LRG accession (the genomic record `LRG_<N>`, or a protein
/// `LRG_<N>p<k>`) used with `c.` or `n.` is in scope on each axis too:
/// `refseq.md:48` lists `LRG_199:c.357+1G>A` as not correct.
///
/// Out of scope: an LRG transcript `LRG_<N>t<k>` on either axis
/// (`rulings[lrg-transcript-intronic-position]`, #2340; see
/// [`lrg_accession_lacks_intron_context`]), genomic-context forms
/// (`genomic_context: Some`), `NG_`/`NC_` references (which never reach the
/// `c.`/`n.` transcript path), Ensembl `ENST`, and the `r.` axis.
///
/// #834 had put `LRG_<N>t<k>` in scope, reading the "does not contain introns"
/// rule as covering every transcript reference. That reading is narrowed, not
/// reversed: an LRG transcript is still a spliced transcript, but the reference
/// it names is defined on its own LRG genomic record, which is the genomic
/// context the `checklist.md:20` condition asks for.
///
/// Both `Single` and `Range` (uncertain-breakpoint) position boundaries are
/// inspected, so `c.(100+1_101-1)_(200+1_201-1)del` is covered; an unknown (`?`)
/// offset still counts as intronic (`CdsPos::is_intronic` treats the
/// unknown-offset sentinel as intronic), which is correct — it is an intronic
/// position whose exact offset is unspecified.
///
/// # One rule, four callers, and the split is deliberate
///
/// The scope prose above documents this function as much as its callers, and
/// that is load-bearing in four directions at once: the same question decides
/// whether **strict parse refuses an input** (#1630), whether **strict normalize
/// refuses one** (#486), whether **#1704 must re-parent an output**, and whether
/// the conformance census counts an output as the refused form
/// (`conformance::census`, behind the `conformance` feature). Two
/// readings of one clause is how ferro came to refuse a description in strict
/// mode while manufacturing the identical description in lenient. So every
/// caller derives from this predicate rather than restating it, which is what
/// makes them unable to drift.
///
/// The leaf/description split exists because the normalizer wants the leaf form
/// — `normalize_allele` already recurses per member, so a walking predicate
/// would ask the same question twice — while the parser holds the whole
/// description and has no other pass that would reach the members.
pub fn bare_transcript_intronic_leaf(variant: &HgvsVariant) -> Option<BareTranscriptIntron> {
    bare_transcript_intronic_axis(variant)
        .map(|coordinate_system| BareTranscriptIntron { coordinate_system })
}

/// The bare axis label, for callers that want the answer without building a
/// [`BareTranscriptIntron`].
///
/// The reason this exists separately is cost, not taste. Every `normalize()`
/// asks the question at least twice — once on the strict ladder and once at
/// `Normalizer::reparent_junction_exit` — on a path that wants a `bool`.
pub fn bare_transcript_intronic_axis(variant: &HgvsVariant) -> Option<&'static str> {
    let (accession, axis) = transcript_intronic_leaf(variant)?;
    // A bare coding-DNA (`c.`) or non-coding (`n.`) reference does not contain
    // introns, so an intronic offset on it fails the clause's condition.
    // Curated and predicted RefSeq are in scope on their own axis (`NM_`/`XM_`
    // on `c.`, `NR_`/`XR_` on `n.`), and so is a non-transcript LRG accession
    // on either axis (the genomic record `LRG_<N>`, which `refseq.md:48` lists
    // as not correct with `c.`). An LRG transcript is out of scope: see
    // [`lrg_accession_lacks_intron_context`].
    let in_clause_scope = lrg_accession_lacks_intron_context(accession)
        || match axis {
            "c" => matches!(&*accession.prefix, "NM" | "XM"),
            _ => accession.is_noncoding_rna(),
        };
    (in_clause_scope && accession.genomic_context.is_none()).then_some(axis)
}

/// The axis (`"c"` or `"n"`) on which `variant` names an intronic position on a
/// bare LRG **transcript** `LRG_<N>t<k>`, or `None`. Per-leaf, like
/// [`bare_transcript_intronic_axis`].
///
/// This is the shape `rulings[lrg-transcript-intronic-position]` takes out of
/// `checklist.md:20`'s scope. The normalizer asks it for the one thing the
/// exemption leaves open: when the provider has no genomic placement for the
/// transcript's intron, the intronic shuffle has nothing to run on, and that is
/// a capability gap rather than a defect in the input (#2340).
pub(crate) fn lrg_transcript_intronic_axis(variant: &HgvsVariant) -> Option<&'static str> {
    let (accession, axis) = transcript_intronic_leaf(variant)?;
    (accession.is_lrg_transcript() && accession.genomic_context.is_none()).then_some(axis)
}

/// The accession of a `c.` or `n.` leaf that names an intronic position, and
/// the axis, or `None`.
fn transcript_intronic_leaf(variant: &HgvsVariant) -> Option<(&Accession, &'static str)> {
    match variant {
        HgvsVariant::Cds(v) => {
            let intronic = boundary_has_intronic(&v.loc_edit.location.start, CdsPos::is_intronic)
                || boundary_has_intronic(&v.loc_edit.location.end, CdsPos::is_intronic);
            intronic.then_some((&v.accession, "c"))
        }
        HgvsVariant::Tx(v) => {
            let intronic = boundary_has_intronic(&v.loc_edit.location.start, TxPos::is_intronic)
                || boundary_has_intronic(&v.loc_edit.location.end, TxPos::is_intronic);
            intronic.then_some((&v.accession, "n"))
        }
        // Enumerated rather than caught by `_`, to match the two rules that
        // share this seam (`genomic_offsets.rs`, `noncoding_zones.rs`) and for
        // the reason those give: a catch-all silently swallows a future
        // `HgvsVariant` variant, and the failure mode is this clause quietly
        // ceasing to reach a shape it should. The `r.` axis and the genomic
        // family carry no bare-transcript `c.`/`n.` position, and the wrapper
        // walk above has already taken `Allele`/`Supernumerary`.
        HgvsVariant::Genome(_)
        | HgvsVariant::Rna(_)
        | HgvsVariant::Protein(_)
        | HgvsVariant::Mt(_)
        | HgvsVariant::Circular(_)
        | HgvsVariant::GenomeRing(_)
        | HgvsVariant::RnaFusion(_)
        | HgvsVariant::Supernumerary(_)
        | HgvsVariant::Allele(_)
        | HgvsVariant::NullAllele
        | HgvsVariant::UnknownAllele => None,
    }
}

/// True iff a c./n. leaf names an intronic position, regardless of its
/// reference namespace. VCF output uses this broader positional test when
/// deciding whether to name a genomic context.
pub(crate) fn names_intronic_position(variant: &HgvsVariant) -> bool {
    transcript_intronic_leaf(variant).is_some()
}

/// True iff `accession` is an LRG accession that is **not** a transcript: the
/// genomic record `LRG_<N>` or a protein `LRG_<N>p<k>`. These are the LRG
/// accessions `checklist.md:20` still reaches on `c.`/`n.`.
///
/// `background/refseq.md:48`–`:49` sorts the forms: `LRG_199:c.357+1G>A` (the
/// genomic record used with `c.`) is "not correct", and `LRG_199t1:c.357+1G>A`
/// is "correct", beside the `NC_(NM_)` and `NG_(NM_)` wrapper forms;
/// `checklist.md:20` and `numbering.md:41` give `LRG_199t1` as a correct form
/// too. An LRG transcript is defined on its own LRG genomic record, so naming it
/// names the genomic sequence its introns are measured on; the wrapper that a
/// RefSeq transcript needs adds nothing. `rulings[lrg-transcript-intronic-
/// position]` records the decision (#2340).
///
/// The test is [`Accession::is_lrg_transcript`], which reads the `t<k>`
/// discriminator. The exemption holds on the `n.` axis too: `refseq.md:49`
/// names the `c.` example only, but the ground it rests on (the LRG record is
/// the genomic context) does not depend on whether the transcript is coding.
fn lrg_accession_lacks_intron_context(accession: &Accession) -> bool {
    accession.is_lrg() && !accession.is_lrg_transcript()
}

/// True iff any concrete position reachable from `boundary` is intronic —
/// covering both a `Single` position and either endpoint of a `Range` boundary
/// (uncertain breakpoints like `c.(100+1_101-1)_(200+1_201-1)del`). `Unknown`
/// (`?`) and otherwise-absent inner positions contribute `false`.
fn boundary_has_intronic<T>(
    boundary: &UncertainBoundary<T>,
    is_intronic: impl Fn(&T) -> bool,
) -> bool {
    let mu_intronic = |mu: &crate::hgvs::uncertainty::Mu<T>| mu.inner().is_some_and(&is_intronic);
    match boundary {
        UncertainBoundary::Single(mu) => mu_intronic(mu),
        UncertainBoundary::Range { start, end } => mu_intronic(start) || mu_intronic(end),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse_hgvs;

    fn found(input: &str) -> Option<BareTranscriptIntron> {
        bare_transcript_intron(&parse_hgvs(input).expect("input parses"))
    }

    #[test]
    fn a_bare_coding_transcript_intronic_position_is_found() {
        let hit =
            found("NM_000088.3:c.589-1G>T").expect("a bare NM_ intronic position is in scope");
        assert_eq!(hit.coordinate_system, "c");
        assert_eq!(hit.clause(), "checklist.md:20");
        assert!(hit.refusal().contains("NG_(NM_)"));
    }

    #[test]
    fn a_bare_noncoding_transcript_intronic_position_is_found_on_the_n_axis() {
        let hit = found("NR_000019.1:n.20+2del").expect("a bare NR_ intronic position is in scope");
        assert_eq!(hit.coordinate_system, "n");
        assert!(hit.refusal().contains("NG_(NR_)"));
    }

    #[test]
    fn the_genomic_wrapper_form_the_clause_names_is_not_found() {
        assert_eq!(found("NC_000017.11(NM_000088.3):c.589-1G>T"), None);
    }

    #[test]
    fn an_exonic_position_on_a_bare_transcript_is_not_found() {
        // The control that keeps this a rule about INTRONIC offsets rather than
        // about bare accessions.
        assert_eq!(found("NM_000088.3:c.589G>T"), None);
    }

    #[test]
    fn an_allele_member_is_reached() {
        // The whole reason the description-wide walk exists: a check that ran
        // once per description without walking members would miss this.
        let hit = found("NM_000088.3:c.[589-1G>T;600G>A]").expect("an allele member is in scope");
        assert_eq!(hit.coordinate_system, "c");
    }

    #[test]
    fn an_allele_with_no_intronic_member_is_not_found() {
        assert_eq!(found("NM_000088.3:c.[589G>T;600G>A]"), None);
    }

    #[test]
    fn an_lrg_transcript_intronic_position_is_not_found_on_either_axis() {
        // refseq.md:49 lists `LRG_199t1:c.357+1G>A` as correct (#2340).
        assert_eq!(found("LRG_199t1:c.357+1G>A"), None);
        assert_eq!(found("LRG_199t1:n.357+1G>A"), None);
        assert_eq!(found("LRG_199t1:c.[357+1G>A;360G>A]"), None);
    }

    #[test]
    fn a_non_transcript_lrg_accession_on_a_transcript_axis_is_still_found() {
        // refseq.md:48 lists `LRG_199:c.357+1G>A` as not correct. The control
        // that keeps the exemption about LRG transcripts, not the LRG prefix.
        assert_eq!(
            found("LRG_199:c.357+1G>A").map(|h| h.coordinate_system),
            Some("c")
        );
        assert_eq!(
            found("LRG_199:n.357+1G>A").map(|h| h.coordinate_system),
            Some("n")
        );
        assert_eq!(
            found("LRG_199p1:c.357+1G>A").map(|h| h.coordinate_system),
            Some("c")
        );
    }

    #[test]
    fn the_lrg_record_refusal_names_the_lrg_transcript_as_the_repair() {
        // refseq.md:48-49 pairs `LRG_199:c.357+1G>A` (not correct) with
        // `LRG_199t1:c.357+1G>A` (correct), so the message for the record
        // points there rather than at an `NG_`/`NC_` wrapper, and does not call
        // the record a transcript reference.
        for input in [
            "LRG_199:c.357+1G>A",
            "LRG_199:n.357+1G>A",
            "LRG_199p1:c.357+1G>A",
            "LRG_199:c.[357+1G>A;360G>A]",
        ] {
            let variant = parse_hgvs(input).expect("input parses");
            assert!(names_lrg_record(&variant), "{input}");
            let refusal = bare_transcript_intron(&variant)
                .expect("in scope")
                .refusal_for(true);
            assert!(refusal.contains("LRG_<N>t<k>"), "{input}: {refusal}");
            assert!(refusal.contains("LRG genomic record"), "{input}: {refusal}");
            assert!(
                !refusal.contains("transcript reference;"),
                "{input}: {refusal}"
            );
            assert!(!refusal.contains("NG_("), "{input}: {refusal}");
        }
        // A RefSeq finding keeps the wrapper example, including in an allele
        // whose first in-scope member is RefSeq.
        for input in ["NM_004006.2:c.357+1G>A", "NR_004006.2:n.357+1G>A"] {
            assert!(!names_lrg_record(&parse_hgvs(input).expect("input parses")));
        }
        assert!(display_names_lrg_record("LRG_199:c.357+1G>A"));
        assert!(!display_names_lrg_record("NM_004006.2:c.357+1G>A"));
    }

    #[test]
    fn a_genomic_axis_description_is_not_this_clauses_business() {
        assert_eq!(found("NC_000001.11:g.12345A>G"), None);
    }
}
