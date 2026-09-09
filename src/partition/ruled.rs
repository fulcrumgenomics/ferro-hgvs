//! The ruled-cut engine (design `specs/2026-09-05-principled-partitioner-design-fable.md`,
//! §4). A declarative, prioritized rewrite system over a *typed cut* of a block.
//!
//! The Stage-B `merge.rs` passes were migrated into `Rule` impls one at a time (design
//! §10 step 1), each verified byte-identical, and `PartitionRule::Ruled` — the
//! shipped default — now runs them through [`crate::partition::driver`] in place of
//! the straight-line pass sequence. With no rules registered, running the engine on a
//! seed returns the seed unchanged.
//!
//! What the engine buys over the current straight-line pipeline (design §11):
//! * **Soundness by construction** — a [`Cut`] cannot be built unless it round-trips
//!   and is renderable ([`Cut::new`] is the only constructor), so the after-the-fact
//!   `validate_sound` gate becomes a type invariant.
//! * **Bounded lateral progress** — rules must change the cut without increasing
//!   [`Cut::phi`]. Strict decreases are unbounded; equal-potential rewrites consume
//!   a lateral budget whose exhaustion returns a typed failure.
//! * **Composition made explicit** — rules run to a fixed point under one priority
//!   order; scope is checked by the *engine*, never by a rule body, so the four
//!   spellings of the axis scope (`payload_coalesce_applies`,
//!   `compensating_gap_coalesce_applies`, the inline `cuts_with_canonical && is_dna`,
//!   `may_disbelieve_a_separation`) collapse into one [`Scope`] field.

use crate::hgvs::edit::Base;
use crate::partition::block_ctx::BlockCtx;
use crate::partition::fold;
use crate::partition::output::{EditKind, Member, Partition};
use crate::partition::partitioner::{validate_sound, PartitionError};

/// The label a [`Run`] carries. `EditKind` plus `Unlabelled` — a run the seed
/// produced but that no `Label` rule has yet typed. `Dup` and `Inv` are the only
/// labels that lock (design §4.2).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Label {
    Unlabelled,
    Sub,
    Del,
    Ins,
    Delins,
    Dup,
    Inv,
    Identity,
}

impl Label {
    /// The `EditKind` this label renders as. `Unlabelled` projects to `Delins`
    /// **for the soundness check only**, splicing its span and payload verbatim.
    /// Public conversion resolves unlabelled kinds separately while the
    /// constructor still has the reference.
    fn to_edit_kind(self) -> EditKind {
        match self {
            Label::Unlabelled | Label::Delins => EditKind::Delins,
            Label::Sub => EditKind::Sub,
            Label::Del => EditKind::Del,
            Label::Ins => EditKind::Ins,
            Label::Dup => EditKind::Dup,
            Label::Inv => EditKind::Inv,
            Label::Identity => EditKind::Identity,
        }
    }

    /// A label locks a run against absorption by an un-authorised coarsening
    /// (design §4.2's label locks). Only `Dup` and `Inv` lock — the two labels
    /// that outrank a merge. `pub(crate)` so the bridge's typed lift can set the
    /// lock bit from the label a recogniser assigned, keeping the "which labels
    /// lock" rule in one place.
    pub(crate) fn locks(self) -> bool {
        matches!(self, Label::Dup | Label::Inv)
    }
}

/// One run of a [`Cut`]: a half-open reference span `[ref_start, ref_end)` replaced
/// by `alt`, a [`Label`], and whether it is `locked` against absorption. This is the
/// existing [`Member`] plus a label and a lock bit (design §4.1).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Run {
    pub ref_start: usize,
    pub ref_end: usize,
    pub alt: Vec<u8>,
    pub label: Label,
    pub locked: bool,
}

impl Run {
    /// An unlabelled, unlocked run — the shape the seed emits before any label rule.
    pub fn unlabelled(ref_start: usize, ref_end: usize, alt: Vec<u8>) -> Self {
        Run {
            ref_start,
            ref_end,
            alt,
            label: Label::Unlabelled,
            locked: false,
        }
    }

    fn to_member(&self) -> Member {
        Member {
            kind: self.label.to_edit_kind(),
            ref_start: self.ref_start,
            ref_end: self.ref_end,
            inserted: self.alt.clone(),
        }
    }
}

/// A validated, ascending, disjoint partition of a block whose splice reproduces
/// `ctx.resulting`. **Sound by construction**: [`Cut::new`] is the only constructor
/// and runs the round-trip + renderability gate, so a `Cut` value cannot exist
/// unsound (design §4.1). Callers hold a `Cut`, not a raw `Vec<Run>`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cut {
    runs: Vec<Run>,
    codon_merges: Vec<Run>,
    // Resolve public types while the constructor still has the reference.
    public_kinds: Vec<EditKind>,
}

impl Cut {
    /// Build a cut from `runs`, validating soundness and renderability against `ctx`.
    /// The only constructor. Reuses the existing [`validate_sound`] gate so the two
    /// surfaces cannot disagree on what "sound" means.
    ///
    /// **Renderability by construction (design §10 step 2).** Two content-bearing
    /// insertions anchored at one interbase are not rejected — they are the single
    /// insertion they concatenate to, so they are folded
    /// ([`fold::fold_coincident_insertions`]). This retires the shipping
    /// `merge_coincident_insertions` render-stage fold and the bridge's lift-refusal
    /// seam for the ruled path. With no collision, already-ordered run geometry,
    /// labels and locks are retained unchanged.
    pub fn new(ctx: &BlockCtx, mut runs: Vec<Run>) -> Result<Cut, PartitionError> {
        // Stable order keeps coincident insertion payloads in their input order.
        runs.sort_by_key(|run| (run.ref_start, run.ref_end));
        for run in &runs {
            let span = ctx
                .reference
                .get(run.ref_start..run.ref_end)
                .ok_or(PartitionError::Unsound)?;
            let matches_label = match run.label {
                Label::Inv => span
                    .iter()
                    .rev()
                    .map(|base| crate::sequence::complement_base(*base))
                    .collect::<Option<Vec<_>>>()
                    .is_some_and(|alt| alt == run.alt),
                Label::Identity => span == run.alt,
                Label::Del => run.alt.is_empty(),
                _ => true,
            };
            if !matches_label {
                return Err(PartitionError::Unsound);
            }
            // Validate the kind that public conversion will expose, without
            // changing the incoming label or lock.
            let kind = if run.label == Label::Unlabelled {
                crate::partition::bridge::public_kind(run, ctx.reference)
            } else {
                run.label.to_edit_kind()
            };
            let valid_geometry = match kind {
                EditKind::Identity => true,
                EditKind::Sub => {
                    span.len() == 1
                        && run.alt.len() == 1
                        && Base::from_char(span[0] as char).is_some()
                }
                EditKind::Del => !span.is_empty(),
                EditKind::Ins => span.is_empty() && !run.alt.is_empty(),
                EditKind::Dup => {
                    span.is_empty()
                        && !run.alt.is_empty()
                        && run
                            .ref_start
                            .checked_sub(run.alt.len())
                            .and_then(|start| ctx.reference.get(start..run.ref_start))
                            .is_some_and(|source| source.eq_ignore_ascii_case(&run.alt))
                }
                EditKind::Inv => span.len() > 1,
                EditKind::Delins => !span.is_empty() && !run.alt.is_empty(),
            };
            let invalid_payload = matches!(
                kind,
                EditKind::Sub | EditKind::Ins | EditKind::Dup | EditKind::Delins
            ) && run
                .alt
                .iter()
                .any(|base| Base::from_char(*base as char).is_none());
            if !valid_geometry || invalid_payload {
                return Err(PartitionError::Unrenderable);
            }
        }
        let validation_member = |run: &Run| {
            let mut member = run.to_member();
            // An inferred empty identity must not masquerade as insertion content
            // and disappear into a coincident fold before its assertion is checked.
            if run.label == Label::Unlabelled && run.ref_start == run.ref_end && run.alt.is_empty()
            {
                member.kind = EditKind::Identity;
            }
            member
        };
        let members: Vec<Member> = runs.iter().map(&validation_member).collect();
        if !crate::partition::metrics::junction_identities_are_consistent(&members) {
            return Err(PartitionError::Unrenderable);
        }
        if !fold::has_coincident_collision(&members) {
            // `validate_sound` consumes and returns the partition; we keep our runs.
            validate_sound(ctx, Partition { members })?;
            validate_dup_sources(&runs, ctx.reference)?;
            return Self::validated(ctx, runs);
        }
        // Collision path (never reached on the corpus): fold the coincident
        // insertions, then reconstruct labelled runs. A member that survived the
        // fold unchanged carries its run's label and lock; the newly folded member
        // is a fresh, unlocked `Ins` — a dup+ins collision denotes one insertion
        // (`duplication-must-ranks-the-label-not-the-partition`), never a dup.
        let folded = fold::fold_coincident_insertions(Partition { members });
        let folded_runs: Vec<Run> = folded
            .members
            .iter()
            .map(|m| match runs.iter().find(|r| &validation_member(r) == m) {
                Some(r) => r.clone(),
                None => Run {
                    ref_start: m.ref_start,
                    ref_end: m.ref_end,
                    alt: m.inserted.clone(),
                    label: Label::Ins,
                    locked: false,
                },
            })
            .collect();
        validate_sound(ctx, folded)?;
        validate_dup_sources(&folded_runs, ctx.reference)?;
        Self::validated(ctx, folded_runs)
    }

    /// Cache public kinds and check the resolved partition after coincident folding.
    fn validated(ctx: &BlockCtx, runs: Vec<Run>) -> Result<Self, PartitionError> {
        let public_kinds = runs
            .iter()
            .map(|run| {
                if run.label == Label::Unlabelled {
                    crate::partition::bridge::public_kind(run, ctx.reference)
                } else {
                    run.label.to_edit_kind()
                }
            })
            .collect();
        let cut = Self {
            runs,
            codon_merges: Vec::new(),
            public_kinds,
        };
        if !crate::partition::metrics::is_renderable(&cut.to_partition()) {
            return Err(PartitionError::Unrenderable);
        }
        Ok(cut)
    }

    /// Carry codon precedence only while the exact merged member survives this
    /// transformation. Labels and locks are independent of this geometry record.
    pub(crate) fn retain_codon_merges(mut self, incoming: &Cut) -> Self {
        self.codon_merges = incoming
            .codon_merges
            .iter()
            .filter(|prior| self.runs.iter().any(|run| same_geometry(prior, run)))
            .cloned()
            .collect();
        self
    }

    /// Record only new geometry emitted by the actual frame/CDS-checked early
    /// codon merge, without locking it against later duplication/inversion rules.
    pub(crate) fn record_codon_merges(mut self, incoming: &Cut) -> Self {
        self.codon_merges.extend(
            self.runs
                .iter()
                .filter(|run| !incoming.runs.iter().any(|prior| same_geometry(prior, run)))
                .cloned(),
        );
        self
    }

    /// Exact codon-merged members still present in this cut. Payload coalescence
    /// may not absorb them; no other rule gains a new lock or precedence gate.
    pub(crate) fn codon_merges(&self) -> &[Run] {
        &self.codon_merges
    }

    pub fn runs(&self) -> &[Run] {
        &self.runs
    }

    /// Heap bytes this cut owns: every vector's allocation (the runs, the codon-merge
    /// record and the cached public kinds) plus each run's payload allocation. What a
    /// cache holding the cut retains, for a caller that bounds its cache by memory
    /// rather than by entry count.
    pub fn owned_bytes(&self) -> usize {
        let runs_bytes = |runs: &Vec<Run>| {
            runs.capacity() * std::mem::size_of::<Run>()
                + runs.iter().map(|r| r.alt.capacity()).sum::<usize>()
        };
        runs_bytes(&self.runs)
            + runs_bytes(&self.codon_merges)
            + self.public_kinds.capacity() * std::mem::size_of::<EditKind>()
    }

    /// Project to the neutral [`Partition`] for rendering / metrics. Explicit labels
    /// are preserved; unlabelled runs use the geometry-derived kinds cached at
    /// construction. Locks are dropped (they are a partition-stage concern only).
    pub fn to_partition(&self) -> Partition {
        Partition {
            members: self
                .runs
                .iter()
                .zip(&self.public_kinds)
                .map(|(run, &kind)| Member {
                    kind,
                    ref_start: run.ref_start,
                    ref_end: run.ref_end,
                    inserted: if matches!(kind, EditKind::Inv | EditKind::Identity) {
                        Vec::new()
                    } else {
                        run.alt.clone()
                    },
                })
                .collect(),
        }
    }

    /// The termination potential `Φ = (unlocked runs, total runs)`, lexicographic
    /// (design §4.5). Strict decreases are unbounded; changed equal-potential
    /// rewrites consume the engine's lateral budget. The engine debug-asserts
    /// non-increasing potential and a changed cut on every application.
    pub fn phi(&self) -> (usize, usize) {
        let unlocked = self.runs.iter().filter(|r| !r.locked).count();
        (unlocked, self.runs.len())
    }
}

/// A Dup's named source must clear its predecessor, after coincident runs fold.
fn validate_dup_sources(runs: &[Run], reference: &[u8]) -> Result<(), PartitionError> {
    for pair in runs.windows(2) {
        let run = &pair[1];
        let kind = if run.label == Label::Unlabelled {
            crate::partition::bridge::public_kind(run, reference)
        } else {
            run.label.to_edit_kind()
        };
        if kind == EditKind::Dup
            && !run
                .ref_start
                .checked_sub(run.alt.len())
                .is_some_and(|start| start >= pair[0].ref_end)
        {
            return Err(PartitionError::Unrenderable);
        }
    }
    Ok(())
}

/// Compare a member's span and payload independently of its subsequent typing.
fn same_geometry(a: &Run, b: &Run) -> bool {
    a.ref_start == b.ref_start && a.ref_end == b.ref_end && a.alt == b.alt
}

/// The three algebraic kinds of rule (design §4.2). A rule is exactly one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RuleKind {
    /// Remove one or more separators; the hull is unchanged; `total runs` strictly
    /// decreases. May not absorb a locked run unless it declares the authority to.
    Coarsen,
    /// Replace exactly one `Unlabelled` run by a specific list of runs, all locked;
    /// `unlocked runs` strictly decreases.
    Recut,
    /// Set the label on one `Unlabelled` run; locks iff the label is `Dup`/`Inv`;
    /// never changes geometry.
    Label,
}

/// On which axes / frames / directions a rule applies (design §4.2). Checked by the
/// engine before a rule's `apply` is ever called — a rule body never tests scope.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Scope {
    pub molecule: MoleculeScope,
    pub frame: FrameScope,
    pub direction: DirectionScope,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MoleculeScope {
    /// Any molecule.
    Any,
    /// The DNA axes only (`c./g./m./n.`), never `r.` — the one proposition the four
    /// `_applies` spellings encode today (`delins-payload-coincidence-carve-out-is-coding-dna-scoped`).
    DnaOnly,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FrameScope {
    Any,
    /// Only an axis that declares a reading frame (the codon exception's home).
    NeedsCodingFrame,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DirectionScope {
    Any,
    /// Payload shorter than the span consumed.
    NetDeletion,
    /// Payload longer than the span consumed.
    NetInsertion,
    /// Payload the same length as the span consumed.
    EqualLength,
}

impl Scope {
    /// Any molecule, any frame, any direction — the widest scope.
    pub const ANY: Scope = Scope {
        molecule: MoleculeScope::Any,
        frame: FrameScope::Any,
        direction: DirectionScope::Any,
    };

    /// Whether this scope admits `ctx`. All three limbs are pure functions of the
    /// context: direction of the block's own lengths, molecule of `ctx.molecule`
    /// (`DnaOnly` is `c./g./m./n.`, never `r.` —
    /// `delins-payload-coincidence-carve-out-is-coding-dna-scoped`, #2155), and frame
    /// of `ctx.frame` (`NeedsCodingFrame` is a frame with a codon grid — the same
    /// predicate `merge.rs`'s `carries_translated_frame` gates the codon passes on).
    /// The engine checks this before `apply`; no rule body tests scope. Deleting the
    /// four `_applies` spellings and asserting declared == computed on every `CisKind`
    /// is the rest of design §10 step 3.
    pub fn admits(&self, ctx: &BlockCtx) -> bool {
        use crate::partition::block_ctx::Molecule;
        let direction_ok = match self.direction {
            DirectionScope::Any => true,
            DirectionScope::NetDeletion => ctx.resulting.len() < ctx.reference.len(),
            DirectionScope::NetInsertion => ctx.resulting.len() > ctx.reference.len(),
            DirectionScope::EqualLength => ctx.resulting.len() == ctx.reference.len(),
        };
        let molecule_ok = match self.molecule {
            MoleculeScope::Any => true,
            MoleculeScope::DnaOnly => ctx.molecule == Molecule::Dna,
        };
        let frame_ok = match self.frame {
            FrameScope::Any => true,
            FrameScope::NeedsCodingFrame => ctx.frame.grid_phase().is_some(),
        };
        direction_ok && molecule_ok && frame_ok
    }
}

/// The authority a rule cites — a ledger ruling id, a spec clause, or a house choice
/// (design §4.2). Every registered rule must resolve to a decided ledger record (the
/// generated-index guard of §8); a rule that cites none is inadmissible.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Authority {
    Ruling(&'static str),
    Clause(&'static str),
    HouseChoice(&'static str),
}

/// A single adjudicated proposition, expressed as a scoped, authorised rewrite over a
/// [`Cut`] (design §4.2). Pure: `apply` returns `None` when the rule does not fire and
/// `Some(cut')` — which must change the cut without increasing `Φ` — when it does. The engine checks
/// `scope` before calling `apply`, so no rule body reads the molecule/frame/direction.
pub trait Rule {
    fn id(&self) -> &'static str;
    fn kind(&self) -> RuleKind;
    fn scope(&self) -> Scope;
    fn authority(&self) -> Authority;
    /// Rewrite `cut`, or `None` if this rule does not apply. A returned cut MUST
    /// change the cut without increasing `Φ` (the engine debug-asserts both).
    /// Equal-potential steps consume the engine's fallible lateral budget.
    fn apply(&self, cut: &Cut, ctx: &BlockCtx) -> Option<Cut>;
}

/// Run `rules` to a fixed point over `seed` under their registration order (design
/// §4.4). Restart-from-top after each application makes the priority order the only
/// order that matters. Strict decreases of `Φ` are not capped: a recut can lower
/// `unlocked` while increasing `total`. Returns the normal form, or
/// `Err(PartitionError::NonConvergent)` if the lateral safeguard is exhausted.
/// With no rules registered, returns `Ok(seed)` unchanged.
///
/// `rules` is a slice of trait references, not `Box<dyn Rule>`, so the driver hands it
/// a `'static` array with no per-block allocation (design §12 R8, the restart-from-top
/// perf risk).
///
/// **Termination.** `Φ = (unlocked, total)` is well-founded and (almost) every rule
/// strictly decreases it. The one exception is `codon-exception`, a lateral,
/// idempotent Coarsen that keeps `Φ` flat while re-partitioning to the canonical
/// codon-merged form; the loop still terminates, on three grounds — confluence
/// (the census records the only critical pairs, none involving it), its own
/// idempotence, and the `cap`. So the per-step `debug_assert!` checks **progress**
/// (`Φ` non-increasing AND the cut changed), not strict decrease — see its comment.
/// Only non-decreasing steps consume the lateral cap. Exhaustion returns a typed
/// failure in every build profile, never a successful non-normal cut.
pub fn run_engine(seed: Cut, ctx: &BlockCtx, rules: &[&dyn Rule]) -> Result<Cut, PartitionError> {
    let lateral_cap = 64 * (seed.runs().len() + 4);
    let mut cut = seed;
    let mut lateral_steps = 0usize;
    'fixpoint: loop {
        for rule in rules {
            if !rule.scope().admits(ctx) {
                continue;
            }
            if let Some(next) = rule.apply(&cut, ctx) {
                // Progress, not strict-Φ decrease. Almost every rule strictly
                // decreases `Φ = (unlocked, total)` — a coarsen drops `total`, a
                // recut drops `unlocked`, a label drops `unlocked`. `codon-exception`
                // is the exception: on a coding block such as `AAAA->CACC` it
                // re-partitions to the correct codon-merged form at a CONSTANT run
                // count (a lateral, idempotent Coarsen), so `Φ` stays flat while the
                // cut genuinely changes. Asserting strict decrease falsely panics on
                // that correct move; asserting **progress** — `Φ` non-increasing AND
                // the cut actually changed — admits it while still catching the two
                // real bugs: a rule that RAISES `Φ` (non-terminating) or one that
                // fires without changing anything (should have returned `None`).
                //
                // Termination is not weakened in practice: the fixpoint set is
                // confluent (`partition_critical_pair_census` records the only two
                // critical pairs, neither involving `codon-exception`), so no
                // rule can undo another's lateral move to cycle; `codon-exception`
                // is idempotent on its own output (`pieces == before` → `None`); and
                // the lateral cap below is the fallible backstop in every profile. This
                // refines design §4.5's strict-`Φ` statement to match the rule set's
                // actual, terminating behaviour.
                debug_assert!(
                    next.phi() <= cut.phi() && next != cut,
                    "rule `{}` made no progress (Phi rose, or the cut is unchanged): {:?} -> {:?}",
                    rule.id(),
                    cut.phi(),
                    next.phi(),
                );
                // A recut can grow total runs while strictly lowering Phi. Its
                // subsequent strict coarsenings need no lateral-cycle insurance.
                if next.phi() >= cut.phi() {
                    lateral_steps += 1;
                }
                cut = next;
                if lateral_steps >= lateral_cap {
                    return Err(PartitionError::NonConvergent);
                }
                continue 'fixpoint;
            }
        }
        break;
    }
    Ok(cut)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::partition::block_ctx::{FrameContext, Molecule, Provenance};

    fn ctx<'a>(
        reference: &'a [u8],
        resulting: &'a [u8],
        frame: &'a FrameContext,
        prov: &'a Provenance,
    ) -> BlockCtx<'a> {
        BlockCtx {
            reference,
            resulting,
            frame,
            molecule: Molecule::Dna,
            provenance: prov,
        }
    }

    #[test]
    fn review_round6_followup_softmasked_explicit_dup_preserves_bytes_and_lock() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let c = ctx(b"aCGT", b"aACGT", &frame, &prov);
        let run = Run {
            ref_start: 1,
            ref_end: 1,
            alt: b"A".to_vec(),
            label: Label::Dup,
            locked: true,
        };
        let expected = Partition {
            members: vec![Member {
                kind: EditKind::Dup,
                ref_start: 1,
                ref_end: 1,
                inserted: b"A".to_vec(),
            }],
        };
        // Copy recognition ignores case; the splice retains the reference's case.
        assert_eq!([b"a".as_slice(), b"A", b"CGT"].concat(), c.resulting);
        assert_eq!(
            RefApplier.apply(c.reference, &expected),
            Some(b"aACGT".to_vec())
        );
        let cut = Cut::new(&c, vec![run.clone()]).unwrap();
        assert_eq!(cut.runs(), &[run]);
        assert_eq!(cut.to_partition(), expected);
        validate_sound(&c, expected).unwrap();
    }

    #[test]
    fn review_round6_followup_softmasked_inferred_dup_keeps_unlabelled_run() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let c = ctx(b"aCGT", b"aACGT", &frame, &prov);
        let run = Run::unlabelled(1, 1, b"A".to_vec());
        assert_eq!(
            crate::partition::bridge::public_kind(&run, c.reference),
            EditKind::Dup
        );
        let expected = Partition {
            members: vec![Member {
                kind: EditKind::Dup,
                ref_start: 1,
                ref_end: 1,
                inserted: b"A".to_vec(),
            }],
        };
        assert_eq!(
            RefApplier.apply(c.reference, &expected),
            Some(b"aACGT".to_vec())
        );
        let cut = Cut::new(&c, vec![run.clone()]).unwrap();
        assert_eq!(cut.runs(), &[run]);
        assert_eq!(cut.to_partition(), expected);
        validate_sound(&c, expected).unwrap();
    }

    fn review_round6_followup_dup_source_case(label: Label, fold: bool, overlaps: bool) {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let resulting = match (overlaps, fold) {
            (true, false) => b"ACTGTTT".as_slice(),
            (true, true) => b"ACTGTTTAC",
            (false, false) => b"CGTTGTTT",
            (false, true) => b"CGTTGTTTAC",
        };
        let c = ctx(b"ACGTTT", resulting, &frame, &prov);
        let deletion = Run {
            ref_start: if overlaps { 2 } else { 0 },
            ref_end: if overlaps { 4 } else { 1 },
            alt: Vec::new(),
            label: Label::Del,
            locked: false,
        };
        let dup = Run {
            ref_start: 5,
            ref_end: 5,
            alt: b"GTT".to_vec(),
            label,
            locked: label.locks(),
        };
        assert_eq!(
            crate::partition::bridge::public_kind(&dup, c.reference),
            EditKind::Dup
        );
        let mut runs = vec![deletion.clone(), dup.clone()];
        if fold {
            for alt in [b"A", b"C"] {
                runs.push(Run {
                    ref_start: 6,
                    ref_end: 6,
                    alt: alt.to_vec(),
                    label: Label::Ins,
                    locked: false,
                });
            }
        }
        // The splice is sound even if the named source [2,5) was consumed.
        // The extra pair enters the fold path without absorbing the duplication.
        let raw = Partition {
            members: runs.iter().map(Run::to_member).collect(),
        };
        assert_eq!(
            RefApplier.apply(c.reference, &raw),
            Some(resulting.to_vec())
        );
        assert_eq!(fold::has_coincident_collision(&raw.members), fold);
        if fold {
            let folded = fold::fold_coincident_insertions(raw);
            assert_eq!(
                folded.members,
                vec![
                    deletion.to_member(),
                    dup.to_member(),
                    Member {
                        kind: EditKind::Ins,
                        ref_start: 6,
                        ref_end: 6,
                        inserted: b"AC".to_vec(),
                    },
                ]
            );
            assert_eq!(
                RefApplier.apply(c.reference, &folded),
                Some(resulting.to_vec())
            );
        }
        if overlaps {
            assert!(Cut::new(&c, runs).is_err(), "{label:?}, fold={fold}");
        } else {
            let cut = Cut::new(&c, runs).unwrap();
            let mut expected_runs = vec![deletion.clone(), dup];
            let mut expected = Partition {
                members: vec![
                    deletion.to_member(),
                    Member {
                        kind: EditKind::Dup,
                        ref_start: 5,
                        ref_end: 5,
                        inserted: b"GTT".to_vec(),
                    },
                ],
            };
            if fold {
                let folded = Run {
                    ref_start: 6,
                    ref_end: 6,
                    alt: b"AC".to_vec(),
                    label: Label::Ins,
                    locked: false,
                };
                expected.members.push(folded.to_member());
                expected_runs.push(folded);
            }
            assert_eq!(cut.runs(), expected_runs);
            assert_eq!(cut.to_partition(), expected);
            assert_eq!(
                RefApplier.apply(c.reference, &expected),
                Some(resulting.to_vec())
            );
            validate_sound(&c, expected).unwrap();
        }
    }

    #[test]
    fn review_round6_followup_inferred_dup_rejects_consumed_source() {
        review_round6_followup_dup_source_case(Label::Unlabelled, false, true);
    }

    #[test]
    fn review_round6_followup_inferred_dup_rejects_consumed_source_after_fold() {
        review_round6_followup_dup_source_case(Label::Unlabelled, true, true);
    }

    #[test]
    fn review_round6_followup_explicit_dup_consumed_source_controls() {
        for fold in [false, true] {
            review_round6_followup_dup_source_case(Label::Dup, fold, true);
        }
    }

    #[test]
    fn review_round6_followup_inferred_dup_disjoint_source_controls() {
        for fold in [false, true] {
            review_round6_followup_dup_source_case(Label::Unlabelled, fold, false);
        }
    }

    #[test]
    fn review_round6_followup_inferred_sub_rejects_unsupported_reference() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let c = ctx(b"XC", b"AC", &frame, &prov);
        let run = Run::unlabelled(0, 1, b"A".to_vec());
        assert_eq!(
            crate::partition::bridge::public_kind(&run, c.reference),
            EditKind::Sub
        );
        assert_eq!(
            RefApplier.apply(
                c.reference,
                &Partition {
                    members: vec![run.to_member()]
                }
            ),
            Some(b"AC".to_vec())
        );
        assert!(Cut::new(&c, vec![run]).is_err());
    }

    #[test]
    fn review_round6_followup_inferred_sub_rejects_unsupported_payload() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let c = ctx(b"AC", b"XC", &frame, &prov);
        let run = Run::unlabelled(0, 1, b"X".to_vec());
        assert_eq!(
            crate::partition::bridge::public_kind(&run, c.reference),
            EditKind::Sub
        );
        assert_eq!(
            RefApplier.apply(
                c.reference,
                &Partition {
                    members: vec![run.to_member()]
                }
            ),
            Some(b"XC".to_vec())
        );
        assert!(Cut::new(&c, vec![run]).is_err());
    }

    #[test]
    fn review_round6_followup_direct_constructor_alphabet_refusal_controls() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        for (reference, resulting, label, start, end, alt) in [
            (
                b"XC".as_slice(),
                b"AC".as_slice(),
                Label::Sub,
                0,
                1,
                b"A".as_slice(),
            ),
            (b"AC", b"XC", Label::Sub, 0, 1, b"X"),
            (b"AC", b"AXC", Label::Ins, 1, 1, b"X"),
            // Source and payload match: refusal cannot be a copy mismatch.
            (b"XC", b"XXC", Label::Dup, 1, 1, b"X"),
            (b"AC", b"XXC", Label::Delins, 0, 1, b"XX"),
        ] {
            let c = ctx(reference, resulting, &frame, &prov);
            let run = Run {
                ref_start: start,
                ref_end: end,
                alt: alt.to_vec(),
                label,
                locked: label.locks(),
            };
            assert_eq!(
                RefApplier.apply(
                    reference,
                    &Partition {
                        members: vec![run.to_member()]
                    }
                ),
                Some(resulting.to_vec())
            );
            assert!(
                Cut::new(&c, vec![run]).is_err(),
                "{label:?}: {reference:?} -> {resulting:?}"
            );
        }
    }

    #[test]
    fn review_round6_followup_iupac_constructor_controls_preserve_labels_and_locks() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        for (reference, resulting, label, start, end, alt, kind) in [
            (
                b"RC".as_slice(),
                b"AC".as_slice(),
                Label::Sub,
                0,
                1,
                b"A".as_slice(),
                EditKind::Sub,
            ),
            (b"AC", b"YC", Label::Sub, 0, 1, b"Y", EditKind::Sub),
            (b"RC", b"AC", Label::Unlabelled, 0, 1, b"A", EditKind::Sub),
            (b"AC", b"YC", Label::Unlabelled, 0, 1, b"Y", EditKind::Sub),
            (b"AC", b"ARC", Label::Ins, 1, 1, b"R", EditKind::Ins),
            (b"RC", b"RRC", Label::Dup, 1, 1, b"R", EditKind::Dup),
            (b"AC", b"RNC", Label::Delins, 0, 1, b"RN", EditKind::Delins),
        ] {
            let c = ctx(reference, resulting, &frame, &prov);
            let run = Run {
                ref_start: start,
                ref_end: end,
                alt: alt.to_vec(),
                label,
                locked: label.locks(),
            };
            let expected = Partition {
                members: vec![Member {
                    kind,
                    ref_start: start,
                    ref_end: end,
                    inserted: alt.to_vec(),
                }],
            };
            assert_eq!(
                RefApplier.apply(reference, &expected),
                Some(resulting.to_vec())
            );
            let cut = Cut::new(&c, vec![run.clone()]).unwrap();
            assert_eq!(cut.runs(), &[run]);
            assert_eq!(cut.to_partition(), expected);
            validate_sound(&c, expected).unwrap();
        }
    }

    #[test]
    fn review_round6_followup_junction_identity_shared_validity_rejects_changed_junction() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        for (kind, start, end, alt, resulting) in [
            (EditKind::Ins, 2, 2, b"G".as_slice(), b"ACGGT".as_slice()),
            (EditKind::Sub, 1, 2, b"T", b"ATGT"),
            (EditKind::Sub, 2, 3, b"A", b"ACAT"),
        ] {
            let c = ctx(b"ACGT", resulting, &frame, &prov);
            let mut members = vec![
                Member {
                    kind: EditKind::Identity,
                    ref_start: 2,
                    ref_end: 2,
                    inserted: Vec::new(),
                },
                Member {
                    kind,
                    ref_start: start,
                    ref_end: end,
                    inserted: alt.to_vec(),
                },
            ];
            members.sort_by_key(|m| (m.ref_start, m.ref_end));
            let partition = Partition { members };
            assert_eq!(
                RefApplier.apply(c.reference, &partition),
                Some(resulting.to_vec())
            );
            assert!(
                validate_sound(&c, partition).is_err(),
                "{kind:?} [{start},{end})"
            );
        }
    }

    fn review_round6_followup_junction_identity_constructor_case(label: Label) {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        for (edit_label, start, end, alt, resulting) in [
            (Label::Ins, 2, 2, b"G".as_slice(), b"ACGGT".as_slice()),
            (Label::Sub, 1, 2, b"T", b"ATGT"),
            (Label::Sub, 2, 3, b"A", b"ACAT"),
        ] {
            let c = ctx(b"ACGT", resulting, &frame, &prov);
            let identity = Run {
                ref_start: 2,
                ref_end: 2,
                alt: Vec::new(),
                label,
                locked: false,
            };
            if label == Label::Unlabelled {
                assert_eq!(
                    crate::partition::bridge::public_kind(&identity, c.reference),
                    EditKind::Identity
                );
            }
            let edit = Run {
                ref_start: start,
                ref_end: end,
                alt: alt.to_vec(),
                label: edit_label,
                locked: false,
            };
            let raw = Partition {
                members: vec![identity.to_member(), edit.to_member()],
            };
            assert_eq!(
                RefApplier.apply(c.reference, &raw),
                Some(resulting.to_vec())
            );
            assert!(
                Cut::new(&c, vec![identity, edit]).is_err(),
                "{label:?}, {edit_label:?} [{start},{end})"
            );
        }
    }

    #[test]
    fn review_round6_followup_explicit_junction_identity_rejects_changed_junction() {
        review_round6_followup_junction_identity_constructor_case(Label::Identity);
    }

    #[test]
    fn review_round6_followup_inferred_junction_identity_rejects_changed_junction() {
        review_round6_followup_junction_identity_constructor_case(Label::Unlabelled);
    }

    #[test]
    fn review_round6_followup_junction_identity_standalone_and_disjoint_controls() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        for label in [Label::Identity, Label::Unlabelled] {
            for (outside, resulting) in [
                (None, b"ACGT".as_slice()),
                (Some((0, b"T".as_slice())), b"TCGT"),
                (Some((3, b"A".as_slice())), b"ACGA"),
            ] {
                let c = ctx(b"ACGT", resulting, &frame, &prov);
                let mut runs = vec![Run {
                    ref_start: 2,
                    ref_end: 2,
                    alt: Vec::new(),
                    label,
                    locked: false,
                }];
                let mut expected = Partition {
                    members: vec![Member {
                        kind: EditKind::Identity,
                        ref_start: 2,
                        ref_end: 2,
                        inserted: Vec::new(),
                    }],
                };
                if let Some((start, alt)) = outside {
                    let sub = Run {
                        ref_start: start,
                        ref_end: start + 1,
                        alt: alt.to_vec(),
                        label: Label::Sub,
                        locked: false,
                    };
                    expected.members.push(sub.to_member());
                    runs.push(sub);
                }
                runs.sort_by_key(|r| (r.ref_start, r.ref_end));
                expected.members.sort_by_key(|m| (m.ref_start, m.ref_end));
                assert_eq!(
                    RefApplier.apply(c.reference, &expected),
                    Some(resulting.to_vec())
                );
                assert_eq!(validate_sound(&c, expected.clone()).unwrap(), expected);
                let cut = Cut::new(&c, runs.clone()).unwrap();
                assert_eq!(cut.runs(), runs);
                assert_eq!(cut.to_partition(), expected);
            }
        }
    }

    #[test]
    fn review_round6_cut_rejects_unrenderable_explicit_labels_but_keeps_valid_labels() {
        use crate::partition::metrics::{RefApplier, SequenceApplier};
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        for (label, start, end, alt, resulting) in [
            (Label::Sub, 1, 3, b"AC".as_slice(), b"AACT".as_slice()),
            (Label::Sub, 1, 2, b"AA", b"AAAGT"),
            (Label::Sub, 1, 1, b"T", b"ATCGT"),
            (Label::Del, 1, 1, b"", b"ACGT"),
            (Label::Ins, 1, 2, b"T", b"ATGT"),
            (Label::Ins, 1, 1, b"", b"ACGT"),
            (Label::Dup, 1, 1, b"G", b"AGCGT"),
            (Label::Dup, 1, 1, b"AC", b"AACCGT"),
            (Label::Dup, 1, 2, b"C", b"ACGT"),
            (Label::Dup, 1, 1, b"", b"ACGT"),
            (Label::Inv, 0, 1, b"T", b"TCGT"),
            (Label::Delins, 1, 1, b"T", b"ATCGT"),
            (Label::Delins, 1, 2, b"", b"AGT"),
        ] {
            let c = ctx(b"ACGT", resulting, &frame, &prov);
            let run = Run {
                ref_start: start,
                ref_end: end,
                alt: alt.to_vec(),
                label,
                locked: label.locks(),
            };
            // All witnesses splice to the requested bytes; refusal must be for
            // the explicit label, not a mismatched resulting sequence.
            assert_eq!(
                RefApplier.apply(
                    c.reference,
                    &Partition {
                        members: vec![run.to_member()],
                    }
                ),
                Some(resulting.to_vec())
            );
            // Geometry errors have no established Unsound/Unrenderable split;
            // this test requires refusal without selecting a new error contract.
            assert!(
                Cut::new(&c, vec![run]).is_err(),
                "{label:?} [{start},{end}) {alt:?}"
            );
        }
        for (label, start, end, alt, resulting, kind) in [
            (
                Label::Sub,
                1,
                2,
                b"T".as_slice(),
                b"ATGT".as_slice(),
                EditKind::Sub,
            ),
            (Label::Del, 1, 2, b"", b"AGT", EditKind::Del),
            (Label::Ins, 1, 1, b"T", b"ATCGT", EditKind::Ins),
            (Label::Dup, 1, 1, b"A", b"AACGT", EditKind::Dup),
            (Label::Inv, 0, 2, b"GT", b"GTGT", EditKind::Inv),
            (Label::Delins, 1, 3, b"TTT", b"ATTTT", EditKind::Delins),
            (Label::Identity, 1, 3, b"CG", b"ACGT", EditKind::Identity),
            (Label::Identity, 2, 2, b"", b"ACGT", EditKind::Identity),
            (Label::Unlabelled, 1, 2, b"T", b"ATGT", EditKind::Sub),
            (Label::Unlabelled, 1, 2, b"", b"AGT", EditKind::Del),
            (Label::Unlabelled, 1, 1, b"T", b"ATCGT", EditKind::Ins),
            (Label::Unlabelled, 1, 1, b"A", b"AACGT", EditKind::Dup),
            (Label::Unlabelled, 0, 2, b"GT", b"GTGT", EditKind::Inv),
            (Label::Unlabelled, 1, 3, b"TTT", b"ATTTT", EditKind::Delins),
        ] {
            let c = ctx(b"ACGT", resulting, &frame, &prov);
            let run = Run {
                ref_start: start,
                ref_end: end,
                alt: alt.to_vec(),
                label,
                locked: label.locks(),
            };
            let cut = Cut::new(&c, vec![run.clone()]).unwrap();
            assert_eq!(cut.runs(), &[run]);
            let expected = Partition {
                members: vec![Member {
                    kind,
                    ref_start: start,
                    ref_end: end,
                    inserted: if matches!(kind, EditKind::Inv | EditKind::Identity) {
                        Vec::new()
                    } else {
                        alt.to_vec()
                    },
                }],
            };
            assert_eq!(cut.to_partition(), expected);
            assert_eq!(
                RefApplier.apply(c.reference, &expected),
                Some(resulting.to_vec())
            );
            #[cfg(feature = "dev")]
            assert!(
                crate::normalize::merge::render_partition_via_adapter(&expected, c.reference)
                    .is_ok()
            );
        }
    }

    #[test]
    fn review_round6_strict_progress_recut_reaches_normal_form_beyond_seed_cap() {
        use crate::partition::metrics::SequenceApplier;
        const COPIES: usize = 400;
        struct ExpandIntoLockedInversions;
        impl Rule for ExpandIntoLockedInversions {
            fn id(&self) -> &'static str {
                "test:round6-recut"
            }
            fn kind(&self) -> RuleKind {
                RuleKind::Recut
            }
            fn scope(&self) -> Scope {
                Scope::ANY
            }
            fn authority(&self) -> Authority {
                Authority::HouseChoice("test-only")
            }
            fn apply(&self, cut: &Cut, ctx: &BlockCtx) -> Option<Cut> {
                if cut.runs().len() != 1 || cut.runs()[0].label != Label::Unlabelled {
                    return None;
                }
                let runs = (0..COPIES)
                    .map(|i| Run {
                        ref_start: 2 * i,
                        ref_end: 2 * i + 2,
                        alt: b"GT".to_vec(),
                        label: Label::Inv,
                        locked: true,
                    })
                    .collect();
                let next = Cut::new(ctx, runs).expect("each AC->GT inversion is valid");
                assert_eq!(cut.phi(), (1, 1));
                assert_eq!(next.phi(), (0, COPIES));
                assert!(next.phi() < cut.phi());
                Some(next)
            }
        }
        // Test-only authority deliberately permits absorption of these locks.
        // Concatenating adjacent AC repeats remains one exact GT-repeat Inv.
        struct CoarsenAdjacentInversions;
        impl Rule for CoarsenAdjacentInversions {
            fn id(&self) -> &'static str {
                "test:round6-coarsen"
            }
            fn kind(&self) -> RuleKind {
                RuleKind::Coarsen
            }
            fn scope(&self) -> Scope {
                Scope::ANY
            }
            fn authority(&self) -> Authority {
                Authority::HouseChoice("test-only")
            }
            fn apply(&self, cut: &Cut, ctx: &BlockCtx) -> Option<Cut> {
                if cut.runs().len() < 2 {
                    return None;
                }
                let mut runs = cut.runs().to_vec();
                let second = runs.remove(1);
                assert_eq!(runs[0].ref_end, second.ref_start);
                assert_eq!(runs[0].label, Label::Inv);
                assert_eq!(second.label, Label::Inv);
                assert!(runs[0].locked && second.locked);
                runs[0].ref_end = second.ref_end;
                runs[0].alt.extend_from_slice(&second.alt);
                let next = Cut::new(ctx, runs).expect("merged repeat is an exact inversion");
                assert_eq!(next.phi(), (0, cut.runs().len() - 1));
                assert!(next.phi() < cut.phi());
                Some(next)
            }
        }
        let reference = b"AC".repeat(COPIES);
        let resulting = b"GT".repeat(COPIES);
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let c = ctx(&reference, &resulting, &frame, &prov);
        let seed = Cut::new(
            &c,
            vec![Run::unlabelled(0, reference.len(), resulting.clone())],
        )
        .unwrap();
        let recut = ExpandIntoLockedInversions;
        let coarsen = CoarsenAdjacentInversions;
        let normal = run_engine(seed, &c, &[&recut, &coarsen]).expect("strict rewrites converge");
        assert_eq!(
            normal.runs(),
            &[Run {
                ref_start: 0,
                ref_end: 2 * COPIES,
                alt: resulting.clone(),
                label: Label::Inv,
                locked: true,
            }]
        );
        assert_eq!(normal.phi(), (0, 1));
        assert!(recut.apply(&normal, &c).is_none());
        assert!(
            coarsen.apply(&normal, &c).is_none(),
            "return only a normal form"
        );
        assert_eq!(
            crate::partition::metrics::RefApplier.apply(c.reference, &normal.to_partition()),
            Some(resulting)
        );
    }

    #[test]
    fn review_round6_lateral_cycle_returns_exact_nonconvergent_error() {
        struct ShiftDeletionBackAndForth;
        impl Rule for ShiftDeletionBackAndForth {
            fn id(&self) -> &'static str {
                "test:round6-lateral-cycle"
            }
            fn kind(&self) -> RuleKind {
                RuleKind::Coarsen
            }
            fn scope(&self) -> Scope {
                Scope::ANY
            }
            fn authority(&self) -> Authority {
                Authority::HouseChoice("test-only")
            }
            fn apply(&self, cut: &Cut, ctx: &BlockCtx) -> Option<Cut> {
                // Deleting either of two adjacent identical bases is sound, but
                // alternating the placement never reaches a normal form.
                let start = usize::from(cut.runs()[0].ref_start == 0);
                let next = Cut::new(
                    ctx,
                    vec![Run {
                        ref_start: start,
                        ref_end: start + 1,
                        alt: Vec::new(),
                        label: Label::Del,
                        locked: false,
                    }],
                )
                .expect("either deletion reconstructs AA");
                assert_eq!(next.phi(), cut.phi());
                assert_ne!(&next, cut, "every lateral step genuinely changes the cut");
                Some(next)
            }
        }
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let c = ctx(b"AAA", b"AA", &frame, &prov);
        let seed = Cut::new(
            &c,
            vec![Run {
                ref_start: 0,
                ref_end: 1,
                alt: Vec::new(),
                label: Label::Del,
                locked: false,
            }],
        )
        .unwrap();
        let cycle = ShiftDeletionBackAndForth;
        let other = cycle.apply(&seed, &c).unwrap();
        assert_eq!(cycle.apply(&other, &c), Some(seed.clone()));
        assert_eq!(
            run_engine(seed, &c, &[&cycle]),
            Err(PartitionError::NonConvergent),
        );
    }

    #[test]
    fn review_round5_cut_rejects_label_payload_disagreement() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        for (label, resulting, bad, good) in [
            (
                Label::Inv,
                b"GT".as_slice(),
                b"AA".as_slice(),
                b"GT".as_slice(),
            ),
            (Label::Identity, b"AC", b"AA", b"AC"),
            (Label::Del, b"", b"AA", b""),
        ] {
            let c = ctx(b"AC", resulting, &frame, &prov);
            let run = |alt: &[u8]| Run {
                ref_start: 0,
                ref_end: 2,
                alt: alt.to_vec(),
                label,
                locked: label.locks(),
            };
            assert!(Cut::new(&c, vec![run(bad)]).is_err(), "{label:?}");
            let cut = Cut::new(&c, vec![run(good)]).unwrap();
            assert_eq!(crate::partition::bridge::cut_to_pieces(&cut)[0].alt, good);
        }
    }

    #[test]
    fn review_round5_cut_orders_runs_and_keeps_coincident_payload_order() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let c = ctx(b"ACGT", b"TCTT", &frame, &prov);
        let cut = Cut::new(
            &c,
            vec![
                Run::unlabelled(2, 3, b"T".to_vec()),
                Run::unlabelled(0, 1, b"T".to_vec()),
            ],
        )
        .unwrap();
        assert_eq!(
            cut.runs().iter().map(|r| r.ref_start).collect::<Vec<_>>(),
            vec![0, 2]
        );
        let c = ctx(b"ACGT", b"ATTCGTG", &frame, &prov);
        let cut = Cut::new(
            &c,
            vec![
                Run::unlabelled(4, 4, b"G".to_vec()),
                Run::unlabelled(1, 1, b"T".to_vec()),
                Run::unlabelled(1, 1, b"T".to_vec()),
            ],
        )
        .unwrap();
        assert_eq!(cut.runs()[0].alt, b"TT");
        let c = ctx(b"AC", b"ATGC", &frame, &prov);
        let cut = Cut::new(
            &c,
            vec![
                Run::unlabelled(1, 1, b"T".to_vec()),
                Run::unlabelled(1, 1, b"G".to_vec()),
            ],
        )
        .unwrap();
        assert_eq!(cut.runs()[0].alt, b"TG");
    }

    #[test]
    fn review_round5_public_partition_types_unlabelled_runs() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        for (reference, resulting, start, end, alt, kind) in [
            (
                b"AC".as_slice(),
                b"AT".as_slice(),
                1,
                2,
                b"T".as_slice(),
                EditKind::Sub,
            ),
            (b"AC", b"A", 1, 2, b"", EditKind::Del),
            (b"AC", b"ATC", 1, 1, b"T", EditKind::Ins),
            (b"AC", b"ACC", 2, 2, b"C", EditKind::Dup),
            (b"AC", b"GT", 0, 2, b"GT", EditKind::Inv),
            (b"AC", b"TTT", 0, 2, b"TTT", EditKind::Delins),
        ] {
            let c = ctx(reference, resulting, &frame, &prov);
            let cut = Cut::new(&c, vec![Run::unlabelled(start, end, alt.to_vec())]).unwrap();
            let partition = cut.to_partition();
            assert_eq!(
                partition.members[0].kind, kind,
                "{reference:?}->{resulting:?}"
            );
            validate_sound(&c, partition).unwrap();
        }
        let c = ctx(b"AC", b"GT", &frame, &prov);
        let cut = Cut::new(
            &c,
            vec![Run {
                ref_start: 0,
                ref_end: 2,
                alt: b"GT".to_vec(),
                label: Label::Delins,
                locked: false,
            }],
        )
        .unwrap();
        assert_eq!(cut.to_partition().members[0].kind, EditKind::Delins);
    }

    // A trivial `Label` rule: type a lone `A->` (net deletion of one base) run as `Del`.
    // Exists only to exercise the engine end to end; the real rules land in §10 step 1.
    struct LabelLoneDel;
    impl Rule for LabelLoneDel {
        fn id(&self) -> &'static str {
            "test:label-lone-del"
        }
        fn kind(&self) -> RuleKind {
            RuleKind::Label
        }
        fn scope(&self) -> Scope {
            Scope {
                direction: DirectionScope::NetDeletion,
                ..Scope::ANY
            }
        }
        fn authority(&self) -> Authority {
            Authority::HouseChoice("test-only")
        }
        fn apply(&self, cut: &Cut, _ctx: &BlockCtx) -> Option<Cut> {
            let mut runs = cut.runs().to_vec();
            let r = runs.iter_mut().find(|r| {
                r.label == Label::Unlabelled && r.alt.is_empty() && r.ref_end > r.ref_start
            })?;
            r.label = Label::Del;
            // Label rule never locks Del, so re-running would re-find nothing (label
            // is no longer Unlabelled) — Phi's unlocked count is unchanged, so the
            // engine must not treat a non-locking label as a rewrite. Represent that
            // by locking here for the test so Phi strictly decreases; real Label rules
            // for Del/Sub/etc. are applied once by the engine per run and are not
            // counted as rewrites (design §4.5). We lock to keep the test's Phi honest.
            r.locked = true;
            Some(Cut::new(_ctx, runs).expect("the test label preserves geometry"))
        }
    }

    #[test]
    fn cut_new_rejects_an_unsound_partition() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        // reference `AC`, resulting `AT`: a run claiming ref[1..2] -> `G` does NOT
        // round-trip to `AT`, so Cut::new must reject it.
        let c = ctx(b"AC", b"AT", &frame, &prov);
        let bad = vec![Run::unlabelled(1, 2, b"G".to_vec())];
        assert_eq!(Cut::new(&c, bad), Err(PartitionError::Unsound));
    }

    #[test]
    fn cut_new_folds_a_coincident_dup_ins_collision_into_one_unlocked_ins() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        // The #2203 shape: a peeled `dup` (locked) and a plain `ins` at interbase 2.
        // reference AC -> ACACG: dup(2,"AC") + ins(2,"G") splice to AC+AC+G. `Cut::new`
        // must fold them to one renderable `Ins` rather than reject as Unrenderable.
        let c = ctx(b"AC", b"ACACG", &frame, &prov);
        let locked_dup = Run {
            ref_start: 2,
            ref_end: 2,
            alt: b"AC".to_vec(),
            label: Label::Dup,
            locked: true,
        };
        let ins = Run::unlabelled(2, 2, b"G".to_vec());
        let cut = Cut::new(&c, vec![locked_dup, ins]).expect("folds instead of rejecting");
        assert_eq!(cut.runs().len(), 1, "the two collide-folded into one run");
        let r = &cut.runs()[0];
        assert_eq!((r.ref_start, r.ref_end), (2, 2));
        assert_eq!(r.alt, b"ACG", "payloads concatenate in run order");
        assert_eq!(
            r.label,
            Label::Ins,
            "a dup+ins collision denotes one insertion"
        );
        assert!(!r.locked, "the folded insertion is unlocked");
    }

    #[test]
    fn cut_new_preserves_a_label_and_lock_on_a_non_colliding_run() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        // A locked `Inv` run with no collision must survive Cut::new untouched — the
        // fast path keeps the original labelled runs (the byte-identity invariant).
        let c = ctx(b"AAGCTA", b"TAGCTT", &frame, &prov);
        let locked_inv = Run {
            ref_start: 0,
            ref_end: 6,
            alt: b"TAGCTT".to_vec(),
            label: Label::Inv,
            locked: true,
        };
        let cut = Cut::new(&c, vec![locked_inv.clone()]).expect("sound");
        assert_eq!(
            cut.runs(),
            &[locked_inv],
            "label and lock preserved verbatim"
        );
    }

    #[test]
    fn cut_new_accepts_a_sound_partition_and_engine_reaches_a_normal_form() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        // reference `ACG`, resulting `AG`: delete ref[1..2] (`C`). Sound.
        let c = ctx(b"ACG", b"AG", &frame, &prov);
        let seed = Cut::new(&c, vec![Run::unlabelled(1, 2, Vec::new())]).expect("sound");
        assert_eq!(seed.phi(), (1, 1)); // one unlocked run

        let rules: [&dyn Rule; 1] = [&LabelLoneDel];
        let normal = run_engine(seed, &c, &rules).expect("label rule converges");
        assert_eq!(normal.runs().len(), 1);
        assert_eq!(normal.runs()[0].label, Label::Del);
        assert_eq!(normal.phi(), (0, 1)); // the run is now locked, so Phi decreased
    }

    #[test]
    fn engine_with_no_rules_returns_the_seed_unchanged() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let c = ctx(b"ACG", b"AG", &frame, &prov);
        let seed = Cut::new(&c, vec![Run::unlabelled(1, 2, Vec::new())]).expect("sound");
        let normal = run_engine(seed.clone(), &c, &[] as &[&dyn Rule]).expect("no rules converge");
        assert_eq!(normal, seed);
    }

    #[test]
    fn the_molecule_limb_admits_dna_and_refuses_rna_and_protein() {
        let frame = FrameContext::NonCoding;
        let prov = Provenance::none();
        let dna_only = Scope {
            molecule: MoleculeScope::DnaOnly,
            ..Scope::ANY
        };
        for (molecule, want) in [
            (Molecule::Dna, true),
            (Molecule::Rna, false),
            (Molecule::Protein, false),
        ] {
            let c = BlockCtx {
                reference: b"AC",
                resulting: b"AT",
                frame: &frame,
                molecule,
                provenance: &prov,
            };
            assert_eq!(dna_only.admits(&c), want, "{molecule:?}");
            assert!(Scope::ANY.admits(&c), "ANY admits every molecule");
        }
    }

    #[test]
    fn the_frame_limb_admits_only_a_coding_frame() {
        let prov = Provenance::none();
        let needs_frame = Scope {
            frame: FrameScope::NeedsCodingFrame,
            ..Scope::ANY
        };
        let coding = FrameContext::coding(0, Some(0), None);
        let non_coding = FrameContext::NonCoding;
        let coding_ctx = BlockCtx {
            reference: b"AC",
            resulting: b"AT",
            frame: &coding,
            molecule: Molecule::Dna,
            provenance: &prov,
        };
        let non_coding_ctx = BlockCtx {
            reference: b"AC",
            resulting: b"AT",
            frame: &non_coding,
            molecule: Molecule::Dna,
            provenance: &prov,
        };
        assert!(needs_frame.admits(&coding_ctx));
        assert!(!needs_frame.admits(&non_coding_ctx));
        assert!(Scope::ANY.admits(&non_coding_ctx));
    }

    #[test]
    fn the_limbs_are_conjoined() {
        let prov = Provenance::none();
        let frame = FrameContext::NonCoding;
        // DnaOnly + NetDeletion: a DNA net insertion fails on direction, an RNA net
        // deletion fails on molecule; only DNA + net deletion passes.
        let scope = Scope {
            molecule: MoleculeScope::DnaOnly,
            frame: FrameScope::Any,
            direction: DirectionScope::NetDeletion,
        };
        let dna_del = BlockCtx {
            reference: b"ACG",
            resulting: b"AG",
            frame: &frame,
            molecule: Molecule::Dna,
            provenance: &prov,
        };
        let dna_ins = BlockCtx {
            reference: b"AG",
            resulting: b"ACG",
            frame: &frame,
            molecule: Molecule::Dna,
            provenance: &prov,
        };
        let rna_del = BlockCtx {
            reference: b"ACG",
            resulting: b"AG",
            frame: &frame,
            molecule: Molecule::Rna,
            provenance: &prov,
        };
        assert!(scope.admits(&dna_del));
        assert!(!scope.admits(&dna_ins));
        assert!(!scope.admits(&rna_del));
    }
}
