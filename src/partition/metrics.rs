//! Soundness primitives: round-trip and renderability — the two hard gates
//! (design §6.3). Pure over `(reference, resulting)` / a partition, so they live
//! in `partition` and are shared by both the harness and any production caller.
//! The PROFILE / scoring metrics (agreement, member counts, idempotence) stay in
//! `bakeoff::metrics`, since they are a measurement concern.

use crate::partition::block_ctx::BlockCtx;
use crate::partition::output::{EditKind, Member, Partition};

/// Reconstruct the resulting sequence by applying a partition to a reference.
/// Injected so metrics are testable without ferro's production renderer.
pub trait SequenceApplier {
    fn apply(&self, reference: &[u8], p: &Partition) -> Option<Vec<u8>>;
}

/// Reverse complement over the full IUPAC alphabet, `None` on a byte it does not
/// model. Routed through [`crate::sequence::complement_base`] so an `Inv` round-trips
/// under the same definition `merge::is_inversion` used to type it: a span holding an
/// ambiguity code (`R` pairs with `Y`) is an inversion there, so it must apply as one
/// here, and a span holding an unmodelled byte is no inversion at all.
fn revcomp(b: &[u8]) -> Option<Vec<u8>> {
    b.iter()
        .rev()
        .map(|c| crate::sequence::complement_base(*c))
        .collect()
}

/// Splices members into the reference in reference order. Members must be
/// sorted-able, non-overlapping, and in-bounds; otherwise returns None.
pub struct RefApplier;

impl SequenceApplier for RefApplier {
    fn apply(&self, reference: &[u8], p: &Partition) -> Option<Vec<u8>> {
        let mut out = Vec::with_capacity(reference.len());
        let mut cursor = 0usize;
        // The splice reads members in ascending `(ref_start, ref_end)` order — at a
        // shared start, a zero-width edit (Identity/Ins) must precede a span so it
        // does not read as an overlap against the cursor. A `Cut`'s members already
        // arrive in that order (the ruled and canonical paths both build them in
        // reference order), which is every call on the production round-trip gate,
        // so the common case borrows them and pays for neither the clone nor the
        // sort. Only an out-of-order caller owns and sorts a copy; the splice below
        // is identical either way (see `apply_is_order_independent`).
        let owned: Vec<Member>;
        let members: &[Member] = if p.members.is_sorted_by_key(|m| (m.ref_start, m.ref_end)) {
            &p.members
        } else {
            let mut v = p.members.clone();
            v.sort_by_key(|m| (m.ref_start, m.ref_end));
            owned = v;
            &owned
        };
        for m in members {
            if m.ref_start < cursor || m.ref_end > reference.len() || m.ref_start > m.ref_end {
                return None; // overlap or out of bounds
            }
            out.extend_from_slice(&reference[cursor..m.ref_start]);
            match m.kind {
                EditKind::Identity => out.extend_from_slice(&reference[m.ref_start..m.ref_end]),
                EditKind::Del => {}
                EditKind::Ins | EditKind::Delins | EditKind::Dup | EditKind::Sub => {
                    out.extend_from_slice(&m.inserted)
                }
                EditKind::Inv => {
                    out.extend_from_slice(&revcomp(&reference[m.ref_start..m.ref_end])?)
                }
            }
            cursor = m.ref_end;
        }
        out.extend_from_slice(&reference[cursor..]);
        Some(out)
    }
}

/// Round-trip soundness: does the partition, applied to the reference, rebuild
/// the block's resulting sequence? A hard gate — a failing arm is broken, not ugly.
pub fn round_trips(applier: &dyn SequenceApplier, ctx: &BlockCtx, p: &Partition) -> bool {
    applier.apply(ctx.reference, p).as_deref() == Some(ctx.resulting)
}

/// Renderability (a hard gate, distinct from round-trip): can this partition be
/// written as valid HGVS at all? The one way it can fail that [`round_trips`]
/// does NOT catch is the #486 coincident-slot violation (the #2203 rederive bug):
/// two content-bearing insertions anchored at the *same* interbase. In this model
/// both `Ins` and a peeled `Dup` are zero-width members (`ref_start == ref_end`),
/// so two of them at one offset are two insertions into one slot — invalid HGVS,
/// which production's #486 guard rejects. [`RefApplier`] is BLIND to it: at a
/// shared offset `p` a zero-width member passes `p < cursor` (`p < p` is false)
/// and its payload is byte-concatenated with the other's, so the partition
/// "round-trips" while being unrenderable.
///
/// Zero-width `Identity` members add no content, but assert that their junction
/// and both rendered flanks are unchanged. They cannot coexist with a sibling
/// that changes that junction or either flank. Span members occupy a range,
/// not a slot; `RefApplier` already rejects overlapping spans.
pub fn is_renderable(p: &Partition) -> bool {
    let mut occupied = std::collections::HashSet::new();
    for m in &p.members {
        let content_bearing_zero_width = m.ref_start == m.ref_end && m.kind != EditKind::Identity;
        if content_bearing_zero_width && !occupied.insert(m.ref_start) {
            return false; // a second insertion at an already-occupied interbase
        }
    }
    junction_identities_are_consistent(&p.members)
}

/// A zero-width identity renders its flanks and their junction as unchanged.
/// Neutral splicing alone cannot detect a sibling contradicting that assertion.
pub(crate) fn junction_identities_are_consistent(
    members: &[crate::partition::output::Member],
) -> bool {
    members
        .iter()
        .filter(|member| member.kind == EditKind::Identity && member.ref_start == member.ref_end)
        .all(|identity| {
            let point = identity.ref_start;
            !members.iter().any(|member| {
                if member.kind == EditKind::Identity {
                    false
                } else if member.ref_start == member.ref_end {
                    member.ref_start == point && !member.inserted.is_empty()
                } else {
                    member.ref_start < point.saturating_add(1)
                        && member.ref_end > point.saturating_sub(1)
                }
            })
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::partition::block_ctx::{BlockCtx, FrameContext, Molecule, Provenance};
    use crate::partition::output::Member;

    fn m(kind: EditKind, ref_start: usize, ref_end: usize, inserted: &str) -> Member {
        Member {
            kind,
            ref_start,
            ref_end,
            inserted: inserted.as_bytes().to_vec(),
        }
    }

    /// An `Inv` applies under the IUPAC complement `merge::is_inversion` types it
    /// with: `R` pairs with `Y`, so `RT` inverts to `AY`. A span holding a byte no
    /// complement models is not an inversion, so the partition does not apply.
    #[test]
    fn inversion_applies_under_the_iupac_complement() {
        let inv = |reference: &[u8]| {
            RefApplier.apply(
                reference,
                &Partition {
                    members: vec![m(EditKind::Inv, 0, 2, "")],
                },
            )
        };
        assert_eq!(inv(b"RT"), Some(b"AY".to_vec()));
        assert_eq!(inv(b"ACGG"), Some(b"GTGG".to_vec()));
        // Soft-masked reference bases complement as `is_inversion` compares them.
        assert_eq!(inv(b"ac"), Some(b"GT".to_vec()));
        assert_eq!(inv(b"XT"), None, "an unmodelled byte has no complement");
    }

    /// The #2203 shape: a peeled zero-width `Dup` and a plain zero-width `Ins` at
    /// the SAME interbase. It round-trips (RefApplier byte-concatenates the two
    /// payloads, blind to the collision) yet is unrenderable (#486 coincident
    /// slot). The gate catches exactly what the applier cannot.
    #[test]
    fn coincident_insertions_round_trip_but_are_unrenderable() {
        let reference = b"AC";
        // Dup of "AC" at interbase 2, and an Ins of "G" at interbase 2.
        let p = Partition {
            members: vec![m(EditKind::Dup, 2, 2, "AC"), m(EditKind::Ins, 2, 2, "G")],
        };
        let frame = FrameContext::NonCoding;
        let provenance = Provenance::none();
        let ctx = BlockCtx {
            reference,
            resulting: b"ACACG",
            frame: &frame,
            molecule: Molecule::Dna,
            provenance: &provenance,
        };
        assert!(
            round_trips(&RefApplier, &ctx, &p),
            "RefApplier is blind: the two payloads concatenate to ACACG"
        );
        assert!(
            !is_renderable(&p),
            "two content-bearing insertions at interbase 2 violate #486"
        );
    }

    /// An insertion changes the junction a zero-width identity asserts unchanged.
    #[test]
    fn a_zero_width_identity_cannot_claim_an_inserted_junction_is_unchanged() {
        let p = Partition {
            members: vec![m(EditKind::Ins, 2, 2, "G"), m(EditKind::Identity, 2, 2, "")],
        };
        assert!(!is_renderable(&p), "the junction is not unchanged");
        assert!(is_renderable(&Partition {
            members: vec![m(EditKind::Identity, 2, 2, "")],
        }));
    }

    /// One insertion per interbase is renderable, including two insertions at
    /// DIFFERENT interbases.
    #[test]
    fn insertions_at_distinct_interbases_are_renderable() {
        let one = Partition {
            members: vec![m(EditKind::Ins, 2, 2, "G")],
        };
        let two_distinct = Partition {
            members: vec![m(EditKind::Ins, 1, 1, "G"), m(EditKind::Dup, 3, 3, "AC")],
        };
        assert!(is_renderable(&one));
        assert!(is_renderable(&two_distinct));
    }

    /// `RefApplier::apply` is order-independent: members handed to it out of
    /// reference order splice to the same sequence as the ascending list. This
    /// pins the reordering fallback the fast path relies on — a `Cut`'s members
    /// already arrive ascending (both the ruled and canonical paths build them in
    /// reference order), so `apply` skips the clone-and-sort, but an out-of-order
    /// caller must still get the reference-order splice.
    #[test]
    fn apply_is_order_independent() {
        let reference = b"ACGTACGT";
        let ascending = Partition {
            members: vec![m(EditKind::Del, 2, 4, ""), m(EditKind::Ins, 6, 6, "XX")],
        };
        let shuffled = Partition {
            members: vec![m(EditKind::Ins, 6, 6, "XX"), m(EditKind::Del, 2, 4, "")],
        };
        let expected = b"ACACXXGT";
        assert_eq!(
            RefApplier.apply(reference, &ascending).as_deref(),
            Some(&expected[..]),
            "ascending members splice in reference order",
        );
        assert_eq!(
            RefApplier.apply(reference, &shuffled).as_deref(),
            Some(&expected[..]),
            "shuffled members are reordered before splicing",
        );
    }
}
