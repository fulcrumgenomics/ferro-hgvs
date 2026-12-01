//! SPDI (Sequence Position Deletion Insertion) variant representation.
//!
//! SPDI is a contextual variant representation format developed by NCBI that
//! provides an unambiguous way to describe sequence variants. The format is:
//!
//! ```text
//! sequence:position:deletion:insertion
//! ```
//!
//! Where:
//! - `sequence`: Reference sequence identifier (e.g., NC_000001.11)
//! - `position`: 0-based position (interbase coordinate)
//! - `deletion`: Deleted sequence (can be empty for insertions), or the
//!   number of deleted bases written as a non-negative integer
//! - `insertion`: Inserted sequence (can be empty for deletions)
//!
//! The SPDI paper defines the deletion field as "a non-negative integer
//! deletion length, i.e. the reference allele length", with the literal
//! sequence as an alternate representation (Holmes et al. 2020, §2.1), and
//! NCBI's notation page gives `Seq1:4:1:`. Both spellings parse and format; see
//! [`SpdiVariant::deletion_length`].
//!
//! # Examples
//!
//! ```
//! use ferro_hgvs::spdi::SpdiVariant;
//!
//! // Parse an SPDI expression
//! let spdi: SpdiVariant = "NC_000001.11:12345:A:G".parse().unwrap();
//! assert_eq!(spdi.sequence, "NC_000001.11");
//! assert_eq!(spdi.position, 12345);
//! assert_eq!(spdi.deletion, "A");
//! assert_eq!(spdi.insertion, "G");
//!
//! // Format back to string
//! assert_eq!(spdi.to_string(), "NC_000001.11:12345:A:G");
//!
//! // The deletion may be written as a length instead of bases
//! let del: SpdiVariant = "NC_000001.11:100:2:".parse().unwrap();
//! assert_eq!(del.deletion_length, Some(2));
//! assert_eq!(del.deleted_len(), 2);
//! assert!(del.is_deletion());
//! assert_eq!(del.to_string(), "NC_000001.11:100:2:");
//! ```
//!
//! # References
//!
//! - [NCBI SPDI Service](https://www.ncbi.nlm.nih.gov/variation/notation/)
//! - [SPDI Paper](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7523648/)

pub mod apply;
pub mod convert;
mod parser;

pub use apply::{
    apply_to_reference, canonical_spdi, compare_denoted_sequences, AppliedVariant,
    DenotedSequenceComparison, NotComparable, MAX_APPLY_WINDOW, MAX_SHIFT_TRACT,
};
pub use convert::{
    hgvs_to_spdi, hgvs_to_spdi_simple, spdi_to_hgvs, spdi_to_hgvs_with_ref, ConversionError,
};
#[cfg(feature = "python")]
pub(crate) use parser::check_base_fields;
pub use parser::{parse_spdi, SpdiParseError};

use serde::{Deserialize, Serialize};
use std::fmt;
use std::str::FromStr;

/// A variant in SPDI (Sequence Position Deletion Insertion) format.
///
/// SPDI provides an unambiguous contextual representation of sequence variants
/// using 0-based interbase coordinates.
///
/// # Coordinate System
///
/// SPDI uses 0-based interbase coordinates, meaning:
/// - Position 0 is before the first base
/// - Position 1 is between the first and second bases
/// - For a substitution at position 12345 (1-based), SPDI position is 12344
///
/// # Examples
///
/// | Variant Type | SPDI | Description |
/// |--------------|------|-------------|
/// | Substitution | `NC:12344:A:G` | A→G at position 12345 (1-based) |
/// | Deletion | `NC:99:ATG:` | Delete ATG starting at position 100 |
/// | Insertion | `NC:100::ATG` | Insert ATG after position 100 |
/// | Delins | `NC:99:ATG:TCA` | Replace ATG with TCA |
/// | Deletion (length form) | `NC:99:3:` | Delete 3 bases starting at position 100 |
/// | Delins (length form) | `NC:99:3:TCA` | Replace 3 bases with TCA |
///
/// # Sequence form and length form
///
/// SPDI's third field is either the deleted bases or their count. The count is
/// held in [`Self::deletion_length`]; when it is `Some`, [`Self::deletion`] is
/// empty and the triple says *how many* reference bases it replaces without
/// saying *which*. Code that needs the span reads [`Self::deleted_len`], which
/// answers for both forms. Code that needs the bases must check
/// [`Self::deletion_is_length`] first: the empty `deletion` of a length-form
/// triple does **not** mean "nothing deleted".
///
/// The two forms are distinct values. `NC:99:3:` and `NC:99:ATG:` compare
/// unequal even when the reference reads `ATG` there, because nothing in the
/// triple says so.
///
/// # Equality, hashing and ordering
///
/// `Eq`, `Hash` and `Ord` all compare one canonical key (`cmp_key`, private),
/// so they cannot disagree. For a sequence-form triple that key is exactly
/// `(sequence, position, deletion, insertion)`, the order a derived `Ord`
/// would give. Two spellings that say the same thing share a key:
///
/// - A zero length (`NC:100:0:ATG`) deletes nothing, so it equals the empty
///   sequence-form field (`NC:100::ATG`), hashes the same and sorts with it.
///   `Display` still writes what was parsed, so equal values can print
///   differently, as the leading-zero spelling `NC:100:02:` already does.
/// - A triple with both `deletion` bases and a `deletion_length` (reachable
///   only by assigning the `pub` fields; `Deserialize` and the Python
///   constructor refuse it) is read as the length form, so it equals the same
///   triple with `deletion` empty.
///
/// A non-zero length is the least significant part of the key. The key
/// destructures every field by name, so adding a field is a compile error
/// there rather than a field silently left out of the comparison.
///
/// Marked `#[non_exhaustive]` so a future field is additive rather than
/// breaking. Build it with [`SpdiVariant::new`] rather than a struct literal;
/// the fields stay `pub`, so they remain readable and individually assignable.
/// Mirrors the attribute on [`crate::project::VariantProjection`], the
/// analogous all-`pub`-field output type #1033 marked.
///
/// `Ord` is lexicographic over `(sequence, position, deletion, insertion)`,
/// the order [`crate::equivalence::SpdiKey`] documents and delegates to; see
/// above for how the length form fits in.
///
/// # Validation
///
/// The constructors do not check the field contents. A digit in `deletion` or
/// `insertion` builds a value whose `Display` does not parse back to it
/// (`deletion: "2"` prints as `…:2:`, which [`parse_spdi`] reads as a
/// two-base length). [`parse_spdi`], `Deserialize` and the Python constructor
/// refuse such values; Rust callers building triples by hand should write a
/// length with [`Self::with_deletion_length`] and keep digits out of both
/// fields.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(try_from = "RawSpdiVariant")]
#[non_exhaustive]
pub struct SpdiVariant {
    /// Reference sequence identifier (e.g., "NC_000001.11").
    pub sequence: String,

    /// 0-based interbase position.
    pub position: u64,

    /// Deleted bases. Empty for a pure insertion **and** for the length form,
    /// which writes the count in [`Self::deletion_length`] instead of the
    /// bases, so an empty `deletion` alone does not mean "nothing deleted".
    /// Read [`Self::deleted_len`] for the span and check
    /// [`Self::deletion_is_length`] before reading the bases.
    pub deletion: String,

    /// Inserted sequence (empty string for pure deletions).
    pub insertion: String,

    /// The deletion written as a length (`NC_000001.11:100:2:`) rather than
    /// as bases. `None` for the sequence form, which is every triple built by
    /// [`Self::new`] and every triple a reference-backed conversion emits.
    ///
    /// When `Some`, [`Self::deletion`] is empty, [`Display`](fmt::Display)
    /// writes the number in the third field, and [`Self::deleted_len`]
    /// returns it. Build such a triple with [`Self::with_deletion_length`],
    /// which keeps `deletion` empty. `Deserialize` refuses a value that sets
    /// both. One built by assigning the `pub` fields is read as the length
    /// form: `Display`, `deleted_len`, every `is_*` predicate,
    /// [`crate::spdi::spdi_to_hgvs`] and `Eq`/`Hash`/`Ord` all take the length
    /// and ignore the bases. Skipped in serialization when `None`, so
    /// sequence-form JSON is unchanged.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub deletion_length: Option<u64>,
}

impl SpdiVariant {
    /// Create a new SPDI variant in the sequence form.
    ///
    /// The fields are not validated: keep ASCII digits out of `deletion` and
    /// `insertion`, or the value's `Display` will not parse back to it (see
    /// the type's *Validation* section). Write a deleted length with
    /// [`Self::with_deletion_length`].
    ///
    /// # Arguments
    ///
    /// * `sequence` - Reference sequence identifier
    /// * `position` - 0-based interbase position
    /// * `deletion` - Deleted sequence (can be empty)
    /// * `insertion` - Inserted sequence (can be empty)
    ///
    /// # Examples
    ///
    /// ```
    /// use ferro_hgvs::spdi::SpdiVariant;
    ///
    /// let snv = SpdiVariant::new("NC_000001.11", 12344, "A", "G");
    /// let del = SpdiVariant::new("NC_000001.11", 99, "ATG", "");
    /// let ins = SpdiVariant::new("NC_000001.11", 100, "", "ATG");
    /// ```
    pub fn new(
        sequence: impl Into<String>,
        position: u64,
        deletion: impl Into<String>,
        insertion: impl Into<String>,
    ) -> Self {
        Self {
            sequence: sequence.into(),
            position,
            deletion: deletion.into(),
            insertion: insertion.into(),
            deletion_length: None,
        }
    }

    /// The canonical key `Eq`, `Hash` and `Ord` compare: see the type docs.
    ///
    /// Destructures every field by name, with no `..`, so a new field is a
    /// compile error here instead of a field the comparison silently skips.
    fn cmp_key(&self) -> (&str, u64, &str, &str, Option<u64>) {
        let Self {
            sequence,
            position,
            deletion,
            insertion,
            deletion_length,
        } = self;
        let (deletion, length) = match *deletion_length {
            // A zero length deletes nothing: the empty sequence-form field.
            Some(0) => ("", None),
            // The length governs; any bases assigned beside it are ignored.
            Some(n) => ("", Some(n)),
            None => (deletion.as_str(), None),
        };
        (sequence, *position, deletion, insertion, length)
    }

    /// Create a variant whose deletion is written as a length rather than as
    /// bases: the SPDI form `sequence:position:length:insertion`.
    ///
    /// A length of `0` with a non-empty `insertion` is a pure insertion, equal
    /// to the sequence-form insertion with an empty `deletion`. `insertion` is
    /// not validated; a digit in it does not parse back (see the type's
    /// *Validation* section).
    ///
    /// # Examples
    ///
    /// ```
    /// use ferro_hgvs::spdi::SpdiVariant;
    ///
    /// let del = SpdiVariant::with_deletion_length("NC_000001.11", 100, 2, "");
    /// assert_eq!(del.to_string(), "NC_000001.11:100:2:");
    /// assert!(del.is_deletion());
    ///
    /// let delins = SpdiVariant::with_deletion_length("NC_000001.11", 100, 2, "TTC");
    /// assert_eq!(delins.to_string(), "NC_000001.11:100:2:TTC");
    /// assert!(delins.is_delins());
    /// ```
    pub fn with_deletion_length(
        sequence: impl Into<String>,
        position: u64,
        deletion_length: u64,
        insertion: impl Into<String>,
    ) -> Self {
        Self {
            sequence: sequence.into(),
            position,
            deletion: String::new(),
            insertion: insertion.into(),
            deletion_length: Some(deletion_length),
        }
    }

    /// True when the deletion is written as a length
    /// ([`Self::deletion_length`] is `Some`), so the deleted bases are not
    /// carried by the triple.
    pub fn deletion_is_length(&self) -> bool {
        self.deletion_length.is_some()
    }

    /// The number of reference bases this variant replaces, whichever form the
    /// deletion is written in.
    pub fn deleted_len(&self) -> u64 {
        self.deletion_length.unwrap_or(self.deletion.len() as u64)
    }

    /// Create a substitution variant.
    ///
    /// # Arguments
    ///
    /// * `sequence` - Reference sequence identifier
    /// * `position` - 0-based position
    /// * `reference` - Reference base(s)
    /// * `alternate` - Alternate base(s)
    pub fn substitution(
        sequence: impl Into<String>,
        position: u64,
        reference: impl Into<String>,
        alternate: impl Into<String>,
    ) -> Self {
        Self::new(sequence, position, reference, alternate)
    }

    /// Create a deletion variant.
    ///
    /// # Arguments
    ///
    /// * `sequence` - Reference sequence identifier
    /// * `position` - 0-based position
    /// * `deleted` - Deleted sequence
    pub fn deletion(
        sequence: impl Into<String>,
        position: u64,
        deleted: impl Into<String>,
    ) -> Self {
        Self::new(sequence, position, deleted, "")
    }

    /// Create an insertion variant.
    ///
    /// # Arguments
    ///
    /// * `sequence` - Reference sequence identifier
    /// * `position` - 0-based position (insertion point)
    /// * `inserted` - Inserted sequence
    pub fn insertion(
        sequence: impl Into<String>,
        position: u64,
        inserted: impl Into<String>,
    ) -> Self {
        Self::new(sequence, position, "", inserted)
    }

    /// Create a deletion-insertion (delins) variant.
    ///
    /// # Arguments
    ///
    /// * `sequence` - Reference sequence identifier
    /// * `position` - 0-based position
    /// * `deleted` - Deleted sequence
    /// * `inserted` - Inserted sequence
    pub fn delins(
        sequence: impl Into<String>,
        position: u64,
        deleted: impl Into<String>,
        inserted: impl Into<String>,
    ) -> Self {
        Self::new(sequence, position, deleted, inserted)
    }

    /// Returns true if this is a substitution (SNV or MNV).
    ///
    /// Always false for the length form: a substitution names the reference
    /// bases it replaces, and a length-form triple does not carry them.
    pub fn is_substitution(&self) -> bool {
        !self.deletion_is_length()
            && !self.deletion.is_empty()
            && !self.insertion.is_empty()
            && self.deletion.len() == self.insertion.len()
    }

    /// Returns true if this is a pure deletion.
    pub fn is_deletion(&self) -> bool {
        self.deleted_len() > 0 && self.insertion.is_empty()
    }

    /// Returns true if this is a pure insertion.
    pub fn is_insertion(&self) -> bool {
        self.deleted_len() == 0 && !self.insertion.is_empty()
    }

    /// Returns true if this is a deletion-insertion (delins).
    ///
    /// For the length form this is any triple that both deletes and inserts:
    /// without the deleted bases there is no telling a same-length replacement
    /// from a substitution, so it is reported as the more general shape.
    pub fn is_delins(&self) -> bool {
        if self.deletion_is_length() {
            return self.deleted_len() > 0 && !self.insertion.is_empty();
        }
        !self.deletion.is_empty()
            && !self.insertion.is_empty()
            && self.deletion.len() != self.insertion.len()
    }

    /// Returns true if this represents an identity (no change).
    ///
    /// For the length form only the zero-width `sequence:position:0:` is an
    /// identity; any other length-form triple cannot be shown to restore the
    /// bases it deletes.
    pub fn is_identity(&self) -> bool {
        if self.deletion_is_length() {
            return self.deleted_len() == 0 && self.insertion.is_empty();
        }
        self.deletion == self.insertion
    }

    /// Returns the variant type as a string.
    pub fn variant_type(&self) -> &'static str {
        if self.is_identity() {
            "identity"
        } else if self.is_substitution() {
            "substitution"
        } else if self.is_deletion() {
            "deletion"
        } else if self.is_insertion() {
            "insertion"
        } else {
            "delins"
        }
    }

    /// Convert 0-based SPDI position to 1-based HGVS position.
    ///
    /// For a single nucleotide at SPDI position N, the 1-based position is N+1.
    ///
    /// # Panics
    ///
    /// When `position` is `u64::MAX`, whose 1-based position does not fit in a
    /// `u64`. [`parse_spdi`] accepts that position; it used to wrap silently to
    /// `0` in release builds.
    pub fn to_one_based_position(&self) -> u64 {
        self.position
            .checked_add(1)
            .expect("SPDI position u64::MAX has no 1-based position in a u64")
    }

    /// Create from 1-based position (convenience for HGVS conversion).
    ///
    /// Converts 1-based HGVS position to 0-based SPDI position internally.
    pub fn with_one_based_position(
        sequence: impl Into<String>,
        one_based_pos: u64,
        deletion: impl Into<String>,
        insertion: impl Into<String>,
    ) -> Self {
        // Convert 1-based HGVS position to 0-based SPDI position
        Self::new(
            sequence,
            one_based_pos.saturating_sub(1), // 1-based → 0-based
            deletion,
            insertion,
        )
    }
}

impl PartialEq for SpdiVariant {
    fn eq(&self, other: &Self) -> bool {
        self.cmp_key() == other.cmp_key()
    }
}

impl Eq for SpdiVariant {}

impl std::hash::Hash for SpdiVariant {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.cmp_key().hash(state);
    }
}

impl PartialOrd for SpdiVariant {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SpdiVariant {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.cmp_key().cmp(&other.cmp_key())
    }
}

/// The wire shape `Deserialize` reads before [`SpdiVariant`]'s `TryFrom`
/// checks it. Serialization uses [`SpdiVariant`]'s own derive, so JSON is
/// unchanged.
#[derive(Deserialize)]
struct RawSpdiVariant {
    sequence: String,
    position: u64,
    deletion: String,
    insertion: String,
    #[serde(default)]
    deletion_length: Option<u64>,
}

impl TryFrom<RawSpdiVariant> for SpdiVariant {
    type Error = String;

    /// Refuses what [`parse_spdi`] would refuse, and the both-forms value the
    /// Python constructor refuses, so a deserialized triple's `Display` always
    /// parses back to it.
    fn try_from(raw: RawSpdiVariant) -> Result<Self, Self::Error> {
        let RawSpdiVariant {
            sequence,
            position,
            deletion,
            insertion,
            deletion_length,
        } = raw;
        parser::check_base_fields(&deletion, &insertion).map_err(|e| e.to_string())?;
        match deletion_length {
            Some(_) if !deletion.is_empty() => Err(format!(
                "SPDI triple sets both the deleted bases `{deletion}` and `deletion_length`; \
                 the deletion is one or the other"
            )),
            Some(length) => Ok(Self::with_deletion_length(
                sequence, position, length, insertion,
            )),
            None => Ok(Self::new(sequence, position, deletion, insertion)),
        }
    }
}

impl fmt::Display for SpdiVariant {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}:", self.sequence, self.position)?;
        match self.deletion_length {
            Some(length) => write!(f, "{length}")?,
            None => f.write_str(&self.deletion)?,
        }
        write!(f, ":{}", self.insertion)
    }
}

impl FromStr for SpdiVariant {
    type Err = SpdiParseError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        parse_spdi(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_spdi_new() {
        let spdi = SpdiVariant::new("NC_000001.11", 12344, "A", "G");
        assert_eq!(spdi.sequence, "NC_000001.11");
        assert_eq!(spdi.position, 12344);
        assert_eq!(spdi.deletion, "A");
        assert_eq!(spdi.insertion, "G");
    }

    #[test]
    fn test_spdi_substitution() {
        let spdi = SpdiVariant::substitution("NC_000001.11", 12344, "A", "G");
        assert!(spdi.is_substitution());
        assert!(!spdi.is_deletion());
        assert!(!spdi.is_insertion());
        assert!(!spdi.is_delins());
        assert_eq!(spdi.variant_type(), "substitution");
    }

    #[test]
    fn test_spdi_deletion() {
        let spdi = SpdiVariant::deletion("NC_000001.11", 99, "ATG");
        assert!(spdi.is_deletion());
        assert!(!spdi.is_substitution());
        assert!(!spdi.is_insertion());
        assert_eq!(spdi.variant_type(), "deletion");
    }

    #[test]
    fn test_spdi_insertion() {
        let spdi = SpdiVariant::insertion("NC_000001.11", 100, "ATG");
        assert!(spdi.is_insertion());
        assert!(!spdi.is_substitution());
        assert!(!spdi.is_deletion());
        assert_eq!(spdi.variant_type(), "insertion");
    }

    #[test]
    fn test_spdi_delins() {
        let spdi = SpdiVariant::delins("NC_000001.11", 99, "ATG", "TTCC");
        assert!(spdi.is_delins());
        assert!(!spdi.is_substitution());
        assert_eq!(spdi.variant_type(), "delins");
    }

    #[test]
    fn test_spdi_identity() {
        let spdi = SpdiVariant::new("NC_000001.11", 100, "A", "A");
        assert!(spdi.is_identity());
        assert_eq!(spdi.variant_type(), "identity");
    }

    #[test]
    fn test_spdi_display() {
        let spdi = SpdiVariant::new("NC_000001.11", 12344, "A", "G");
        assert_eq!(spdi.to_string(), "NC_000001.11:12344:A:G");
    }

    #[test]
    fn test_spdi_display_deletion() {
        let spdi = SpdiVariant::deletion("NC_000001.11", 99, "ATG");
        assert_eq!(spdi.to_string(), "NC_000001.11:99:ATG:");
    }

    #[test]
    fn test_spdi_display_insertion() {
        let spdi = SpdiVariant::insertion("NC_000001.11", 100, "ATG");
        assert_eq!(spdi.to_string(), "NC_000001.11:100::ATG");
    }

    #[test]
    fn test_spdi_from_str() {
        let spdi: SpdiVariant = "NC_000001.11:12344:A:G".parse().unwrap();
        assert_eq!(spdi.sequence, "NC_000001.11");
        assert_eq!(spdi.position, 12344);
        assert_eq!(spdi.deletion, "A");
        assert_eq!(spdi.insertion, "G");
    }

    #[test]
    fn test_spdi_to_one_based() {
        let spdi = SpdiVariant::new("NC_000001.11", 12344, "A", "G");
        assert_eq!(spdi.to_one_based_position(), 12345);
    }

    #[test]
    fn test_spdi_with_one_based() {
        let spdi = SpdiVariant::with_one_based_position("NC_000001.11", 12345, "A", "G");
        assert_eq!(spdi.position, 12344);
    }

    #[test]
    fn test_spdi_serialize() {
        let spdi = SpdiVariant::new("NC_000001.11", 12344, "A", "G");
        let json = serde_json::to_string(&spdi).unwrap();
        assert!(json.contains("NC_000001.11"));
        assert!(json.contains("12344"));
    }

    #[test]
    fn test_spdi_deserialize() {
        let json = r#"{"sequence":"NC_000001.11","position":12344,"deletion":"A","insertion":"G"}"#;
        let spdi: SpdiVariant = serde_json::from_str(json).unwrap();
        assert_eq!(spdi.sequence, "NC_000001.11");
        assert_eq!(spdi.position, 12344);
    }

    #[test]
    fn test_spdi_hash() {
        use std::collections::HashSet;
        let mut set = HashSet::new();
        set.insert(SpdiVariant::new("NC_000001.11", 12344, "A", "G"));
        assert!(set.contains(&SpdiVariant::new("NC_000001.11", 12344, "A", "G")));
    }

    // Length form (#2307)

    #[test]
    fn test_spdi_length_form_constructor_and_display() {
        let del = SpdiVariant::with_deletion_length("NC_000001.11", 100, 2, "");
        assert_eq!(del.deletion, "");
        assert_eq!(del.deletion_length, Some(2));
        assert!(del.deletion_is_length());
        assert_eq!(del.deleted_len(), 2);
        assert_eq!(del.to_string(), "NC_000001.11:100:2:");
        assert_eq!(del.variant_type(), "deletion");

        let seq = SpdiVariant::deletion("NC_000001.11", 100, "AT");
        assert!(!seq.deletion_is_length());
        assert_eq!(seq.deleted_len(), 2);
    }

    /// The empty `deletion` of a length-form triple must not read as "nothing
    /// deleted" through any predicate.
    #[test]
    fn test_spdi_length_form_predicates() {
        let cases = [
            (2, "", "deletion"),
            (2, "TTC", "delins"),
            (1, "T", "delins"),
            (0, "ATG", "insertion"),
            (0, "", "identity"),
        ];
        for (length, insertion, expected) in cases {
            let spdi = SpdiVariant::with_deletion_length("NC_000001.11", 100, length, insertion);
            assert_eq!(spdi.variant_type(), expected, "{spdi}");
            assert!(!spdi.is_substitution(), "{spdi}");
        }
    }

    /// The two forms are distinct values: a non-zero length never equals the
    /// bases it might stand for, since nothing in the triple says which.
    #[test]
    fn test_spdi_length_form_is_not_equal_to_sequence_form() {
        let length = SpdiVariant::with_deletion_length("NC_000001.11", 100, 2, "");
        let bases = SpdiVariant::deletion("NC_000001.11", 100, "AT");
        assert_ne!(length, bases);
        assert_ne!(length.cmp(&bases), std::cmp::Ordering::Equal);
    }

    /// Sequence-form JSON is unchanged (no `deletion_length` key), JSON written
    /// before the field existed still deserializes, and the length form
    /// round-trips.
    #[test]
    fn test_spdi_length_form_serde() {
        let seq = SpdiVariant::new("NC_000001.11", 12344, "A", "G");
        let json = serde_json::to_string(&seq).unwrap();
        assert!(!json.contains("deletion_length"), "{json}");

        let old = r#"{"sequence":"NC_000001.11","position":12344,"deletion":"A","insertion":"G"}"#;
        assert_eq!(serde_json::from_str::<SpdiVariant>(old).unwrap(), seq);

        let length = SpdiVariant::with_deletion_length("NC_000001.11", 100, 2, "T");
        let json = serde_json::to_string(&length).unwrap();
        assert!(json.contains(r#""deletion_length":2"#), "{json}");
        assert_eq!(serde_json::from_str::<SpdiVariant>(&json).unwrap(), length);
    }

    /// A value carrying both forms (only reachable through the `pub` fields)
    /// is read as the length form, as the field docs state — equality, hashing
    /// and ordering included.
    #[test]
    fn test_spdi_length_governs_when_both_forms_are_set() {
        use std::collections::HashSet;
        let mut spdi = SpdiVariant::with_deletion_length("NC_000001.11", 100, 3, "");
        spdi.deletion = "AT".to_string();
        assert_eq!(spdi.to_string(), "NC_000001.11:100:3:");
        assert_eq!(spdi.deleted_len(), 3);
        assert!(spdi.is_deletion());
        assert_eq!(
            crate::spdi::spdi_to_hgvs(&spdi).unwrap().to_string(),
            "NC_000001.11:g.101_103del"
        );
        let twin = SpdiVariant::with_deletion_length("NC_000001.11", 100, 3, "");
        assert_eq!(spdi, twin);
        assert_eq!(spdi.cmp(&twin), std::cmp::Ordering::Equal);
        assert_eq!(HashSet::from([spdi, twin]).len(), 1);
    }

    /// `Deserialize` refuses the both-forms value, as the Python constructor
    /// does, and any digit `parse_spdi` would refuse.
    #[test]
    fn test_spdi_deserialize_refuses_what_does_not_round_trip() {
        for json in [
            r#"{"sequence":"NC_000001.11","position":100,"deletion":"AT","insertion":"","deletion_length":3}"#,
            r#"{"sequence":"NC_000001.11","position":100,"deletion":"2","insertion":""}"#,
            r#"{"sequence":"NC_000001.11","position":100,"deletion":"A2","insertion":""}"#,
            r#"{"sequence":"NC_000001.11","position":100,"deletion":"","insertion":"2"}"#,
        ] {
            assert!(
                serde_json::from_str::<SpdiVariant>(json).is_err(),
                "{json} must not deserialize"
            );
        }
    }

    /// A zero length deletes nothing, so it is the same value as the empty
    /// sequence-form field: equal, same hash, same place in the order. Display
    /// still writes what was parsed.
    #[test]
    fn test_spdi_zero_length_equals_the_empty_sequence_form() {
        use std::collections::HashSet;
        for insertion in ["ATG", ""] {
            let zero = SpdiVariant::with_deletion_length("NC_000001.11", 100, 0, insertion);
            let empty = SpdiVariant::new("NC_000001.11", 100, "", insertion);
            assert_eq!(zero, empty);
            assert_eq!(zero.cmp(&empty), std::cmp::Ordering::Equal);
            assert_eq!(HashSet::from([zero.clone(), empty.clone()]).len(), 1);
            assert_eq!(zero.variant_type(), empty.variant_type());
            assert_ne!(zero.to_string(), empty.to_string());
        }
        // Also through a pub-field assignment, which bypasses every constructor.
        let mut assigned = SpdiVariant::new("NC_000001.11", 100, "", "ATG");
        assigned.deletion_length = Some(0);
        assert_eq!(assigned, SpdiVariant::new("NC_000001.11", 100, "", "ATG"));
    }

    /// Sequence-form ordering is `(sequence, position, deletion, insertion)`,
    /// and a non-zero length is the least significant part of the key: it
    /// never outranks the position.
    #[test]
    fn test_spdi_ordering_places_the_length_last() {
        let at = |position| SpdiVariant::deletion("NC_000001.11", position, "AT");
        let length = SpdiVariant::with_deletion_length("NC_000001.11", 10, 2, "");
        assert!(at(9) < length, "position dominates the length");
        assert!(length < at(11), "position dominates the length");
        // At one position the length form's empty `deletion` sorts first, and
        // two lengths order by the length.
        assert!(length < at(10));
        assert!(length < SpdiVariant::with_deletion_length("NC_000001.11", 10, 3, ""));
        // Sequence form: the documented field order, each dominating the next.
        let ascending = [
            SpdiVariant::new("NC_A.1", 10, "AC", "GG"),
            SpdiVariant::new("NC_A.1", 10, "AC", "GT"),
            SpdiVariant::new("NC_A.1", 10, "AT", "GG"),
            SpdiVariant::new("NC_A.1", 11, "AC", "GG"),
            SpdiVariant::new("NC_B.1", 10, "AC", "GG"),
        ];
        for pair in ascending.windows(2) {
            assert!(pair[0] < pair[1], "{} < {}", pair[0], pair[1]);
        }
    }

    #[test]
    #[should_panic(expected = "u64::MAX")]
    fn test_spdi_to_one_based_position_overflow_panics_rather_than_wrapping() {
        let spdi = SpdiVariant::new("NC_000001.11", u64::MAX, "A", "G");
        let _ = spdi.to_one_based_position();
    }
}
