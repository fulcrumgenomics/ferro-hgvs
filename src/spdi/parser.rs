//! SPDI parser.
//!
//! Parses SPDI format strings into [`SpdiVariant`] instances.

use super::SpdiVariant;
use std::fmt;

/// Error type for SPDI parsing failures.
///
/// Marked `#[non_exhaustive]` so a new parse-failure case is additive rather
/// than breaking for downstream crates matching on it — the same treatment
/// [`crate::FerroError`] and [`crate::error::ErrorCode`] received in #1033.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum SpdiParseError {
    /// Not enough colons in the input (expected exactly 3).
    NotEnoughParts {
        /// Number of parts found.
        found: usize,
    },
    /// Too many colons in the input (expected exactly 3).
    TooManyParts {
        /// Number of parts found.
        found: usize,
    },
    /// Empty sequence identifier.
    EmptySequence,
    /// Invalid position (not a valid unsigned integer).
    InvalidPosition {
        /// The invalid position string.
        value: String,
    },
    /// Position is out of range.
    PositionOutOfRange {
        /// The position value that was too large.
        value: String,
    },
    /// The deletion field is neither a sequence nor a non-negative integer
    /// length: it mixes digits with other characters (`2A`), or is a length
    /// too large for a `u64`.
    InvalidDeletion {
        /// The deletion field as written.
        value: String,
    },
    /// The insertion field contains a digit. Unlike the deletion field, SPDI
    /// has no length form for the insertion: it is always the inserted bases.
    InvalidInsertion {
        /// The insertion field as written.
        value: String,
    },
}

impl fmt::Display for SpdiParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SpdiParseError::NotEnoughParts { found } => {
                write!(
                    f,
                    "invalid SPDI format: expected 4 colon-separated parts, found {}",
                    found
                )
            }
            SpdiParseError::TooManyParts { found } => {
                write!(
                    f,
                    "invalid SPDI format: expected 4 colon-separated parts, found {}",
                    found
                )
            }
            SpdiParseError::EmptySequence => {
                write!(
                    f,
                    "invalid SPDI format: sequence identifier cannot be empty"
                )
            }
            SpdiParseError::InvalidPosition { value } => {
                write!(
                    f,
                    "invalid SPDI format: position '{}' is not a valid number",
                    value
                )
            }
            SpdiParseError::PositionOutOfRange { value } => {
                write!(
                    f,
                    "invalid SPDI format: position '{}' is out of range",
                    value
                )
            }
            SpdiParseError::InvalidDeletion { value } => {
                write!(
                    f,
                    "invalid SPDI format: deletion '{}' is neither a sequence nor a \
                     non-negative integer length",
                    value
                )
            }
            SpdiParseError::InvalidInsertion { value } => {
                write!(
                    f,
                    "invalid SPDI format: insertion '{}' contains a digit; the insertion \
                     field is always a sequence",
                    value
                )
            }
        }
    }
}

impl std::error::Error for SpdiParseError {}

/// Parse an SPDI format string.
///
/// The SPDI format is: `sequence:position:deletion:insertion`
///
/// The deletion field is either the deleted bases or, when it is made up only
/// of ASCII digits, the number of deleted bases (the SPDI paper's primary
/// definition of the field; Holmes et al. 2020, §2.1). The two readings cannot
/// collide, since no nucleotide or IUPAC code is a digit. A field mixing digits
/// with anything else (`2A`) is refused rather than read as a sequence, and so
/// is a digit anywhere in the insertion field, which has no length form.
///
/// # Arguments
///
/// * `input` - The SPDI string to parse
///
/// # Returns
///
/// * `Ok(SpdiVariant)` - Successfully parsed variant
/// * `Err(SpdiParseError)` - Parse error with details
///
/// # Examples
///
/// ```
/// use ferro_hgvs::spdi::parse_spdi;
///
/// // Substitution
/// let spdi = parse_spdi("NC_000001.11:12344:A:G").unwrap();
/// assert_eq!(spdi.sequence, "NC_000001.11");
/// assert_eq!(spdi.position, 12344);
///
/// // Deletion
/// let spdi = parse_spdi("NC_000001.11:99:ATG:").unwrap();
/// assert!(spdi.is_deletion());
///
/// // Insertion
/// let spdi = parse_spdi("NC_000001.11:100::ATG").unwrap();
/// assert!(spdi.is_insertion());
///
/// // Deletion written as a length
/// let spdi = parse_spdi("NC_000001.11:100:2:").unwrap();
/// assert_eq!(spdi.deletion_length, Some(2));
/// assert!(spdi.is_deletion());
/// ```
pub fn parse_spdi(input: &str) -> Result<SpdiVariant, SpdiParseError> {
    let input = input.trim();

    // Split on colons - we expect exactly 4 parts
    // Note: SPDI allows empty deletion/insertion, so we need to handle that
    let parts: Vec<&str> = input.splitn(4, ':').collect();

    if parts.len() < 4 {
        // Check if we have exactly 3 colons by counting
        let colon_count = input.chars().filter(|&c| c == ':').count();
        if colon_count < 3 {
            return Err(SpdiParseError::NotEnoughParts {
                found: colon_count + 1,
            });
        }
    }

    // Now split properly - splitn(4, ':') should give us exactly 4 parts
    // if there are at least 3 colons
    let parts: Vec<&str> = input.splitn(4, ':').collect();

    if parts.len() != 4 {
        return Err(SpdiParseError::NotEnoughParts { found: parts.len() });
    }

    // Check for too many colons in the last part (which would indicate >4 parts)
    // The sequence and position should not contain colons
    // Deletion and insertion might contain colons in theory (though unusual)
    // For now, we'll be strict about the format

    let sequence = parts[0];
    let position_str = parts[1];
    let deletion = parts[2];
    let insertion = parts[3];

    // Validate sequence
    if sequence.is_empty() {
        return Err(SpdiParseError::EmptySequence);
    }

    // Parse position
    let position: u64 = position_str
        .parse()
        .map_err(|_| SpdiParseError::InvalidPosition {
            value: position_str.to_string(),
        })?;

    if has_digit(insertion) {
        return Err(SpdiParseError::InvalidInsertion {
            value: insertion.to_string(),
        });
    }

    // Before #2307 the field was stored verbatim, so `100:2:` read as a
    // deletion of the one "base" `2` and `100:2:TT` converted to a one-base
    // `g.101delinsTT`. An all-digit field is the length form; a field with a
    // digit in it is neither form.
    if !deletion.is_empty() && deletion.bytes().all(|b| b.is_ascii_digit()) {
        let length: u64 = deletion
            .parse()
            .map_err(|_| SpdiParseError::InvalidDeletion {
                value: deletion.to_string(),
            })?;
        return Ok(SpdiVariant::with_deletion_length(
            sequence, position, length, insertion,
        ));
    }
    check_base_fields(deletion, insertion)?;

    Ok(SpdiVariant::new(sequence, position, deletion, insertion))
}

fn has_digit(field: &str) -> bool {
    field.bytes().any(|b| b.is_ascii_digit())
}

/// The check [`parse_spdi`] applies to a sequence-form triple's two base
/// fields: neither may hold an ASCII digit, since an all-digit deletion field
/// reads as a length and any other digit is refused. Shared with
/// `Deserialize` and the Python constructor so a value they build always
/// `Display`s as text that parses back to it.
pub(crate) fn check_base_fields(deletion: &str, insertion: &str) -> Result<(), SpdiParseError> {
    if has_digit(deletion) {
        return Err(SpdiParseError::InvalidDeletion {
            value: deletion.to_string(),
        });
    }
    if has_digit(insertion) {
        return Err(SpdiParseError::InvalidInsertion {
            value: insertion.to_string(),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_substitution() {
        let spdi = parse_spdi("NC_000001.11:12344:A:G").unwrap();
        assert_eq!(spdi.sequence, "NC_000001.11");
        assert_eq!(spdi.position, 12344);
        assert_eq!(spdi.deletion, "A");
        assert_eq!(spdi.insertion, "G");
    }

    #[test]
    fn test_parse_deletion() {
        let spdi = parse_spdi("NC_000001.11:99:ATG:").unwrap();
        assert_eq!(spdi.sequence, "NC_000001.11");
        assert_eq!(spdi.position, 99);
        assert_eq!(spdi.deletion, "ATG");
        assert_eq!(spdi.insertion, "");
    }

    #[test]
    fn test_parse_insertion() {
        let spdi = parse_spdi("NC_000001.11:100::ATG").unwrap();
        assert_eq!(spdi.sequence, "NC_000001.11");
        assert_eq!(spdi.position, 100);
        assert_eq!(spdi.deletion, "");
        assert_eq!(spdi.insertion, "ATG");
    }

    #[test]
    fn test_parse_delins() {
        let spdi = parse_spdi("NC_000001.11:99:ATG:TTCC").unwrap();
        assert_eq!(spdi.deletion, "ATG");
        assert_eq!(spdi.insertion, "TTCC");
    }

    #[test]
    fn test_parse_identity() {
        let spdi = parse_spdi("NC_000001.11:100:A:A").unwrap();
        assert_eq!(spdi.deletion, "A");
        assert_eq!(spdi.insertion, "A");
    }

    #[test]
    fn test_parse_with_whitespace() {
        let spdi = parse_spdi("  NC_000001.11:12344:A:G  ").unwrap();
        assert_eq!(spdi.sequence, "NC_000001.11");
    }

    #[test]
    fn test_parse_empty_both() {
        // Both empty is valid (represents identity at a position)
        let spdi = parse_spdi("NC_000001.11:100::").unwrap();
        assert_eq!(spdi.deletion, "");
        assert_eq!(spdi.insertion, "");
    }

    #[test]
    fn test_parse_ensembl_sequence() {
        let spdi = parse_spdi("ENST00000357654.9:100:A:G").unwrap();
        assert_eq!(spdi.sequence, "ENST00000357654.9");
    }

    #[test]
    fn test_parse_position_zero() {
        let spdi = parse_spdi("NC_000001.11:0:A:G").unwrap();
        assert_eq!(spdi.position, 0);
    }

    #[test]
    fn test_parse_large_position() {
        let spdi = parse_spdi("NC_000001.11:249000000:A:G").unwrap();
        assert_eq!(spdi.position, 249_000_000);
    }

    #[test]
    fn test_parse_long_sequence() {
        let long_del = "A".repeat(100);
        let input = format!("NC_000001.11:100:{}:G", long_del);
        let spdi = parse_spdi(&input).unwrap();
        assert_eq!(spdi.deletion.len(), 100);
    }

    // Error cases

    #[test]
    fn test_parse_not_enough_parts() {
        let result = parse_spdi("NC_000001.11:12344:A");
        assert!(matches!(
            result,
            Err(SpdiParseError::NotEnoughParts { found: 3 })
        ));
    }

    #[test]
    fn test_parse_too_few_colons() {
        let result = parse_spdi("NC_000001.11:12344");
        assert!(matches!(result, Err(SpdiParseError::NotEnoughParts { .. })));
    }

    #[test]
    fn test_parse_empty_sequence() {
        let result = parse_spdi(":12344:A:G");
        assert!(matches!(result, Err(SpdiParseError::EmptySequence)));
    }

    #[test]
    fn test_parse_invalid_position() {
        let result = parse_spdi("NC_000001.11:abc:A:G");
        assert!(matches!(
            result,
            Err(SpdiParseError::InvalidPosition { .. })
        ));
    }

    #[test]
    fn test_parse_negative_position() {
        let result = parse_spdi("NC_000001.11:-1:A:G");
        assert!(matches!(
            result,
            Err(SpdiParseError::InvalidPosition { .. })
        ));
    }

    #[test]
    fn test_parse_float_position() {
        let result = parse_spdi("NC_000001.11:12.5:A:G");
        assert!(matches!(
            result,
            Err(SpdiParseError::InvalidPosition { .. })
        ));
    }

    #[test]
    fn test_parse_empty_string() {
        let result = parse_spdi("");
        assert!(matches!(result, Err(SpdiParseError::NotEnoughParts { .. })));
    }

    #[test]
    fn test_error_display() {
        let err = SpdiParseError::NotEnoughParts { found: 2 };
        assert!(err.to_string().contains("expected 4"));
        assert!(err.to_string().contains("found 2"));

        let err = SpdiParseError::EmptySequence;
        assert!(err.to_string().contains("empty"));

        let err = SpdiParseError::InvalidPosition {
            value: "abc".to_string(),
        };
        assert!(err.to_string().contains("abc"));
    }

    #[test]
    fn test_roundtrip() {
        let input = "NC_000001.11:12344:A:G";
        let spdi = parse_spdi(input).unwrap();
        assert_eq!(spdi.to_string(), input);
    }

    #[test]
    fn test_roundtrip_deletion() {
        let input = "NC_000001.11:99:ATG:";
        let spdi = parse_spdi(input).unwrap();
        assert_eq!(spdi.to_string(), input);
    }

    #[test]
    fn test_roundtrip_insertion() {
        let input = "NC_000001.11:100::ATG";
        let spdi = parse_spdi(input).unwrap();
        assert_eq!(spdi.to_string(), input);
    }

    // Length form (#2307)

    /// The SPDI paper's primary definition of the third field, and NCBI's own
    /// example `Seq1:4:1:`.
    #[test]
    fn test_parse_deletion_length() {
        let spdi = parse_spdi("NC_000001.11:100:2:").unwrap();
        assert_eq!(spdi.position, 100);
        assert_eq!(spdi.deletion_length, Some(2));
        assert_eq!(spdi.deletion, "", "the length form carries no bases");
        assert_eq!(spdi.deleted_len(), 2);
        assert!(spdi.is_deletion());
        assert_eq!(spdi.variant_type(), "deletion");

        let ncbi = parse_spdi("Seq1:4:1:").unwrap();
        assert_eq!(ncbi.deletion_length, Some(1));
        assert!(ncbi.is_deletion());
    }

    #[test]
    fn test_parse_delins_length() {
        let spdi = parse_spdi("NC_000001.11:100:2:TTC").unwrap();
        assert_eq!(spdi.deletion_length, Some(2));
        assert_eq!(spdi.insertion, "TTC");
        assert!(spdi.is_delins());
        // Same length on both sides is still a delins: without the deleted bases
        // it cannot be shown to be a substitution.
        let same = parse_spdi("NC_000001.11:100:1:T").unwrap();
        assert!(same.is_delins());
        assert!(!same.is_substitution());
        assert!(!same.is_identity());
    }

    /// A zero length deletes nothing, so with an insertion it is a pure
    /// insertion and without one a zero-width no-op.
    #[test]
    fn test_parse_zero_length() {
        let ins = parse_spdi("NC_000001.11:100:0:ATG").unwrap();
        assert_eq!(ins.deletion_length, Some(0));
        assert!(ins.is_insertion());
        assert_eq!(ins.variant_type(), "insertion");

        let empty = parse_spdi("NC_000001.11:100:0:").unwrap();
        assert!(empty.is_identity());
    }

    /// A digit cannot be a base, so a field mixing the two is neither form —
    /// before #2307 `2A` was stored as a two-character "sequence".
    #[test]
    fn test_parse_mixed_deletion_field_is_refused() {
        for field in ["2A", "A2", "1A2", "-2", "+2", "2.5"] {
            let input = format!("NC_000001.11:100:{field}:");
            assert_eq!(
                parse_spdi(&input),
                Err(SpdiParseError::InvalidDeletion {
                    value: field.to_string()
                }),
                "`{input}`"
            );
        }
    }

    #[test]
    fn test_parse_overflowing_deletion_length_is_refused() {
        let result = parse_spdi("NC_000001.11:100:99999999999999999999:");
        assert!(matches!(
            result,
            Err(SpdiParseError::InvalidDeletion { .. })
        ));
    }

    /// The insertion field has no length form, so a digit there is an error
    /// rather than a one-character "sequence".
    #[test]
    fn test_parse_numeric_insertion_is_refused() {
        for field in ["2", "A2"] {
            let input = format!("NC_000001.11:100::{field}");
            assert_eq!(
                parse_spdi(&input),
                Err(SpdiParseError::InvalidInsertion {
                    value: field.to_string()
                }),
                "`{input}`"
            );
        }
    }

    #[test]
    fn test_roundtrip_length_form() {
        for input in [
            "NC_000001.11:100:2:",
            "NC_000001.11:100:2:TTC",
            "NC_000001.11:100:0:ATG",
            "NC_000001.11:100:0:",
        ] {
            let spdi = parse_spdi(input).unwrap();
            assert_eq!(spdi.to_string(), input);
            assert_eq!(parse_spdi(&spdi.to_string()).unwrap(), spdi);
        }
    }

    /// Leading zeros are accepted and the length is formatted canonically, so
    /// this one spelling does not round-trip byte-for-byte.
    #[test]
    fn test_leading_zero_length_formats_canonically() {
        let spdi = parse_spdi("NC_000001.11:100:02:").unwrap();
        assert_eq!(spdi.deletion_length, Some(2));
        assert_eq!(spdi.to_string(), "NC_000001.11:100:2:");
    }

    #[test]
    fn test_length_error_display() {
        let err = SpdiParseError::InvalidDeletion {
            value: "2A".to_string(),
        };
        assert!(err.to_string().contains("'2A'"));
        assert!(err.to_string().contains("length"));
    }
}
