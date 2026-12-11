//! Shared `Accession` parsing for transcript and protein identifiers.

use crate::hgvs::accession_identity::{ensembl_par_y_base_version, par_y_version_is_padded};
use crate::hgvs::parser::accession::parse_accession as parse_hgvs_accession;
use crate::hgvs::variant::Accession;

/// Parse an HGVS-style accession string like "NM_000088.3" or "ENSP00000256509.1".
///
/// Accepts:
/// - "PREFIX_NUMBER.VERSION" (e.g. `NM_000088.3` → prefix `NM`, number `000088`, version `Some(3)`)
/// - "PREFIX_NUMBER" (no version)
/// - Ensembl-style "PREFIXNUMBER.VERSION" or "PREFIXNUMBER" with no underscore
///   (e.g. `ENSP00000256509.1` → prefix `ENSP`, number `00000256509`, version `Some(1)`,
///   `ensembl_style = true` so `Display` does not synthesize an underscore).
///   Recognized Ensembl PAR-Y IDs retain their tag and numeric version via the grammar.
/// - Anything else: pass through as the prefix with empty number.
pub(crate) fn parse_accession(s: &str) -> Accession {
    if ensembl_par_y_base_version(s).is_some() {
        // The separator lets the grammar consume the entire identifier, not an
        // Ensembl-looking prefix of an opaque ID. Keep the permissive fallback
        // below for all other identifiers.
        let probe = format!("{s}:");
        if let Ok((rest, accession)) = parse_hgvs_accession(&probe) {
            if rest == ":" && accession.full() == s {
                return accession;
            }
        }
    }
    if let Some((prefix_num, version)) = s.rsplit_once('.') {
        if let Ok(v) = version.parse::<u32>() {
            if let Some((prefix, number)) = prefix_num.split_once('_') {
                return Accession::new(prefix, number, Some(v));
            }
            if let Some((prefix, number)) = split_alpha_digits(prefix_num) {
                return Accession::with_style(prefix, number, Some(v), true);
            }
            // No underscore and no alpha→digit split: treat the entire
            // prefix_num as a no-underscore prefix so Display emits
            // `<prefix_num>.<v>` without synthesizing a trailing underscore.
            return Accession::with_style(prefix_num, "", Some(v), true);
        }
    }
    if let Some((prefix, number)) = s.split_once('_') {
        return Accession::new(prefix, number, None);
    }
    if let Some((prefix, number)) = split_alpha_digits(s) {
        return Accession::with_style(prefix, number, None, true);
    }
    // Same rationale as above: no underscore and no alpha→digit split, so
    // use `ensembl_style = true` to avoid a `<s>_` Display rendering.
    Accession::with_style(s, "", None, true)
}

/// Identify this decline family when carried by `UnsupportedProjection`.
pub(super) const PAR_Y_IDENTITY_DECLINE_PREFIX: &str = "cannot project raw PAR-Y reference ";

/// Explain a recognized raw PAR-Y metadata key that HGVS would rename.
/// The permissive constructor stays lossless; projection callers must refuse
/// such loaded keys rather than let its opaque fallback escape as an HGVS ID.
pub(crate) fn par_y_identity_decline(id: &str) -> Option<String> {
    if !par_y_version_is_padded(id) {
        return None;
    }
    let probe = format!("{id}:");
    let (rest, accession) = parse_hgvs_accession(&probe).ok()?;
    if rest != ":" {
        return None;
    }
    let canonical = accession.full();
    (canonical != id).then(|| {
        format!(
            "{PAR_Y_IDENTITY_DECLINE_PREFIX}{id}: HGVS renders it as {canonical}; \
         distinct loaded reference keys cannot be silently renamed"
        )
    })
}

/// Split an accession at the first ASCII digit, returning `(alpha_prefix,
/// digits_and_rest)`. Returns `None` if the input does not start with an
/// alphabetic character followed by at least one digit.
///
/// This is the no-underscore (Ensembl-style) split path; it avoids the
/// `format!("{}_{}", prefix, number)` rendering that `Accession::full` uses
/// when `ensembl_style = false`.
fn split_alpha_digits(s: &str) -> Option<(&str, &str)> {
    let digit_start = s.find(|c: char| c.is_ascii_digit())?;
    if digit_start == 0 {
        return None;
    }
    let prefix = &s[..digit_start];
    if !prefix.chars().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    Some((prefix, &s[digit_start..]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn issue_2352_par_y_constructor_preserves_typed_identity() {
        for (id, prefix, version) in [
            ("ENST00000000001.1_PAR_Y", "ENST", Some(1)),
            ("ENST00000000001_PAR_Y", "ENST", None),
            ("ENSP00000000001.10_PAR_Y", "ENSP", Some(10)),
        ] {
            let accession = parse_accession(id);
            assert_eq!(accession.prefix.as_ref(), prefix);
            assert_eq!(accession.number.as_str(), "00000000001_PAR_Y");
            assert_eq!(accession.version, version);
            assert!(accession.ensembl_style);
            assert_eq!(accession.full(), id);
        }
    }

    #[test]
    fn issue_2352_par_y_constructor_preserves_ordinary_and_opaque_fallbacks() {
        for (id, prefix, number, version, style) in [
            ("NM_000088.3", "NM", "000088", Some(3), false),
            ("ENST00000000001.1", "ENST", "00000000001", Some(1), true),
            ("custom.id.2", "custom.id", "", Some(2), true),
            ("tx1.1_PAR_Y", "tx1.1", "PAR_Y", None, false),
            (
                "ENST00000000001.1_PAR_X",
                "ENST00000000001.1",
                "PAR_X",
                None,
                false,
            ),
            ("LRG_1t1", "LRG", "1t1", None, false),
        ] {
            let accession = parse_accession(id);
            assert_eq!(accession.prefix.as_ref(), prefix);
            assert_eq!(accession.number.as_str(), number);
            assert_eq!(accession.version, version);
            assert_eq!(accession.ensembl_style, style);
            assert_eq!(accession.full(), id);
        }
    }

    #[test]
    fn issue_2352_par_y_phase3_padded_constructor_fallback_is_lossless() {
        for (raw, prefix) in [
            ("ENST00000000001.02_PAR_Y", "ENST00000000001.02"),
            ("ENSP00000000001.02_PAR_Y", "ENSP00000000001.02"),
        ] {
            let accession = parse_accession(raw);
            assert_eq!(accession.full(), raw);
            assert_eq!(accession.prefix.as_ref(), prefix);
            assert_eq!(accession.number.as_str(), "PAR_Y");
            assert_eq!(accession.version, None);
            assert!(!accession.ensembl_style);
            assert!(!accession.is_transcript_reference());
        }
    }

    #[test]
    fn parse_nm_with_version() {
        let acc = parse_accession("NM_000088.3");
        assert_eq!(acc.to_string(), "NM_000088.3");
    }

    #[test]
    fn parse_np_with_version() {
        let acc = parse_accession("NP_000079.2");
        assert_eq!(acc.to_string(), "NP_000079.2");
    }

    #[test]
    fn parse_without_version() {
        let acc = parse_accession("NM_000088");
        assert_eq!(acc.to_string(), "NM_000088");
    }

    #[test]
    fn split_alpha_digits_requires_ascii_alpha_prefix() {
        // Strictly alphabetic prefix is accepted (Ensembl-style path).
        assert_eq!(
            split_alpha_digits("ENSP00000256509"),
            Some(("ENSP", "00000256509"))
        );
        // Non-alphabetic characters before the first digit are rejected so we
        // do not misclassify arbitrary IDs as Ensembl-style.
        assert_eq!(split_alpha_digits("A B1"), None);
        assert_eq!(split_alpha_digits("A-B1"), None);
        // A digit at position 0 is already rejected.
        assert_eq!(split_alpha_digits("1ABC"), None);
    }
}
