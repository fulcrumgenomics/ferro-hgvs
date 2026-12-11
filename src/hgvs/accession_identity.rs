//! Raw-accession identity helpers for consumers with legacy version policies.

use super::variant::Accession;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use std::fmt;

/// A borrowed fallback identity. Recognized PAR-Y and legacy references remain
/// different categories even when their rendered base strings coincide.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum AccessionIdentity<'a> {
    Legacy(&'a str),
    EnsemblParY(&'a str),
}

impl fmt::Display for AccessionIdentity<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Legacy(base) => f.write_str(base),
            Self::EnsemblParY(stable) => write!(f, "{stable}_PAR_Y"),
        }
    }
}

/// Owned fallback buckets for prepared and persisted indices. Lookups borrow
/// lexical parts; only storing a new index entry materializes its stable key.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub(crate) struct AccessionFallbackIndex {
    legacy: FxHashMap<String, String>,
    par_y: FxHashMap<String, String>,
}

impl AccessionFallbackIndex {
    /// Resolve a raw query within its own identity category.
    pub(crate) fn get(&self, id: &str) -> Option<&String> {
        match accession_base(id) {
            AccessionIdentity::Legacy(base) => self.legacy.get(base),
            AccessionIdentity::EnsemblParY(stable) => self.par_y.get(stable),
        }
    }

    /// Store the winner for a raw accession's category and stable key.
    pub(crate) fn insert(&mut self, id: &str, winner: String) {
        let (map, key) = match accession_base(id) {
            AccessionIdentity::Legacy(base) => (&mut self.legacy, base),
            AccessionIdentity::EnsemblParY(stable) => (&mut self.par_y, stable),
        };
        map.insert(key.to_string(), winner);
    }

    pub(crate) fn legacy(&self) -> &FxHashMap<String, String> {
        &self.legacy
    }

    pub(crate) fn par_y(&self) -> &FxHashMap<String, String> {
        &self.par_y
    }

    pub(crate) fn from_maps(
        legacy: FxHashMap<String, String>,
        par_y: FxHashMap<String, String>,
    ) -> Self {
        Self { legacy, par_y }
    }
}

/// Decompose a recognized Ensembl PAR-Y ID without dropping its discriminator.
///
/// Other identifiers return `None`: callers retain their own ordinary/opaque-ID
/// splitting and explicit-version fallback policies. Recognition is lexical,
/// like the parser; Ensembl digit-count validation is a separate concern.
pub(crate) fn ensembl_par_y_base_version(id: &str) -> Option<(AccessionIdentity<'_>, Option<u32>)> {
    let untagged = id.strip_suffix("_PAR_Y")?;
    let (stable, version) = match untagged.split_once('.') {
        Some((stable, version)) => {
            if version.is_empty() || !version.bytes().all(|b| b.is_ascii_digit()) {
                return None;
            }
            (stable, Some(version.parse::<u32>().ok()?))
        }
        None => (untagged, None),
    };
    let digit_start = stable.find(|c: char| c.is_ascii_digit())?;
    if !Accession::is_ensembl_prefix(&stable[..digit_start])
        || !stable[digit_start..].bytes().all(|b| b.is_ascii_digit())
    {
        return None;
    }
    Some((AccessionIdentity::EnsemblParY(stable), version))
}

/// Whether a recognized PAR-Y key has numeric version padding that HGVS drops.
/// Recognition and version bounds are shared with discriminator-aware lookup.
pub(crate) fn par_y_version_is_padded(id: &str) -> bool {
    if !matches!(ensembl_par_y_base_version(id), Some((_, Some(_)))) {
        return false;
    }
    id.strip_suffix("_PAR_Y")
        .and_then(|untagged| untagged.rsplit_once('.'))
        .is_some_and(|(_, version)| version.len() > 1 && version.starts_with('0'))
}

/// Strip a version for consumers whose legacy rule takes text before the first
/// dot, except that a recognized PAR-Y discriminator belongs to stable identity.
pub(crate) fn accession_base(id: &str) -> AccessionIdentity<'_> {
    ensembl_par_y_base_version(id)
        .map(|(base, _)| base)
        .unwrap_or_else(|| AccessionIdentity::Legacy(id.split('.').next().unwrap_or(id)))
}

/// Rank already eligible siblings by numeric version, then their raw spelling.
/// Callers retain their own exact-hit and versioned-miss policies.
pub(crate) fn accession_version_sort_key(id: &str) -> (Option<u32>, &str) {
    let version = match ensembl_par_y_base_version(id) {
        Some((_, version)) => version,
        None => id
            .split('.')
            .nth(1)
            .and_then(|version| version.parse().ok()),
    };
    (version, id)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[rstest::rstest]
    #[case("ENST00000000001.02_PAR_Y", true)]
    #[case("ENSP00000000001.0001_PAR_Y", true)]
    #[case("ENST00000000001.00_PAR_Y", true)]
    #[case("ENST00000000001.0_PAR_Y", false)]
    #[case("ENST00000000001.2_PAR_Y", false)]
    #[case("ENST00000000001_PAR_Y", false)]
    #[case("ENST00000000001_PAR_Y.02", false)]
    #[case("NM_CONTROL.02", false)]
    #[case("ENST00000000001.04294967296_PAR_Y", false)]
    fn issue_2352_par_y_phase8_shared_padding_predicate(#[case] id: &str, #[case] padded: bool) {
        assert_eq!(par_y_version_is_padded(id), padded);
    }

    #[test]
    fn issue_2352_par_y_phase4_category_survives_indexing_even_when_base_text_matches() {
        let recognized = "ENST00000000001.2_PAR_Y";
        let opaque = "ENST00000000001_PAR_Y.100";
        assert_eq!(
            accession_base(recognized).to_string(),
            accession_base(opaque).to_string()
        );
        assert_ne!(accession_base(recognized), accession_base(opaque));
        let mut index = AccessionFallbackIndex::default();
        index.insert(recognized, recognized.to_string());
        index.insert(opaque, opaque.to_string());
        assert_eq!(
            index.get("ENST00000000001_PAR_Y").map(String::as_str),
            Some(recognized)
        );
        assert_eq!(
            index.get("ENST00000000001_PAR_Y.99").map(String::as_str),
            Some(opaque)
        );
    }

    #[test]
    fn issue_2352_par_y_decomposition_keeps_tag_and_numeric_version() {
        for (id, base, version) in [
            (
                "ENST00000000001.10_PAR_Y",
                "ENST00000000001_PAR_Y",
                Some(10),
            ),
            ("ENST00000000001.02_PAR_Y", "ENST00000000001_PAR_Y", Some(2)),
            ("ENST00000000001_PAR_Y", "ENST00000000001_PAR_Y", None),
            ("ENSP00000000001.0_PAR_Y", "ENSP00000000001_PAR_Y", Some(0)),
            (
                "ENSMUST00000000001.1_PAR_Y",
                "ENSMUST00000000001_PAR_Y",
                Some(1),
            ),
        ] {
            let (actual_base, actual_version) = ensembl_par_y_base_version(id).unwrap();
            assert_eq!(actual_base.to_string(), base);
            assert_eq!(actual_version, version);
        }
    }

    #[test]
    fn issue_2352_par_y_decomposition_leaves_ordinary_and_opaque_ids_to_callers() {
        for id in [
            "ENST00000000001.1",
            "NM_000088.3",
            "LRG_1t1",
            "tx1.1_PAR_Y",
            "CUSTOM00000000001.1_PAR_Y",
            "ENST00000000001.1_PAR_X",
            "ENST00000000001_PAR_Y.1",
            "ENST00000000001.1_PAR_Y_extra",
            "ENST00000000001.1_PAR_Y_PAR_Y",
            "ENST00000000001.+1_PAR_Y",
            "ENST00000000001.4294967296_PAR_Y",
            "ENST00000000001.1.2_PAR_Y",
            "ENST00000000001x.1_PAR_Y",
            "ENST_PAR_Y",
            "ENST\u{e9}00000000001.1_PAR_Y",
        ] {
            assert!(ensembl_par_y_base_version(id).is_none(), "{id}");
        }
        for (id, expected) in [
            ("ENST00000000001.1", "ENST00000000001"),
            ("NM_000088.3", "NM_000088"),
            ("custom.id.2", "custom"),
            ("tx1.1_PAR_Y", "tx1"),
            ("LRG_1t1", "LRG_1t1"),
            ("", ""),
        ] {
            assert_eq!(accession_base(id).to_string(), expected);
        }
    }
}
