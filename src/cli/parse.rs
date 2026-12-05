//! Parsing utilities for CLI operations

use crate::reference::transcript::GenomeBuild;

// The VCF line parsers live in `crate::vcf`, beside `VcfRecord`; these paths
// are kept so existing `ferro_hgvs::cli::parse::*` imports still resolve.
pub use crate::vcf::{
    parse_vcf_line, parse_vcf_line_extended, parse_vcf_line_extended_with_build,
    parse_vcf_line_with_build,
};

/// Parse a genome build string into a GenomeBuild enum
///
/// Accepts various common aliases:
/// - GRCh37, grch37, hg19, HG19 -> GRCh37
/// - GRCh38, grch38, hg38, HG38 -> GRCh38
/// - Other values default to GRCh38
///
/// # Examples
///
/// ```
/// use ferro_hgvs::cli::parse_genome_build;
/// use ferro_hgvs::reference::transcript::GenomeBuild;
///
/// assert!(matches!(parse_genome_build("GRCh38"), GenomeBuild::GRCh38));
/// assert!(matches!(parse_genome_build("hg19"), GenomeBuild::GRCh37));
/// assert!(matches!(parse_genome_build("unknown"), GenomeBuild::GRCh38));
/// ```
pub fn parse_genome_build(build: &str) -> GenomeBuild {
    match build.to_uppercase().as_str() {
        "GRCH37" | "HG19" => GenomeBuild::GRCh37,
        "GRCH38" | "HG38" => GenomeBuild::GRCh38,
        _ => GenomeBuild::GRCh38,
    }
}

// `parse_shuffle_direction` was removed here with the `ferro normalize
// --direction` flag it existed to serve (`normalization-rules.md` rule 6: there are no user
// options for normalization form). Its fallback arm was `_ => ThreePrime`, so
// an unrecognized value 3'-shifted and reported success — the #1863 footgun,
// and the reason removing the flag had to be a hard clap rejection rather than
// a quietly-ignored argument. Its assertions live on
// `normalize::config`'s `FromStr` tests; the removal itself is pinned by
// `tests/it/five_prime_public_surface_removed.rs`.

#[cfg(test)]
mod tests {
    use super::*;

    // ===== Genome Build Parsing Tests =====

    #[test]
    fn test_parse_genome_build_grch38() {
        assert!(matches!(parse_genome_build("GRCh38"), GenomeBuild::GRCh38));
        assert!(matches!(parse_genome_build("grch38"), GenomeBuild::GRCh38));
        assert!(matches!(parse_genome_build("GRCH38"), GenomeBuild::GRCh38));
    }

    #[test]
    fn test_parse_genome_build_hg38() {
        assert!(matches!(parse_genome_build("hg38"), GenomeBuild::GRCh38));
        assert!(matches!(parse_genome_build("HG38"), GenomeBuild::GRCh38));
    }

    #[test]
    fn test_parse_genome_build_grch37() {
        assert!(matches!(parse_genome_build("GRCh37"), GenomeBuild::GRCh37));
        assert!(matches!(parse_genome_build("grch37"), GenomeBuild::GRCh37));
    }

    #[test]
    fn test_parse_genome_build_hg19() {
        assert!(matches!(parse_genome_build("hg19"), GenomeBuild::GRCh37));
        assert!(matches!(parse_genome_build("HG19"), GenomeBuild::GRCh37));
    }

    #[test]
    fn test_parse_genome_build_default() {
        // Unknown values should default to GRCh38
        assert!(matches!(parse_genome_build("unknown"), GenomeBuild::GRCh38));
        assert!(matches!(parse_genome_build(""), GenomeBuild::GRCh38));
        assert!(matches!(parse_genome_build("hg20"), GenomeBuild::GRCh38));
    }

    // ===== Shuffle Direction Parsing Tests =====
    //
    // The four `test_parse_shuffle_direction_*` tests that stood here moved to
    // `normalize::config`'s test module when `parse_shuffle_direction` was
    // deleted with the `--direction` flag. Three of them are re-pointed at the
    // retained internal `FromStr` impl unchanged; the fourth,
    // `test_parse_shuffle_direction_default`, is the one that changed meaning —
    // it asserted that an unrecognized value resolves to `ThreePrime`, which is
    // exactly the silent-3' behaviour #1863 filed, and it is now
    // `test_parse_direction_unrecognized_is_err`.

    // ===== Re-exported VCF Line Parsers =====

    /// The VCF line parsers moved to `crate::vcf`; every public path they had
    /// under `cli` must still resolve to the same functions.
    #[test]
    fn vcf_line_parsers_keep_their_cli_paths() {
        let line = "chr1\t12345\t.\tA\tG\t30\tPASS";
        let via_cli = crate::cli::parse_vcf_line(line).unwrap();
        let via_parse = crate::cli::parse::parse_vcf_line(line).unwrap();
        assert_eq!(via_cli, via_parse);
        assert_eq!(via_cli, crate::vcf::parse_vcf_line(line).unwrap());

        let built = crate::cli::parse_vcf_line_with_build(line, GenomeBuild::GRCh37).unwrap();
        assert_eq!(
            built,
            crate::cli::parse::parse_vcf_line_with_build(line, GenomeBuild::GRCh37).unwrap()
        );
        assert_eq!(built.genome_build, GenomeBuild::GRCh37);

        let extended = crate::cli::parse::parse_vcf_line_extended(line).unwrap();
        assert_eq!(extended, crate::cli::parse_vcf_line_extended(line).unwrap());
        assert_eq!(extended.filter.as_deref(), Some("PASS"));

        let extended_37 =
            crate::cli::parse::parse_vcf_line_extended_with_build(line, GenomeBuild::GRCh37)
                .unwrap();
        assert_eq!(
            extended_37,
            crate::cli::parse_vcf_line_extended_with_build(line, GenomeBuild::GRCh37).unwrap()
        );
        assert_eq!(extended_37.genome_build, GenomeBuild::GRCh37);
    }
}
