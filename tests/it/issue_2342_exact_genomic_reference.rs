//! Exact genomic reads are opt-in, version-preserving, and independent of legacy aliases.

use ferro_hgvs::reference::fasta::{CachedFastaProvider, FastaProvider};
use ferro_hgvs::reference::mock::JsonProvider;
use ferro_hgvs::reference::{MultiFastaProvider, ReferenceProvider, Transcript};
use ferro_hgvs::FerroError;
use std::sync::Arc;

/// Write tiny indexed FASTA records at runtime; no committed reference fixtures.
pub(super) fn indexed_reference(records: &[(&str, &str)]) -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    let mut fasta = String::new();
    let mut index = String::new();
    for (name, sequence) in records {
        fasta.push_str(&format!(">{name}\n"));
        let offset = fasta.len();
        fasta.push_str(sequence);
        fasta.push('\n');
        index.push_str(&format!(
            "{name}\t{}\t{offset}\t{}\t{}\n",
            sequence.len(),
            sequence.len(),
            sequence.len() + 1
        ));
    }
    std::fs::write(dir.path().join("genome.fa"), fasta).unwrap();
    std::fs::write(dir.path().join("genome.fa.fai"), index).unwrap();
    dir
}

#[test]
fn default_exact_lookup_declines_despite_permissive_legacy_methods() {
    struct LegacyProvider;
    impl ReferenceProvider for LegacyProvider {
        fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
            Err(FerroError::ReferenceNotFound { id: id.to_string() })
        }
        fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
            Ok("A".to_string())
        }
        fn get_genomic_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
            Ok("A".to_string())
        }
        fn has_genomic_data(&self) -> bool {
            true
        }
    }
    for (start, end) in [(0, 1), (0, 0)] {
        assert!(
            matches!(LegacyProvider.get_genomic_sequence_exact("NC_000001.10", start, end),
            Err(FerroError::GenomicReferenceNotAvailable { contig, start: s, end: e })
                if contig == "NC_000001.10" && s == start && e == end)
        );
    }
}

#[test]
fn exact_lookup_survives_dyn_arc_and_box_with_errors_intact() {
    struct ExactProvider;
    impl ReferenceProvider for ExactProvider {
        fn get_transcript(&self, _: &str) -> Result<Arc<Transcript>, FerroError> {
            panic!("exact genomic lookup must not use transcript lookup")
        }
        fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, FerroError> {
            panic!("exact genomic lookup must not fall back to generic lookup")
        }
        fn get_genomic_sequence_exact(
            &self,
            id: &str,
            start: u64,
            end: u64,
        ) -> Result<String, FerroError> {
            assert_eq!((start, end), (1, 3));
            if id == "NC_000001.10" {
                Ok("CG".to_string())
            } else {
                Err(FerroError::Io {
                    msg: "exact sentinel".to_string(),
                })
            }
        }
    }
    let arc: Arc<dyn ReferenceProvider + Send + Sync> = Arc::new(ExactProvider);
    let boxed: Box<dyn ReferenceProvider + Send + Sync> = Box::new(ExactProvider);
    let providers: Vec<Box<dyn ReferenceProvider>> = vec![
        Box::new(ExactProvider),
        Box::new(Arc::new(ExactProvider)),
        Box::new(Box::new(ExactProvider)),
        Box::new(arc),
        Box::new(Arc::new(boxed)),
    ];
    for provider in providers {
        let dynamic: &dyn ReferenceProvider = provider.as_ref();
        assert_eq!(
            dynamic
                .get_genomic_sequence_exact("NC_000001.10", 1, 3)
                .unwrap(),
            "CG"
        );
        assert!(
            matches!(dynamic.get_genomic_sequence_exact("absent", 1, 3), Err(FerroError::Io { msg }) if msg == "exact sentinel")
        );
    }
}

#[test]
fn concrete_providers_keep_versions_and_enforce_complete_half_open_ranges() {
    let records = [
        ("chr1", "TTTT"),
        ("NC_000001.10", "CCGA"),
        ("NC_000001.11", "AAGT"),
    ];
    let dir = indexed_reference(&records);
    let mut json = JsonProvider::new();
    for (name, sequence) in records {
        json.add_genomic_sequence(name, sequence);
    }
    let mut fasta = FastaProvider::new(dir.path().join("genome.fa")).unwrap();
    fasta.add_alias("NC_000001.9", "chr1");
    let mut cached = CachedFastaProvider::from_path(dir.path().join("genome.fa")).unwrap();
    cached.inner_mut().add_alias("NC_000001.9", "chr1");
    assert_eq!(cached.get_sequence("NC_000001.9", 0, 1).unwrap(), "T");
    let mut providers: Vec<(&str, Box<dyn ReferenceProvider>)> = vec![
        ("json", Box::new(json)),
        ("fasta", Box::new(fasta)),
        ("cached", Box::new(cached)),
        (
            "multi",
            Box::new(MultiFastaProvider::from_directory(dir.path()).unwrap()),
        ),
    ];
    #[cfg(feature = "mmap")]
    providers.push((
        "mmap",
        Box::new(
            ferro_hgvs::reference::fasta::MmapFastaProvider::new(dir.path().join("genome.fa"))
                .unwrap(),
        ),
    ));
    for (name, provider) in providers {
        for (id, sequence) in records {
            assert_eq!(
                provider.get_genomic_sequence_exact(id, 0, 4).unwrap(),
                sequence,
                "{name}: {id}"
            );
        }
        assert_eq!(
            provider
                .get_genomic_sequence_exact("NC_000001.10", 1, 3)
                .unwrap(),
            "CG",
            "{name}"
        );
        for pos in [0, 4] {
            assert_eq!(
                provider
                    .get_genomic_sequence_exact("NC_000001.10", pos, pos)
                    .unwrap(),
                "",
                "{name}"
            );
        }
        for (start, end) in [(3, 2), (0, 5), (5, 5), (u64::MAX, u64::MAX)] {
            assert!(
                matches!(
                    provider.get_genomic_sequence_exact("NC_000001.10", start, end),
                    Err(FerroError::InvalidCoordinates { .. })
                ),
                "{name}: {start}..{end}"
            );
        }
        for range in [(0, 1), (0, 0)] {
            assert!(
                matches!(
                    provider.get_genomic_sequence_exact("NC_000001.9", range.0, range.1),
                    Err(FerroError::GenomicReferenceNotAvailable { .. })
                ),
                "{name}"
            );
        }
    }
}

#[test]
fn malformed_index_offsets_fail_closed_without_panicking() {
    let dir = indexed_reference(&[("NC_000001.10", "CCGA")]);
    std::fs::write(
        dir.path().join("genome.fa.fai"),
        format!("NC_000001.10\t4\t{}\t4\t5\n", u64::MAX),
    )
    .unwrap();
    let mut providers: Vec<(&str, Box<dyn ReferenceProvider>)> = vec![
        (
            "fasta",
            Box::new(FastaProvider::new(dir.path().join("genome.fa")).unwrap()),
        ),
        (
            "multi",
            Box::new(MultiFastaProvider::from_directory(dir.path()).unwrap()),
        ),
    ];
    #[cfg(feature = "mmap")]
    providers.push((
        "mmap",
        Box::new(
            ferro_hgvs::reference::fasta::MmapFastaProvider::new(dir.path().join("genome.fa"))
                .unwrap(),
        ),
    ));
    let mut failed = Vec::new();
    for (name, provider) in providers {
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            provider.get_genomic_sequence_exact("NC_000001.10", 1, 2)
        }));
        if !matches!(outcome, Ok(Err(FerroError::Io { .. }))) {
            failed.push(name);
        }
    }
    assert!(
        failed.is_empty(),
        "must decline malformed offsets, not panic: {failed:?}"
    );
}

#[test]
fn truncated_fasta_is_an_error_not_a_short_exact_read() {
    let dir = indexed_reference(&[("NC_000001.10", "CCGA")]);
    std::fs::write(dir.path().join("genome.fa"), ">NC_000001.10\nCC\n").unwrap();
    let mut providers: Vec<Box<dyn ReferenceProvider>> = vec![
        Box::new(FastaProvider::new(dir.path().join("genome.fa")).unwrap()),
        Box::new(CachedFastaProvider::from_path(dir.path().join("genome.fa")).unwrap()),
        Box::new(MultiFastaProvider::from_directory(dir.path()).unwrap()),
    ];
    #[cfg(feature = "mmap")]
    providers.push(Box::new(
        ferro_hgvs::reference::fasta::MmapFastaProvider::new(dir.path().join("genome.fa")).unwrap(),
    ));
    for provider in providers {
        assert!(matches!(
            provider.get_genomic_sequence_exact("NC_000001.10", 0, 4),
            Err(FerroError::Io { .. })
        ));
    }
}

#[test]
fn exact_fasta_reads_support_wrapping_and_unterminated_final_lines() {
    let sequence = "ACGTTGCACTGAT";
    for newline in ["\n", "\r\n"] {
        for trailing in [false, true] {
            for width in [1, 4, 13] {
                let dir = tempfile::tempdir().unwrap();
                let mut fasta = format!(">NC_000001.10{newline}");
                let offset = fasta.len();
                let chunks: Vec<_> = sequence.as_bytes().chunks(width).collect();
                for (i, chunk) in chunks.iter().enumerate() {
                    fasta.push_str(std::str::from_utf8(chunk).unwrap());
                    if trailing || i + 1 < chunks.len() {
                        fasta.push_str(newline);
                    }
                }
                let path = dir.path().join("genome.fa");
                std::fs::write(&path, fasta).unwrap();
                std::fs::write(
                    dir.path().join("genome.fa.fai"),
                    format!(
                        "NC_000001.10\t{}\t{offset}\t{width}\t{}\n",
                        sequence.len(),
                        if !trailing && chunks.len() == 1 {
                            width
                        } else {
                            width + newline.len()
                        }
                    ),
                )
                .unwrap();
                let providers: Vec<Box<dyn ReferenceProvider>> = vec![
                    Box::new(FastaProvider::new(&path).unwrap()),
                    Box::new(CachedFastaProvider::from_path(&path).unwrap()),
                ];
                for provider in providers {
                    for start in 0..=sequence.len() {
                        for end in start..=sequence.len() {
                            assert_eq!(provider.get_genomic_sequence_exact("NC_000001.10", start as u64, end as u64).unwrap(), sequence[start..end], "newline={newline:?} trailing={trailing} width={width} {start}..{end}");
                        }
                    }
                    assert!(provider
                        .get_genomic_sequence_exact("NC_000001.9", 0, 1)
                        .is_err());
                    assert!(provider
                        .get_genomic_sequence_exact("NC_000001.10", 0, 14)
                        .is_err());
                }
            }
        }
    }
}

#[test]
fn multi_fasta_missing_exact_version_never_uses_primary_alias_or_sibling() {
    let dir = indexed_reference(&[
        ("chr1", "TTTT"),
        ("NC_000001.11", "AAGT"),
        ("NW_900001.2", "GGGG"),
    ]);
    let provider = MultiFastaProvider::from_directory(dir.path()).unwrap();
    assert_eq!(provider.get_genomic_sequence("chr1", 0, 4).unwrap(), "TTTT");
    assert_eq!(
        provider.get_genomic_sequence("NC_000001.11", 0, 4).unwrap(),
        "AAGT"
    );
    for accession in ["NC_000001.10", "NC_000001", "NW_900001.1"] {
        assert!(
            matches!(provider.get_genomic_sequence_exact(accession, 0, 1), Err(FerroError::GenomicReferenceNotAvailable { contig, .. }) if contig == accession)
        );
    }
    // The opt-in method must not change the historical version-flexible lookup.
    assert_eq!(provider.get_sequence("NW_900001.1", 0, 4).unwrap(), "GGGG");
}
