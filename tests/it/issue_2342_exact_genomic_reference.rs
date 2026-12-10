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

#[cfg(feature = "mmap")]
#[test]
fn mmap_auto_index_excludes_crlf_terminators_from_bases() {
    use ferro_hgvs::reference::fasta::MmapFastaProvider;
    let sequence = "ACGTTGCACTGAT";
    for newline in ["\n", "\r\n"] {
        for trailing in [false, true] {
            for width in [1, 4, 13] {
                let dir = tempfile::tempdir().unwrap();
                let path = dir.path().join("genome.fa");
                let mut data = format!(">NC_000001.11{newline}");
                let chunks: Vec<_> = sequence.as_bytes().chunks(width).collect();
                for (i, chunk) in chunks.iter().enumerate() {
                    data.push_str(std::str::from_utf8(chunk).unwrap());
                    if trailing || i + 1 < chunks.len() {
                        data.push_str(newline);
                    }
                }
                std::fs::write(&path, data).unwrap();
                let provider = MmapFastaProvider::new(&path).unwrap();
                for start in 0..=sequence.len() {
                    for end in start..=sequence.len() {
                        assert_eq!(
                            provider
                                .get_genomic_sequence_exact(
                                    "NC_000001.11",
                                    start as u64,
                                    end as u64
                                )
                                .unwrap(),
                            sequence[start..end],
                            "{newline:?} trailing={trailing} width={width} {start}..{end}"
                        );
                        let ordinary =
                            provider.get_sequence("NC_000001.11", start as u64, end as u64);
                        if start < sequence.len() {
                            assert_eq!(ordinary.unwrap(), sequence[start..end]);
                        } else {
                            assert!(matches!(
                                ordinary,
                                Err(FerroError::InvalidCoordinates { .. })
                            ));
                        }
                    }
                }
            }
        }
    }
}

#[cfg(feature = "mmap")]
#[test]
fn mmap_zero_width_layout_declines_without_panicking_in_both_apis() {
    use ferro_hgvs::reference::fasta::MmapFastaProvider;
    for newline in ["\r\n", "\n"] {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.fa");
        std::fs::write(
            &path,
            format!(">NC_000001.11{newline}{newline}ACGT{newline}"),
        )
        .unwrap();
        let provider = match MmapFastaProvider::new(&path) {
            Err(FerroError::Io { .. }) => continue,
            Err(error) => panic!("unexpected construction error: {error:?}"),
            Ok(provider) => provider,
        };
        for exact in [false, true] {
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                if exact {
                    provider.get_genomic_sequence_exact("NC_000001.11", 0, 1)
                } else {
                    provider.get_sequence("NC_000001.11", 0, 1)
                }
            }));
            assert!(
                matches!(result, Ok(Err(FerroError::Io { .. }))),
                "newline={newline:?} exact={exact}: {result:?}"
            );
        }
    }
}

#[cfg(feature = "mmap")]
#[test]
fn empty_mmap_records_keep_exact_and_ordinary_boundary_semantics() {
    use ferro_hgvs::reference::fasta::MmapFastaProvider;
    for newline in ["\n", "\r\n"] {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.fa");
        std::fs::write(&path, format!(">NC_000001.11{newline}")).unwrap();
        let provider = MmapFastaProvider::new(&path).unwrap();
        assert_eq!(
            provider
                .get_genomic_sequence_exact("NC_000001.11", 0, 0)
                .unwrap(),
            ""
        );
        assert!(matches!(
            provider.get_sequence("NC_000001.11", 0, 0),
            Err(FerroError::InvalidCoordinates { .. })
        ));
        assert!(provider
            .get_genomic_sequence_exact("NC_000001.11", 0, 1)
            .is_err());
    }
}

#[test]
fn exact_auto_indexed_fasta_rejects_short_interior_lines() {
    let mut failures = Vec::new();
    for newline in ["\n", "\r\n"] {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.fa");
        std::fs::write(
            &path,
            format!(">NC_000001.10{newline}ACGT{newline}CC{newline}GATC{newline}"),
        )
        .unwrap();
        // Base 7 is A, but first-line-only geometry can locate G instead.
        // A short final line is legal; this short line has another line after it.
        let mut providers: Vec<(&str, ExactFastaProviderResult)> = vec![
            (
                "fasta",
                FastaProvider::new(&path).map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
            ),
            (
                "cached",
                CachedFastaProvider::from_path(&path)
                    .map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
            ),
        ];
        #[cfg(feature = "mmap")]
        providers.push((
            "mmap",
            ferro_hgvs::reference::fasta::MmapFastaProvider::new(&path)
                .map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
        ));
        for (name, provider) in providers {
            let result = provider.and_then(|p| p.get_genomic_sequence_exact("NC_000001.10", 7, 8));
            if !matches!(&result, Err(FerroError::Io { .. })) {
                failures.push(format!("{name}: newline={newline:?}: {result:?}"));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "ragged layout must be an integrity error: {failures:?}"
    );
}

#[test]
fn exact_fasta_rejects_in_bounds_index_offsets_into_another_accession() {
    let dir = indexed_reference(&[("NC_000001.10", "CCGA"), ("NC_000001.11", "AAGT")]);
    let path = dir.path().join("genome.fa");
    let data = std::fs::read_to_string(&path).unwrap();
    let wrong_offset = data.find("AAGT").unwrap();
    assert!(wrong_offset + 4 <= data.len());
    // Both FAI rows are numerically valid, but .10 points at .11's entire record.
    std::fs::write(
        dir.path().join("genome.fa.fai"),
        format!("NC_000001.10\t4\t{wrong_offset}\t4\t5\nNC_000001.11\t4\t{wrong_offset}\t4\t5\n"),
    )
    .unwrap();
    let mut failures = Vec::new();
    for warmed in [false, true] {
        for (name, provider) in exact_indexed_fasta_providers(&path) {
            let provider = provider.unwrap_or_else(|error| panic!("{name}: {error:?}"));
            if warmed {
                // The valid sibling shares the offset, but not the expected identity.
                assert_eq!(
                    provider
                        .get_genomic_sequence_exact("NC_000001.11", 0, 4)
                        .unwrap(),
                    "AAGT",
                    "{name}"
                );
            }
            for (start, end) in [(0, 0), (0, 4)] {
                let result = provider.get_genomic_sequence_exact("NC_000001.10", start, end);
                if !matches!(&result, Err(FerroError::Io { .. })) {
                    failures.push(format!(
                        "{name}: warmed={warmed}: {start}..{end}: {result:?}"
                    ));
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "another accession's bases must be an integrity error: {failures:?}"
    );
}

type ExactFastaProviderResult = Result<Box<dyn ReferenceProvider>, FerroError>;

fn exact_indexed_fasta_providers(path: &std::path::Path) -> Vec<(&str, ExactFastaProviderResult)> {
    let mut providers: Vec<(&str, ExactFastaProviderResult)> = vec![
        (
            "fasta",
            FastaProvider::new(path).map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
        ),
        (
            "cached",
            CachedFastaProvider::from_path(path).map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
        ),
        (
            "multi",
            MultiFastaProvider::from_directory(path.parent().unwrap())
                .map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
        ),
    ];
    #[cfg(feature = "mmap")]
    providers.push((
        "mmap",
        ferro_hgvs::reference::fasta::MmapFastaProvider::new(path)
            .map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
    ));
    providers
}

#[test]
fn exact_indexed_fasta_checks_full_extent_final_width_and_first_base_offset() {
    let mut failures = Vec::new();
    for (case, data, length, offset, start, end) in [
        (
            "extent crosses next header",
            ">NC_000001.10\nCCGA\n>NC_000001.11\nAAGT\n",
            20,
            14,
            16,
            17,
        ),
        (
            "short interior line",
            ">NC_000001.10\nACGT\nCC\nGATC\n",
            10,
            14,
            7,
            8,
        ),
        (
            "overwide final line",
            ">NC_000001.10\nACGT\nAACCG\n",
            9,
            14,
            0,
            1,
        ),
        (
            "offset inside first line",
            ">NC_000001.10\nCCGA\n",
            3,
            15,
            0,
            1,
        ),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.fa");
        std::fs::write(&path, data).unwrap();
        std::fs::write(
            dir.path().join("genome.fa.fai"),
            format!("NC_000001.10\t{length}\t{offset}\t4\t5\n"),
        )
        .unwrap();
        for (name, provider) in exact_indexed_fasta_providers(&path) {
            // Loaded FAI layout validation stays lazy, including for an empty probe.
            let provider = provider.unwrap_or_else(|error| panic!("{name}: {case}: {error:?}"));
            for (start, end) in [(0, 0), (start, end)] {
                let result = provider.get_genomic_sequence_exact("NC_000001.10", start, end);
                if !matches!(&result, Err(FerroError::Io { .. })) {
                    failures.push(format!("{name}: {case}: {start}..{end}: {result:?}"));
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "record integrity failures: {failures:?}"
    );
}

#[test]
fn auto_indexed_fasta_rejects_overwide_final_lines() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("genome.fa");
    std::fs::write(&path, ">NC_000001.10\nACGT\nAACCG\n").unwrap();
    assert!(matches!(
        FastaProvider::new(&path),
        Err(FerroError::Io { .. })
    ));
    #[cfg(feature = "mmap")]
    assert!(matches!(
        ferro_hgvs::reference::fasta::MmapFastaProvider::new(&path),
        Err(FerroError::Io { .. })
    ));
}

#[test]
fn exact_indexed_fasta_accepts_description_headers_empty_records_and_final_lines() {
    for newline in ["\n", "\r\n"] {
        for trailing in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("genome.fa");
            let sequence = "ACGTTGCACTGAT";
            let mut data = format!(">NC_EMPTY.1 empty description{newline}");
            let empty_offset = data.len();
            data.push_str(&format!(">NC_000001.10 sequence description{newline}"));
            let offset = data.len();
            let chunks: Vec<_> = sequence.as_bytes().chunks(4).collect();
            for (i, chunk) in chunks.iter().enumerate() {
                data.push_str(std::str::from_utf8(chunk).unwrap());
                if trailing || i + 1 < chunks.len() {
                    data.push_str(newline);
                }
            }
            std::fs::write(&path, data).unwrap();
            std::fs::write(
                dir.path().join("genome.fa.fai"),
                format!(
                    "NC_EMPTY.1\t0\t{empty_offset}\t0\t0\nNC_000001.10\t{}\t{offset}\t4\t{}\n",
                    sequence.len(),
                    4 + newline.len()
                ),
            )
            .unwrap();
            for (name, provider) in exact_indexed_fasta_providers(&path) {
                let provider = provider.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert_eq!(
                    provider
                        .get_genomic_sequence_exact("NC_EMPTY.1", 0, 0)
                        .unwrap(),
                    ""
                );
                assert!(matches!(
                    provider.get_genomic_sequence_exact("NC_EMPTY.1", 0, 1),
                    Err(FerroError::InvalidCoordinates { .. })
                ));
                for start in 0..=sequence.len() {
                    for end in start..=sequence.len() {
                        assert_eq!(
                            provider
                                .get_genomic_sequence_exact(
                                    "NC_000001.10",
                                    start as u64,
                                    end as u64
                                )
                                .unwrap(),
                            sequence[start..end],
                            "{name}: newline={newline:?} trailing={trailing} {start}..{end}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn exact_empty_fasta_records_accept_blank_lines_and_unterminated_headers() {
    for data in [
        ">NC_EMPTY.1 description\n",
        ">NC_EMPTY.1 description\r\n",
        ">NC_EMPTY.1 description",
        ">NC_EMPTY.1 description\n\n",
        ">NC_EMPTY.1 description\r\n\r\n",
    ] {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.fa");
        std::fs::write(&path, data).unwrap();
        assert_eq!(
            FastaProvider::new(&path)
                .unwrap()
                .get_genomic_sequence_exact("NC_EMPTY.1", 0, 0)
                .unwrap(),
            ""
        );
        #[cfg(feature = "mmap")]
        assert_eq!(
            ferro_hgvs::reference::fasta::MmapFastaProvider::new(&path)
                .unwrap()
                .get_genomic_sequence_exact("NC_EMPTY.1", 0, 0)
                .unwrap(),
            ""
        );
        let offset = data.find('\n').map_or(data.len(), |i| i + 1);
        std::fs::write(
            dir.path().join("genome.fa.fai"),
            format!("NC_EMPTY.1\t0\t{offset}\t0\t0\n"),
        )
        .unwrap();
        for (name, provider) in exact_indexed_fasta_providers(&path) {
            let provider = provider.unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                provider
                    .get_genomic_sequence_exact("NC_EMPTY.1", 0, 0)
                    .unwrap(),
                ""
            );
            assert!(matches!(
                provider.get_genomic_sequence_exact("NC_EMPTY.1", 0, 1),
                Err(FerroError::InvalidCoordinates { .. })
            ));
        }
    }
}

fn assert_fasta_io_has_record_and_file_context(
    error: FerroError,
    accession: &str,
    path: &std::path::Path,
) {
    let FerroError::Io { msg } = error else {
        panic!("FASTA integrity failure must remain Io: {error:?}");
    };
    assert!(
        msg.contains(accession),
        "missing selected raw accession {accession}: {msg}"
    );
    let canonical = path.canonicalize().unwrap();
    assert!(
        msg.contains(path.to_string_lossy().as_ref())
            || msg.contains(canonical.to_string_lossy().as_ref()),
        "missing backing FASTA path {}: {msg}",
        path.display()
    );
}

#[test]
fn exact_fasta_validation_errors_identify_selected_record_and_backing_file() {
    let dir = indexed_reference(&[("NC_000001.10", "CCGA"), ("NC_000001.11", "AAGT")]);
    let path = dir.path().join("genome.fa");
    let data = std::fs::read_to_string(&path).unwrap();
    let wrong_offset = data.find("AAGT").unwrap();
    std::fs::write(
        dir.path().join("genome.fa.fai"),
        format!("NC_000001.10\t4\t{wrong_offset}\t4\t5\nNC_000001.11\t4\t{wrong_offset}\t4\t5\n"),
    )
    .unwrap();
    for (name, provider) in exact_indexed_fasta_providers(&path) {
        let provider = provider.unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let error = provider
            .get_genomic_sequence_exact("NC_000001.10", 0, 0)
            .unwrap_err();
        assert_fasta_io_has_record_and_file_context(error, "NC_000001.10", &path);
    }
}

#[test]
fn auto_index_geometry_errors_identify_selected_record_and_backing_file() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("genome.fa");
    std::fs::write(&path, ">NC_000001.10\nACGT\nCC\nGATC\n").unwrap();
    let mut providers: Vec<(&str, ExactFastaProviderResult)> = vec![
        (
            "fasta",
            FastaProvider::new(&path).map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
        ),
        (
            "cached",
            CachedFastaProvider::from_path(&path)
                .map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
        ),
    ];
    #[cfg(feature = "mmap")]
    providers.push((
        "mmap",
        ferro_hgvs::reference::fasta::MmapFastaProvider::new(&path)
            .map(|p| Box::new(p) as Box<dyn ReferenceProvider>),
    ));
    for (name, result) in providers {
        match result {
            Err(error) => assert_fasta_io_has_record_and_file_context(error, "NC_000001.10", &path),
            Ok(_) => panic!("{name}: ragged auto-index geometry must be rejected"),
        }
    }
}

#[test]
fn exact_indexed_fasta_rejects_non_nucleotide_bytes_in_reads_and_probes() {
    let dir = indexed_reference(&[("NC_000001.10", "A\0GT")]);
    let path = dir.path().join("genome.fa");
    for (name, result) in exact_indexed_fasta_providers(&path) {
        let provider = result.unwrap_or_else(|error| panic!("{name}: {error:?}"));
        for (start, end) in [(1, 2), (0, 0)] {
            assert!(
                matches!(
                    provider.get_genomic_sequence_exact("NC_000001.10", start, end),
                    Err(FerroError::Io { .. })
                ),
                "{name}: invalid nucleotide bytes must reject even an empty probe"
            );
        }
    }
}

#[test]
fn exact_indexed_fasta_rejects_named_truncated_fai_rows() {
    let mut failures = Vec::new();
    for truncated in ["NC_000001.10", "NC_000001.10\t4", "NC_000001.10\t4\t14\t4"] {
        let dir = indexed_reference(&[("NC_000001.10", "ACGT"), ("NC_000001.11", "CCGT")]);
        let path = dir.path().join("genome.fa");
        let data = std::fs::read_to_string(&path).unwrap();
        let valid_offset = data.find("CCGT").unwrap();
        std::fs::write(
            dir.path().join("genome.fa.fai"),
            format!("{truncated}\nNC_000001.11\t4\t{valid_offset}\t4\t5\n"),
        )
        .unwrap();
        for (name, result) in exact_indexed_fasta_providers(&path) {
            match result {
                Err(FerroError::Io { .. }) => {}
                Ok(provider) => {
                    for (start, end) in [(1, 2), (0, 0)] {
                        if !matches!(
                            provider.get_genomic_sequence_exact("NC_000001.10", start, end),
                            Err(FerroError::Io { .. })
                        ) {
                            failures.push(format!("{name}: {truncated:?}, {start}..{end}"));
                        }
                    }
                }
                Err(error) => failures.push(format!("{name}: wrong error {error:?}")),
            }
        }
    }
    assert!(
        failures.is_empty(),
        "truncated FAI rows hidden as absent: {failures:?}"
    );
}

#[test]
fn exact_indexed_fasta_skips_blank_fai_lines_and_keeps_absent_names_unavailable() {
    let dir = indexed_reference(&[("NC_000001.10", "ACGT")]);
    let path = dir.path().join("genome.fa");
    let index_path = dir.path().join("genome.fa.fai");
    let index = std::fs::read_to_string(&index_path).unwrap();
    std::fs::write(index_path, format!("\n \t \n{index}\n")).unwrap();
    for (name, result) in exact_indexed_fasta_providers(&path) {
        let provider = result.unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            provider
                .get_genomic_sequence_exact("NC_000001.10", 0, 4)
                .unwrap(),
            "ACGT"
        );
        for (start, end) in [(1, 2), (0, 0)] {
            assert!(
                matches!(
                    provider.get_genomic_sequence_exact("NC_000001.11", start, end),
                    Err(FerroError::ReferenceNotFound { .. }
                        | FerroError::GenomicReferenceNotAvailable { .. })
                ),
                "{name}: absent names must remain unavailable"
            );
        }
    }
}
