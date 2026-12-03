//! Multi-isoform variant annotator
//!
//! This module provides functionality to annotate VCF records with HGVS
//! notations from all overlapping transcripts.

use std::collections::HashMap;
use std::fmt;

use crate::error::FerroError;
use crate::reference::loader::TranscriptDb;

use super::record::{is_reserved_allele, VcfRecord};
use super::to_hgvs::{HgvsAnnotation, VcfToHgvsConverter};

/// One literal alternate allele that could not be annotated on one transcript.
///
/// A multi-allelic record is annotated allele by allele, so a failure is
/// recorded against the allele that caused it rather than failing the record:
/// the other alleles' annotations are kept (#2292). Reserved ALT values (`*`,
/// `<NON_REF>`, breakends, …; see [`is_reserved_allele`]) are skipped, not
/// failed, and never appear here.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct AlleleFailure {
    /// 0-based index of the allele in the record's ALT column
    pub alt_index: usize,
    /// The ALT allele as written in the record
    pub alt: String,
    /// ID of the transcript the allele could not be annotated on
    pub transcript: String,
    /// Why the allele could not be annotated
    pub error: String,
    /// Whether the result still carries an annotation of this allele from
    /// another transcript. When `false`, no annotation of the allele was kept
    /// (none converted, or the ones that did were filtered out, e.g. as
    /// intronic), so the allele is missing from the output altogether.
    pub annotated_elsewhere: bool,
}

impl fmt::Display for AlleleFailure {
    /// `ALT 2 ('X') not annotated on NM_000088.3: <error>` — the ALT number is
    /// 1-based, as in the record's ALT column.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "ALT {} ('{}') not annotated on {}: {}",
            self.alt_index + 1,
            self.alt,
            self.transcript,
            self.error
        )
    }
}

/// [`MultiIsoformAnnotator::annotate_detailed`]'s result: the public result
/// plus the ALT index of each annotation and the per-allele failures.
pub(crate) struct DetailedAnnotation {
    pub(crate) result: MultiIsoformAnnotation,
    /// ALT index of each entry of `result.annotations`, index-aligned with it
    pub(crate) alt_indices: Vec<usize>,
    pub(crate) failures: Vec<AlleleFailure>,
}

/// Annotation result for a single variant across all transcripts
#[derive(Debug, Clone)]
pub struct MultiIsoformAnnotation {
    /// Original VCF record
    pub vcf: VcfRecord,
    /// All annotations grouped by gene symbol
    pub annotations_by_gene: HashMap<String, Vec<HgvsAnnotation>>,
    /// All annotations (flat list)
    pub annotations: Vec<HgvsAnnotation>,
    /// Warnings during annotation, including one per literal alternate allele
    /// that could not be converted on a transcript (reserved ALTs such as `*`
    /// are skipped without one; see
    /// [`MultiIsoformAnnotator::annotate_with_failures`])
    pub warnings: Vec<String>,
}

impl MultiIsoformAnnotation {
    /// Get annotations for a specific gene
    pub fn get_gene(&self, gene: &str) -> Option<&Vec<HgvsAnnotation>> {
        self.annotations_by_gene.get(gene)
    }

    /// Get all gene symbols that have annotations
    pub fn genes(&self) -> impl Iterator<Item = &String> {
        self.annotations_by_gene.keys()
    }

    /// Get the number of annotations
    pub fn annotation_count(&self) -> usize {
        self.annotations.len()
    }

    /// Get the primary (MANE/canonical) annotation if identifiable
    ///
    /// Priority order:
    /// 1. MANE Select transcript
    /// 2. MANE Plus Clinical transcript
    /// 3. Any coding transcript (alphabetically first)
    /// 4. Any transcript (first available)
    pub fn primary_annotation(&self) -> Option<&HgvsAnnotation> {
        // Priority 1: MANE Select
        if let Some(mane_select) = self.annotations.iter().find(|a| a.is_mane_select()) {
            return Some(mane_select);
        }

        // Priority 2: MANE Plus Clinical
        if let Some(mane_plus) = self.annotations.iter().find(|a| a.is_mane_plus_clinical()) {
            return Some(mane_plus);
        }

        // Priority 3: Any coding transcript (alphabetically first by accession)
        if let Some(coding) = self
            .annotations
            .iter()
            .filter(|a| a.is_coding)
            .min_by_key(|a| a.transcript_accession.as_ref())
        {
            return Some(coding);
        }

        // Priority 4: Any annotation
        self.annotations.first()
    }

    /// Get all MANE annotations (Select and Plus Clinical)
    pub fn mane_annotations(&self) -> Vec<&HgvsAnnotation> {
        self.annotations.iter().filter(|a| a.is_mane()).collect()
    }

    /// Get the MANE Select annotation if available
    pub fn mane_select_annotation(&self) -> Option<&HgvsAnnotation> {
        self.annotations.iter().find(|a| a.is_mane_select())
    }

    /// Get all HGVS strings as a list
    pub fn hgvs_strings(&self) -> Vec<String> {
        self.annotations.iter().map(|a| a.hgvs_string()).collect()
    }

    /// Get HGVS strings grouped by gene
    pub fn hgvs_by_gene(&self) -> HashMap<String, Vec<String>> {
        self.annotations_by_gene
            .iter()
            .map(|(gene, anns)| (gene.clone(), anns.iter().map(|a| a.hgvs_string()).collect()))
            .collect()
    }
}

/// Multi-isoform variant annotator
///
/// Annotates VCF records with HGVS notation from all overlapping transcripts.
pub struct MultiIsoformAnnotator<'a> {
    /// Transcript database
    db: &'a TranscriptDb,
    /// Whether to include non-coding transcripts
    include_non_coding: bool,
    /// Whether to include intronic variants
    include_intronic: bool,
}

impl<'a> MultiIsoformAnnotator<'a> {
    /// Create a new annotator
    pub fn new(db: &'a TranscriptDb) -> Self {
        Self {
            db,
            include_non_coding: true,
            include_intronic: true,
        }
    }

    /// Configure whether to include non-coding transcripts
    pub fn include_non_coding(mut self, include: bool) -> Self {
        self.include_non_coding = include;
        self
    }

    /// Configure whether to include intronic variants
    pub fn include_intronic(mut self, include: bool) -> Self {
        self.include_intronic = include;
        self
    }

    /// Annotate a VCF record with all overlapping transcripts
    ///
    /// Each alternate allele is annotated independently: a literal allele that
    /// cannot be converted is reported in `warnings` and **omitted**, and the
    /// record's other alleles are kept. Reserved ALT values (`*`, `<NON_REF>`,
    /// any `<...>`, breakends, `.`; see [`is_reserved_allele`]) are skipped
    /// silently. Use [`annotate_with_failures`](Self::annotate_with_failures)
    /// for the failures in structured form.
    pub fn annotate(&self, vcf: &VcfRecord) -> Result<MultiIsoformAnnotation, FerroError> {
        self.annotate_detailed(vcf).map(|d| d.result)
    }

    /// Annotate a VCF record with all overlapping transcripts, also returning
    /// the literal alternate alleles that could not be converted, one
    /// [`AlleleFailure`] per (allele, transcript) pair. The record's remaining
    /// alleles are still annotated in the returned
    /// [`MultiIsoformAnnotation`] (#2292).
    ///
    /// Reserved ALT values ([`is_reserved_allele`]) are skipped before
    /// conversion and never appear as failures: they are not sequences, so
    /// their absence from the annotations is expected rather than an error.
    pub fn annotate_with_failures(
        &self,
        vcf: &VcfRecord,
    ) -> Result<(MultiIsoformAnnotation, Vec<AlleleFailure>), FerroError> {
        self.annotate_detailed(vcf).map(|d| (d.result, d.failures))
    }

    /// The shared implementation of [`annotate`](Self::annotate) and
    /// [`annotate_with_failures`](Self::annotate_with_failures), which also
    /// records the ALT index each annotation came from (used to fill the `ANN`
    /// Allele subfield).
    pub(crate) fn annotate_detailed(
        &self,
        vcf: &VcfRecord,
    ) -> Result<DetailedAnnotation, FerroError> {
        let mut indexed: Vec<(usize, HgvsAnnotation)> = Vec::new();
        let mut annotations_by_gene: HashMap<String, Vec<HgvsAnnotation>> = HashMap::new();
        let mut warnings = Vec::new();
        let mut failures = Vec::new();

        // Normalize chromosome name for lookup
        let chrom = vcf.bare_chrom();

        // A REF that runs past `u64::MAX`, or an empty REF at POS 0, has no
        // representable end, so skip the transcript lookup (#2296). The record
        // gets no annotations and a warning in the returned
        // `MultiIsoformAnnotation.warnings`, not an `Err`: `annotate-vcf` aborts
        // the whole run on an `Err`. `annotate-vcf` does not print these
        // warnings, so on the command line the record is passed through
        // unannotated with no message, as a release build already did.
        let Some(end_pos) = vcf.checked_end_pos() else {
            warnings.push(format!(
                "Reference allele at {}:{} has no representable end position",
                chrom, vcf.pos
            ));
            return Ok(DetailedAnnotation {
                result: MultiIsoformAnnotation {
                    vcf: vcf.clone(),
                    annotations_by_gene,
                    annotations: Vec::new(),
                    warnings,
                },
                alt_indices: Vec::new(),
                failures,
            });
        };

        // Find overlapping transcripts
        let transcripts = self.db.get_by_region(chrom, vcf.pos, end_pos);

        // Also try with chr prefix if no matches
        let transcripts = if transcripts.is_empty() {
            self.db
                .get_by_region(&vcf.normalized_chrom(), vcf.pos, end_pos)
        } else {
            transcripts
        };

        if transcripts.is_empty() {
            warnings.push(format!(
                "No overlapping transcripts found for {}:{}-{}",
                chrom, vcf.pos, end_pos
            ));
        }

        // Annotate with each transcript
        for transcript in transcripts {
            // Skip non-coding if configured
            if !self.include_non_coding && !transcript.is_coding() {
                continue;
            }

            let converter = VcfToHgvsConverter::new(transcript);

            // Convert each ALT independently. `convert` fails the whole record
            // on the first unconvertible allele, so one bad ALT in a
            // multi-allelic record used to drop the annotation of every valid
            // allele beside it (#2292).
            for (alt_index, alt) in vcf.alternate.iter().enumerate() {
                if is_reserved_allele(alt) {
                    continue;
                }
                let ann = match converter.convert_allele(vcf, alt) {
                    Ok(ann) => ann,
                    Err(e) => {
                        let failure = AlleleFailure {
                            alt_index,
                            alt: alt.clone(),
                            transcript: transcript.id.clone(),
                            error: e.to_string(),
                            // Settled below, once every transcript is tried.
                            annotated_elsewhere: false,
                        };
                        failures.push(failure);
                        continue;
                    }
                };

                // Skip intronic if configured
                if !self.include_intronic && ann.is_intronic {
                    continue;
                }

                // Group by gene
                let gene = ann
                    .gene_symbol
                    .clone()
                    .unwrap_or_else(|| "unknown".to_string());
                annotations_by_gene
                    .entry(gene)
                    .or_default()
                    .push(ann.clone());

                indexed.push((alt_index, ann));
            }
        }

        // Sort annotations by gene and then by transcript ID (a stable sort,
        // so a transcript's annotations stay in ALT order)
        indexed.sort_by(|(_, a), (_, b)| {
            let gene_a = a.gene_symbol.as_deref().unwrap_or("");
            let gene_b = b.gene_symbol.as_deref().unwrap_or("");
            gene_a.cmp(gene_b).then_with(|| {
                let tx_a = a.transcript_accession.as_deref().unwrap_or("");
                let tx_b = b.transcript_accession.as_deref().unwrap_or("");
                tx_a.cmp(tx_b)
            })
        });
        let (alt_indices, annotations): (Vec<usize>, Vec<HgvsAnnotation>) =
            indexed.into_iter().unzip();

        // An allele can fail on one transcript and still be annotated on
        // another; only one annotated nowhere is missing from the output.
        for failure in &mut failures {
            failure.annotated_elsewhere = alt_indices.contains(&failure.alt_index);
        }

        // The overlap query does not promise an order, so sort the failures
        // (by transcript, then ALT) to make `warnings` and every report built
        // from them deterministic.
        failures.sort_by(|a: &AlleleFailure, b: &AlleleFailure| {
            (&a.transcript, a.alt_index).cmp(&(&b.transcript, b.alt_index))
        });
        warnings.extend(failures.iter().map(AlleleFailure::to_string));

        Ok(DetailedAnnotation {
            result: MultiIsoformAnnotation {
                vcf: vcf.clone(),
                annotations_by_gene,
                annotations,
                warnings,
            },
            alt_indices,
            failures,
        })
    }

    /// Annotate multiple VCF records
    ///
    /// Like [`annotate`](Self::annotate), a literal ALT that cannot be
    /// converted is omitted (and named in that record's `warnings`); use
    /// [`annotate_with_failures`](Self::annotate_with_failures) per record for
    /// the failures in structured form.
    pub fn annotate_batch(
        &self,
        records: &[VcfRecord],
    ) -> Vec<Result<MultiIsoformAnnotation, FerroError>> {
        records.iter().map(|vcf| self.annotate(vcf)).collect()
    }
}

/// Configuration for annotation output
#[derive(Debug, Clone, Default)]
pub struct AnnotationConfig {
    /// Include non-coding transcripts
    pub include_non_coding: bool,
    /// Include intronic variants
    pub include_intronic: bool,
    /// Maximum number of annotations per variant
    pub max_annotations: Option<usize>,
    /// Prefer specific transcript biotypes
    pub preferred_biotypes: Vec<String>,
}

impl AnnotationConfig {
    /// Create a default configuration
    pub fn new() -> Self {
        Self {
            include_non_coding: true,
            include_intronic: true,
            max_annotations: None,
            preferred_biotypes: Vec::new(),
        }
    }

    /// Configure for clinical use (coding transcripts only)
    pub fn clinical() -> Self {
        Self {
            include_non_coding: false,
            include_intronic: false,
            max_annotations: Some(10),
            preferred_biotypes: vec!["protein_coding".to_string()],
        }
    }
}

/// Result of annotating a batch of VCF records
#[derive(Debug)]
pub struct BatchAnnotationResult {
    /// Successfully annotated records
    pub annotated: Vec<MultiIsoformAnnotation>,
    /// Records that failed annotation
    pub failed: Vec<(VcfRecord, FerroError)>,
    /// Total records processed
    pub total: usize,
}

impl BatchAnnotationResult {
    /// Get the success rate
    pub fn success_rate(&self) -> f64 {
        if self.total == 0 {
            0.0
        } else {
            self.annotated.len() as f64 / self.total as f64
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand, Transcript};
    use crate::vcf::test_support::record_with_alts;
    use std::sync::OnceLock;

    fn create_test_db() -> TranscriptDb {
        let mut db = TranscriptDb::with_build(GenomeBuild::GRCh38);

        // Add test transcript - MANE Select
        let tx1 = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            exons: vec![
                Exon::with_genomic(1, 1, 100, 1000, 1099),
                Exon::with_genomic(2, 101, 200, 2000, 2099),
            ],
            cds_start: Some(50),
            cds_end: Some(150),
            sequence: Some("ATGC".repeat(50)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(2099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::Select,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        // Add test transcript - not MANE
        let tx2 = Transcript {
            cds_start_incomplete: false,
            id: "NM_000089.4".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            exons: vec![
                Exon::with_genomic(1, 1, 100, 1000, 1099),
                Exon::with_genomic(2, 101, 250, 2000, 2149),
            ],
            cds_start: Some(50),
            cds_end: Some(200),
            sequence: Some("ATGC".repeat(62)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(2149),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::None,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        db.add(tx1);
        db.add(tx2);
        db
    }

    /// #2296: a record with no representable end is reported with a warning
    /// and no annotations, not a panic and not an `Err` (which would abort an
    /// `annotate-vcf` run). A span ending exactly at `u64::MAX` (a 1-base REF
    /// at `u64::MAX`, a 2-base REF at `u64::MAX - 1`) is representable and
    /// takes the ordinary no-overlap path.
    #[test]
    fn test_annotate_out_of_range_position_warns() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let unrepresentable = [
            VcfRecord::deletion("chr1", u64::MAX, "AT"),
            VcfRecord::new("chr1".into(), 0, String::new(), vec!["A".into()]),
        ];
        for vcf in &unrepresentable {
            let result = annotator.annotate(vcf).unwrap();
            assert_eq!(result.annotation_count(), 0, "{vcf:?}");
            assert_eq!(
                result.warnings,
                vec![format!(
                    "Reference allele at 1:{} has no representable end position",
                    vcf.pos
                )],
                "{vcf:?}"
            );
        }

        let representable = [
            VcfRecord::snv("chr1", u64::MAX, 'A', 'G'),
            VcfRecord::deletion("chr1", u64::MAX - 1, "AT"),
        ];
        for vcf in &representable {
            let result = annotator.annotate(vcf).unwrap();
            assert_eq!(result.annotation_count(), 0, "{vcf:?}");
            assert_eq!(
                result.warnings,
                vec![format!(
                    "No overlapping transcripts found for 1:{}-{}",
                    vcf.pos,
                    u64::MAX
                )],
                "{vcf:?}"
            );
        }
    }

    #[test]
    fn test_multi_isoform_annotator() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // Should have annotations from both transcripts
        assert_eq!(result.annotation_count(), 2);

        // Both should be for COL1A1
        assert!(result.genes().any(|g| g == "COL1A1"));
    }

    fn x_failure(tx: &str, alt_index: usize) -> AlleleFailure {
        AlleleFailure {
            alt_index,
            alt: "X".to_string(),
            transcript: tx.to_string(),
            error: "Coordinate conversion error: Invalid alternate base: X".to_string(),
            annotated_elsewhere: false,
        }
    }

    /// #2292: one unconvertible literal ALT must not drop the annotation of the
    /// valid ALT beside it. `G,X` annotates exactly as `G` alone does, on both
    /// overlapping transcripts, and the `X` is reported once per transcript,
    /// in `warnings` and as an [`AlleleFailure`] rendered the same way.
    #[test]
    fn failing_literal_alt_keeps_its_siblings_annotation() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let alone = annotator.annotate(&record_with_alts(&["G"])).unwrap();
        let (with_x, failures) = annotator
            .annotate_with_failures(&record_with_alts(&["G", "X"]))
            .unwrap();

        assert_eq!(
            alone.hgvs_strings(),
            vec!["NM_000088.3:c.2A>G", "NM_000089.4:c.2A>G"]
        );
        assert_eq!(with_x.hgvs_strings(), alone.hgvs_strings());
        assert_eq!(with_x.hgvs_by_gene(), alone.hgvs_by_gene());

        assert_eq!(
            failures,
            vec![x_failure("NM_000088.3", 1), x_failure("NM_000089.4", 1)]
        );
        assert_eq!(
            with_x.warnings,
            vec![
                "ALT 2 ('X') not annotated on NM_000088.3: \
                 Coordinate conversion error: Invalid alternate base: X",
                "ALT 2 ('X') not annotated on NM_000089.4: \
                 Coordinate conversion error: Invalid alternate base: X",
            ]
        );
        assert_eq!(
            with_x.warnings,
            failures.iter().map(|f| f.to_string()).collect::<Vec<_>>()
        );
    }

    /// The reserved ALTs the issue names (and the other reserved forms) are
    /// skipped, whichever side of the valid allele they sit on: the valid
    /// allele is still annotated, and nothing is reported as a failure or a
    /// warning.
    #[test]
    fn reserved_alts_in_either_position_are_skipped_silently() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);
        let alone = annotator.annotate(&record_with_alts(&["G"])).unwrap();

        for bad in ["*", "<NON_REF>", "<*>", "<DEL>", "G]17:198982]", "G.", "."] {
            for alts in [["G", bad], [bad, "G"]] {
                let (result, failures) = annotator
                    .annotate_with_failures(&record_with_alts(&alts))
                    .unwrap();
                assert_eq!(
                    result.hgvs_strings(),
                    alone.hgvs_strings(),
                    "ALT {alts:?} lost the valid allele's annotation"
                );
                assert!(failures.is_empty(), "ALT {alts:?}: {failures:?}");
                assert!(result.warnings.is_empty(), "ALT {alts:?}");
            }
        }
    }

    /// A failing literal ALT is recorded against its own index, whichever
    /// position it holds.
    #[test]
    fn failing_literal_alt_is_recorded_at_its_index() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);
        let (_, failures) = annotator
            .annotate_with_failures(&record_with_alts(&["X", "*", "G"]))
            .unwrap();
        assert_eq!(
            failures,
            vec![x_failure("NM_000088.3", 0), x_failure("NM_000089.4", 0)]
        );
    }

    /// A non-ASCII allele is a per-allele failure, not a panic in the byte-wise
    /// edit builders, and does not cost its valid sibling its annotation.
    #[test]
    fn non_ascii_alt_fails_alone_without_panicking() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);
        let alone = annotator.annotate(&record_with_alts(&["G"])).unwrap();

        let (result, failures) = annotator
            .annotate_with_failures(&record_with_alts(&["\u{e8}", "G"]))
            .unwrap();
        assert_eq!(result.hgvs_strings(), alone.hgvs_strings());
        assert_eq!(failures.len(), 2);
        for f in &failures {
            assert_eq!(f.alt_index, 0);
            assert_eq!(
                f.error,
                "Coordinate conversion error: Non-ASCII alternate allele: \u{e8}"
            );
        }

        // A non-ASCII REF sharing a leading byte with a non-ASCII ALT is the
        // shape that split a character mid-byte; behind a reserved `*` it used
        // to be reached only once `*` stopped short-circuiting the record.
        let mut vcf = record_with_alts(&["*", "\u{e8}"]);
        vcf.reference = "\u{e9}".to_string();
        let (result, failures) = annotator.annotate_with_failures(&vcf).unwrap();
        assert!(result.annotations.is_empty());
        assert_eq!(failures.len(), 2);
        assert!(failures
            .iter()
            .all(|f| f.error.contains("Non-ASCII reference allele")));
    }

    /// The discriminating case: a record whose ALTs all convert reports no
    /// failure and no warning, and annotates every (transcript, ALT) pair.
    #[test]
    fn all_convertible_alts_report_no_failure() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);
        let (result, failures) = annotator
            .annotate_with_failures(&record_with_alts(&["G", "C"]))
            .unwrap();

        assert_eq!(
            result.hgvs_strings(),
            vec![
                "NM_000088.3:c.2A>G",
                "NM_000088.3:c.2A>C",
                "NM_000089.4:c.2A>G",
                "NM_000089.4:c.2A>C",
            ]
        );
        assert!(failures.is_empty());
        assert!(result.warnings.is_empty());
    }

    /// `convert_each` is index-aligned with the ALT column, while `convert`
    /// keeps its all-or-nothing contract for existing callers. Both decline a
    /// non-ASCII allele instead of panicking.
    #[test]
    fn convert_each_is_per_alt_and_convert_stays_all_or_nothing() {
        let db = create_test_db();
        let tx = db.get("NM_000088.3").unwrap();
        let converter = VcfToHgvsConverter::new(tx);
        let vcf = record_with_alts(&["*", "G"]);

        let each = converter.convert_each(&vcf);
        assert_eq!(each.len(), 2);
        assert_eq!(
            each[0].as_ref().unwrap_err().to_string(),
            "Coordinate conversion error: Invalid alternate base: *"
        );
        assert_eq!(
            each[1].as_ref().unwrap().hgvs_string(),
            "NM_000088.3:c.2A>G"
        );
        assert!(converter.convert(&vcf).is_err());

        let mut non_ascii = record_with_alts(&["\u{e8}"]);
        non_ascii.reference = "\u{e9}".to_string();
        assert!(converter.convert_each(&non_ascii)[0].is_err());
        assert!(converter.convert(&non_ascii).is_err());
    }

    #[test]
    fn test_no_overlapping_transcripts() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        // Position outside any transcript
        let vcf = VcfRecord::snv("chr1", 5000, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        assert_eq!(result.annotation_count(), 0);
        assert!(!result.warnings.is_empty());
    }

    #[test]
    fn test_hgvs_strings() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        let strings = result.hgvs_strings();
        assert_eq!(strings.len(), 2);
    }

    #[test]
    fn test_annotation_config_clinical() {
        let config = AnnotationConfig::clinical();
        assert!(!config.include_non_coding);
        assert!(!config.include_intronic);
        assert!(config.max_annotations.is_some());
    }

    #[test]
    fn test_mane_select_prioritization() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // Should have 2 annotations
        assert_eq!(result.annotation_count(), 2);

        // Primary annotation should be MANE Select (NM_000088.3)
        let primary = result.primary_annotation().unwrap();
        assert!(primary.is_mane_select());
        assert_eq!(
            primary.transcript_accession,
            Some("NM_000088.3".to_string())
        );

        // mane_select_annotation should return the same
        let mane = result.mane_select_annotation().unwrap();
        assert_eq!(mane.transcript_accession, primary.transcript_accession);
    }

    #[test]
    fn test_get_gene() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // Should find COL1A1
        let col1a1_anns = result.get_gene("COL1A1");
        assert!(col1a1_anns.is_some());
        assert_eq!(col1a1_anns.unwrap().len(), 2);

        // Should not find nonexistent gene
        assert!(result.get_gene("NONEXISTENT").is_none());
    }

    #[test]
    fn test_genes_iterator() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        let genes: Vec<_> = result.genes().collect();
        assert_eq!(genes.len(), 1);
        assert!(genes.contains(&&"COL1A1".to_string()));
    }

    #[test]
    fn test_mane_annotations() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        let mane_anns = result.mane_annotations();
        // Only one MANE Select transcript
        assert_eq!(mane_anns.len(), 1);
        assert!(mane_anns[0].is_mane_select());
    }

    #[test]
    fn test_hgvs_by_gene() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        let by_gene = result.hgvs_by_gene();
        assert!(by_gene.contains_key("COL1A1"));
        assert_eq!(by_gene.get("COL1A1").unwrap().len(), 2);
    }

    #[test]
    fn test_annotator_include_non_coding() {
        let db = create_test_db();

        // With non-coding excluded
        let annotator = MultiIsoformAnnotator::new(&db).include_non_coding(false);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // All our test transcripts are coding, so should still have annotations
        assert!(result.annotation_count() > 0);
    }

    #[test]
    fn test_annotator_include_intronic() {
        let db = create_test_db();

        // With intronic excluded
        let annotator = MultiIsoformAnnotator::new(&db).include_intronic(false);

        // Position in intron (between exons)
        let vcf = VcfRecord::snv("chr1", 1500, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // Intronic variants should be filtered out
        for ann in &result.annotations {
            assert!(!ann.is_intronic);
        }
    }

    #[test]
    fn test_annotate_batch() {
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);

        let records = vec![
            VcfRecord::snv("chr1", 1050, 'A', 'G'),
            VcfRecord::snv("chr1", 1060, 'T', 'C'),
            VcfRecord::snv("chr1", 5000, 'A', 'G'), // No overlapping transcripts
        ];

        let results = annotator.annotate_batch(&records);
        assert_eq!(results.len(), 3);

        // First two should have annotations
        assert!(results[0].is_ok());
        assert!(results[0].as_ref().unwrap().annotation_count() > 0);

        assert!(results[1].is_ok());
        assert!(results[1].as_ref().unwrap().annotation_count() > 0);

        // Third should succeed but have no annotations
        assert!(results[2].is_ok());
        assert_eq!(results[2].as_ref().unwrap().annotation_count(), 0);
    }

    #[test]
    fn test_batch_annotation_result_success_rate() {
        let result = BatchAnnotationResult {
            annotated: vec![],
            failed: vec![],
            total: 0,
        };
        assert!((result.success_rate() - 0.0).abs() < 0.001);

        // Create a mock annotation for testing
        let db = create_test_db();
        let annotator = MultiIsoformAnnotator::new(&db);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let ann = annotator.annotate(&vcf).unwrap();

        let result = BatchAnnotationResult {
            annotated: vec![ann],
            failed: vec![],
            total: 2,
        };
        assert!((result.success_rate() - 0.5).abs() < 0.001);
    }

    #[test]
    fn test_annotation_config_new() {
        let config = AnnotationConfig::new();
        assert!(config.include_non_coding);
        assert!(config.include_intronic);
        assert!(config.max_annotations.is_none());
        assert!(config.preferred_biotypes.is_empty());
    }

    #[test]
    fn test_primary_annotation_priority_coding_fallback() {
        // Create a DB with only non-MANE coding transcripts
        let mut db = TranscriptDb::with_build(GenomeBuild::GRCh38);

        let tx1 = Transcript {
            cds_start_incomplete: false,
            id: "NM_000090.1".to_string(),
            gene_symbol: Some("TEST".to_string()),
            strand: Strand::Plus,
            exons: vec![Exon::with_genomic(1, 1, 100, 1000, 1099)],
            cds_start: Some(10),
            cds_end: Some(90),
            sequence: Some("ATGC".repeat(25)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::None,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        let tx2 = Transcript {
            cds_start_incomplete: false,
            id: "NM_000091.1".to_string(),
            gene_symbol: Some("TEST".to_string()),
            strand: Strand::Plus,
            exons: vec![Exon::with_genomic(1, 1, 100, 1000, 1099)],
            cds_start: Some(10),
            cds_end: Some(90),
            sequence: Some("ATGC".repeat(25)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::None,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        db.add(tx1);
        db.add(tx2);

        let annotator = MultiIsoformAnnotator::new(&db);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // Primary should be alphabetically first coding transcript
        let primary = result.primary_annotation().unwrap();
        assert_eq!(
            primary.transcript_accession,
            Some("NM_000090.1".to_string())
        );
    }

    #[test]
    fn test_primary_annotation_empty() {
        let db = TranscriptDb::with_build(GenomeBuild::GRCh38);
        let annotator = MultiIsoformAnnotator::new(&db);

        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // No annotations, primary should be None
        assert!(result.primary_annotation().is_none());
    }

    #[test]
    fn test_mane_select_annotation_none() {
        // Create a DB with only non-MANE transcripts
        let mut db = TranscriptDb::with_build(GenomeBuild::GRCh38);

        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_000090.1".to_string(),
            gene_symbol: Some("TEST".to_string()),
            strand: Strand::Plus,
            exons: vec![Exon::with_genomic(1, 1, 100, 1000, 1099)],
            cds_start: Some(10),
            cds_end: Some(90),
            sequence: Some("ATGC".repeat(25)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::None,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        db.add(tx);

        let annotator = MultiIsoformAnnotator::new(&db);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // No MANE Select
        assert!(result.mane_select_annotation().is_none());
    }

    #[test]
    fn test_primary_annotation_mane_plus_clinical() {
        // Create a DB with MANE Plus Clinical but no MANE Select
        let mut db = TranscriptDb::with_build(GenomeBuild::GRCh38);

        let tx = Transcript {
            cds_start_incomplete: false,
            id: "NM_000090.1".to_string(),
            gene_symbol: Some("TEST".to_string()),
            strand: Strand::Plus,
            exons: vec![Exon::with_genomic(1, 1, 100, 1000, 1099)],
            cds_start: Some(10),
            cds_end: Some(90),
            sequence: Some("ATGC".repeat(25)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(1000),
            genomic_end: Some(1099),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::PlusClinical,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        db.add(tx);

        let annotator = MultiIsoformAnnotator::new(&db);
        let vcf = VcfRecord::snv("chr1", 1050, 'A', 'G');
        let result = annotator.annotate(&vcf).unwrap();

        // Primary should be MANE Plus Clinical
        let primary = result.primary_annotation().unwrap();
        assert!(primary.is_mane_plus_clinical());
    }

    /// A non-coding transcript with one exon at `start..=end`.
    fn single_exon_noncoding(id: &str, start: u64, end: u64) -> Transcript {
        let len = end - start + 1;
        Transcript {
            cds_start_incomplete: false,
            id: id.to_string(),
            gene_symbol: Some("GENE1".to_string()),
            strand: Strand::Plus,
            exons: vec![Exon::with_genomic(1, 1, len, start, end)],
            cds_start: None,
            cds_end: None,
            sequence: Some("A".repeat(len as usize)),
            chromosome: Some("chr1".to_string()),
            genomic_start: Some(start),
            genomic_end: Some(end),
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::None,
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        }
    }

    /// An allele that fails on one transcript but is annotated on another is
    /// still in the output, so its failure says `annotated_elsewhere`; an
    /// allele that fails everywhere does not.
    #[test]
    fn failure_records_whether_the_allele_was_annotated_elsewhere() {
        let mut db = TranscriptDb::with_build(GenomeBuild::GRCh38);
        // A deletion with both ends outside the short transcript's only exon
        // cannot be placed on it in `n.` coordinates; the long transcript
        // holds both ends.
        db.add(single_exon_noncoding("NR_000001.1", 1000, 1099));
        db.add(single_exon_noncoding("NR_000002.1", 900, 1200));
        let vcf = VcfRecord::new(
            "chr1".to_string(),
            990,
            "A".repeat(120),
            vec!["A".to_string(), "X".to_string()],
        );

        let annotator = MultiIsoformAnnotator::new(&db);
        let (result, failures) = annotator.annotate_with_failures(&vcf).unwrap();

        assert_eq!(result.annotations.len(), 1, "{:?}", result.hgvs_strings());
        assert_eq!(
            result.annotations[0].transcript_accession.as_deref(),
            Some("NR_000002.1")
        );
        let summary: Vec<(usize, &str, bool)> = failures
            .iter()
            .map(|f| (f.alt_index, f.transcript.as_str(), f.annotated_elsewhere))
            .collect();
        assert_eq!(
            summary,
            vec![
                (0, "NR_000001.1", true),
                (1, "NR_000001.1", false),
                (1, "NR_000002.1", false),
            ]
        );
    }
}
