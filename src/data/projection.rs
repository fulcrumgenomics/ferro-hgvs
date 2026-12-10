//! Multi-transcript projection.
//!
//! Project genomic variants onto all overlapping transcripts to generate
//! corresponding `c.` variants. Only coding transcripts are projected: a
//! transcript with no CDS has no `c.` axis, so it is skipped.

use crate::data::cdot::CdotMapper;
use crate::data::mapping::{CoordinateMapper, MappingInfo};
use crate::error::FerroError;
use crate::hgvs::location::{CdsPos, GenomePos};
use std::cmp::Ordering;

/// Status of a transcript for clinical prioritization.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ManeStatus {
    /// MANE Select - primary clinical transcript
    Select,
    /// MANE Plus Clinical - additional clinical transcript
    PlusClinical,
    /// Not a MANE transcript
    None,
}

impl ManeStatus {
    /// Get priority order (lower is higher priority).
    fn priority(&self) -> u8 {
        match self {
            ManeStatus::Select => 0,
            ManeStatus::PlusClinical => 1,
            ManeStatus::None => 2,
        }
    }
}

/// Projection result for one transcript.
#[derive(Debug, Clone)]
pub struct TranscriptProjection {
    /// Transcript accession (e.g., "NM_000088.3").
    pub transcript_id: String,
    /// Gene symbol if available.
    pub gene_symbol: Option<String>,
    /// CDS position on this transcript.
    pub cds_position: CdsPos,
    /// MANE status.
    pub mane_status: ManeStatus,
    /// Whether this is the canonical transcript.
    pub is_canonical: bool,
    /// Mapping information (exon numbers, region, etc.).
    pub mapping_info: MappingInfo,
    /// CDS length for this transcript.
    pub cds_length: Option<u64>,
}

impl TranscriptProjection {
    /// Format as an HGVS `c.` string.
    ///
    /// Always the `c.` axis: `cds_position` is CDS-relative by construction,
    /// because `genome_to_cds` declines a transcript with no CDS, so no
    /// projection exists for a non-coding transcript. The region flags in
    /// `mapping_info` cannot pick the axis, because an intronic position inside
    /// the CDS has none of them set.
    ///
    /// This does not consult `cds_start_incomplete`: like the rest of this
    /// module it renders a `c.` position for such a transcript, where
    /// `VariantProjector` declines the coding axis (W5004).
    pub fn to_hgvs_string(&self) -> String {
        format!("{}:c.{}", self.transcript_id, self.cds_position)
    }
}

/// All projections for a genomic position.
#[derive(Debug, Clone)]
pub struct ProjectionResult {
    /// Source contig.
    pub source_contig: String,
    /// Source position (1-based).
    pub source_pos: u64,
    /// All transcript projections, sorted by priority.
    pub projections: Vec<TranscriptProjection>,
}

impl ProjectionResult {
    /// Get the highest priority projection (MANE Select if available).
    pub fn best(&self) -> Option<&TranscriptProjection> {
        self.projections.first()
    }

    /// Get all MANE transcripts.
    pub fn mane_only(&self) -> Vec<&TranscriptProjection> {
        self.projections
            .iter()
            .filter(|p| p.mane_status != ManeStatus::None)
            .collect()
    }

    /// Get projections for a specific gene.
    pub fn for_gene(&self, gene: &str) -> Vec<&TranscriptProjection> {
        self.projections
            .iter()
            .filter(|p| p.gene_symbol.as_deref() == Some(gene))
            .collect()
    }

    /// Check if position maps to any coding region.
    pub fn is_coding(&self) -> bool {
        self.projections.iter().any(|p| p.mapping_info.in_cds)
    }
}

/// Projector for mapping genomic positions to transcripts.
#[derive(Debug, Clone)]
pub struct Projector {
    mapper: CoordinateMapper,
    mane_select: std::collections::HashSet<String>,
    mane_plus_clinical: std::collections::HashSet<String>,
    canonical: std::collections::HashSet<String>,
}

impl Projector {
    /// Create a new projector from a cdot mapper.
    pub fn new(cdot: CdotMapper) -> Self {
        Self::from_shared(std::sync::Arc::new(cdot))
    }

    /// Create a projector sharing the full immutable cdot corpus and policies.
    pub(crate) fn from_shared(cdot: std::sync::Arc<CdotMapper>) -> Self {
        Self {
            mapper: CoordinateMapper::from_shared(cdot),
            mane_select: std::collections::HashSet::new(),
            mane_plus_clinical: std::collections::HashSet::new(),
            canonical: std::collections::HashSet::new(),
        }
    }

    /// Create with MANE transcript annotations.
    pub fn with_mane(mut self, select: Vec<String>, plus_clinical: Vec<String>) -> Self {
        self.mane_select = select.into_iter().collect();
        self.mane_plus_clinical = plus_clinical.into_iter().collect();
        self
    }

    /// Create with canonical transcript annotations.
    pub fn with_canonical(mut self, canonical: Vec<String>) -> Self {
        self.canonical = canonical.into_iter().collect();
        self
    }

    /// Get the underlying coordinate mapper.
    pub fn mapper(&self) -> &CoordinateMapper {
        &self.mapper
    }

    /// Project a genomic position to all overlapping transcripts.
    ///
    /// # Arguments
    ///
    /// * `contig` - Contig/chromosome name
    /// * `pos` - 1-based genomic position
    ///
    /// # Returns
    ///
    /// All transcript projections, sorted by clinical priority.
    pub fn project(&self, contig: &str, pos: u64) -> Result<ProjectionResult, FerroError> {
        // Find overlapping transcripts
        let transcripts = self.mapper.find_overlapping_transcripts(contig, pos);

        if transcripts.is_empty() {
            return Ok(ProjectionResult {
                source_contig: contig.to_string(),
                source_pos: pos,
                projections: Vec::new(),
            });
        }

        let genome_pos = GenomePos::new(pos);
        let mut projections = Vec::new();

        for (tx_id, tx) in transcripts {
            // Map against the record the overlap query returned, not one
            // looked up by accession: for a secondary-build contig the query
            // answers with that build's record, and `genome_to_cds` would number
            // the position against the primary build's exons instead (#2332).
            match self
                .mapper
                .genome_to_cds_for_transcript(tx_id, tx, &genome_pos)
            {
                Ok(result) => {
                    let projection = TranscriptProjection {
                        transcript_id: tx_id.to_string(),
                        gene_symbol: tx.gene_name.clone(),
                        cds_position: result.variant,
                        mane_status: self.get_mane_status(tx_id),
                        is_canonical: self.canonical.contains(tx_id),
                        mapping_info: result.info,
                        cds_length: tx.cds_length(),
                    };
                    projections.push(projection);
                }
                Err(_) => {
                    // The mapper declined this transcript (no CDS, inverted CDS
                    // bounds, an alignment gap, ...), so it has no `c.`
                    // projection here; skip it. Intronic positions map, and the
                    // overlap query above never yields one whose span misses `pos`.
                    continue;
                }
            }
        }

        // Sort by priority
        self.sort_projections(&mut projections);

        Ok(ProjectionResult {
            source_contig: contig.to_string(),
            source_pos: pos,
            projections,
        })
    }

    /// Project to a specific transcript only.
    ///
    /// Unlike [`project`](Self::project) this does no overlap check, so a
    /// position outside the transcript's span reaches the mapper, which refuses
    /// it with [`FerroError::InvalidCoordinates`] (#2332).
    pub fn project_to_transcript(
        &self,
        _contig: &str,
        pos: u64,
        transcript_id: &str,
    ) -> Result<TranscriptProjection, FerroError> {
        let tx = self
            .mapper
            .cdot()
            .get_transcript(transcript_id)
            .ok_or_else(|| FerroError::ReferenceNotFound {
                id: transcript_id.to_string(),
            })?;

        let genome_pos = GenomePos::new(pos);
        let result = self.mapper.genome_to_cds(transcript_id, &genome_pos)?;

        Ok(TranscriptProjection {
            transcript_id: transcript_id.to_string(),
            gene_symbol: tx.gene_name.clone(),
            cds_position: result.variant,
            mane_status: self.get_mane_status(transcript_id),
            is_canonical: self.canonical.contains(transcript_id),
            mapping_info: result.info,
            cds_length: tx.cds_length(),
        })
    }

    /// Get MANE status for a transcript.
    fn get_mane_status(&self, transcript_id: &str) -> ManeStatus {
        // Strip version for lookup
        let base_id = transcript_id.split('.').next().unwrap_or(transcript_id);

        if self.mane_select.contains(transcript_id) || self.mane_select.contains(base_id) {
            ManeStatus::Select
        } else if self.mane_plus_clinical.contains(transcript_id)
            || self.mane_plus_clinical.contains(base_id)
        {
            ManeStatus::PlusClinical
        } else {
            ManeStatus::None
        }
    }

    /// Sort projections by clinical priority.
    fn sort_projections(&self, projections: &mut [TranscriptProjection]) {
        projections.sort_by(|a, b| {
            // 1. MANE status (Select > PlusClinical > None)
            let mane_cmp = a.mane_status.priority().cmp(&b.mane_status.priority());
            if mane_cmp != Ordering::Equal {
                return mane_cmp;
            }

            // 2. Canonical status
            let canonical_cmp = b.is_canonical.cmp(&a.is_canonical);
            if canonical_cmp != Ordering::Equal {
                return canonical_cmp;
            }

            // 3. Longer CDS preferred
            let len_cmp = b.cds_length.cmp(&a.cds_length);
            if len_cmp != Ordering::Equal {
                return len_cmp;
            }

            // 4. Alphabetical by transcript ID
            a.transcript_id.cmp(&b.transcript_id)
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::cdot::CdotTranscript;
    use crate::reference::Strand;

    #[test]
    fn shared_projector_and_clones_retain_the_original_mapper() {
        let mapper = std::sync::Arc::new(create_test_mapper());
        let projector = Projector::from_shared(std::sync::Arc::clone(&mapper));
        assert!(std::ptr::eq(projector.mapper().cdot(), mapper.as_ref()));
        let cloned = projector.clone();
        assert!(std::ptr::eq(cloned.mapper().cdot(), mapper.as_ref()));
        assert_eq!(
            projector.project("chr1", 1050).unwrap().projections.len(),
            Projector::new(create_test_mapper())
                .project("chr1", 1050)
                .unwrap()
                .projections
                .len()
        );
    }

    fn create_test_mapper() -> CdotMapper {
        let mut cdot = CdotMapper::new();

        // Transcript 1 - "MANE Select"
        let tx1 = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("TESTGENE".to_string()),
            contig: "chr1".to_string(),
            strand: Strand::Plus,
            exons: vec![
                [1000, 1100, 0, 100],
                [2000, 2200, 100, 300],
                [3000, 3150, 300, 450],
            ],
            cds_start: Some(50),
            cds_end: Some(400),
            gene_id: None,
            protein: None,
            exon_cigars: Vec::new(),
        };
        cdot.add_transcript("NM_000001.1".to_string(), tx1);

        // Transcript 2 - different isoform
        let tx2 = CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("TESTGENE".to_string()),
            contig: "chr1".to_string(),
            strand: Strand::Plus,
            exons: vec![[1000, 1150, 0, 150], [2000, 2200, 150, 350]],
            cds_start: Some(50),
            cds_end: Some(300),
            gene_id: None,
            protein: None,
            exon_cigars: Vec::new(),
        };
        cdot.add_transcript("NM_000001.2".to_string(), tx2);

        cdot
    }

    #[test]
    fn test_project_single_position() {
        let cdot = create_test_mapper();
        let projector = Projector::new(cdot);

        let result = projector.project("chr1", 1050).unwrap();

        // Both transcripts should overlap position 1050
        assert!(!result.projections.is_empty());
        assert!(result.projections.len() <= 2);
    }

    #[test]
    fn test_project_with_mane() {
        let cdot = create_test_mapper();
        let projector = Projector::new(cdot).with_mane(vec!["NM_000001.1".to_string()], vec![]);

        let result = projector.project("chr1", 1050).unwrap();

        // MANE Select should be first
        let first = result.best().expect("a best projection");
        assert_eq!(first.mane_status, ManeStatus::Select);
    }

    #[test]
    fn test_project_no_overlap() {
        let cdot = create_test_mapper();
        let projector = Projector::new(cdot);

        let result = projector.project("chr1", 5000).unwrap();

        assert!(result.projections.is_empty());
    }

    #[test]
    fn test_project_to_specific_transcript() {
        let cdot = create_test_mapper();
        let projector = Projector::new(cdot);

        let result = projector
            .project_to_transcript("chr1", 1050, "NM_000001.1")
            .unwrap();

        assert_eq!(result.transcript_id, "NM_000001.1");
        assert_eq!(result.gene_symbol, Some("TESTGENE".to_string()));
    }

    /// #2332: `project_to_transcript` does no overlap check of its own, so a
    /// position in a transcript's flank used to come back as an intron offset
    /// off the terminal exon (`NM_000001.1` g.999 -> `c.-50-1`, g.3150 ->
    /// `c.*350+51`, whose `*350` anchor is the separate #2325). It is now
    /// refused. `project` does not reach the guard for such a position: its
    /// overlap query excludes a transcript whose span misses the position. A
    /// real intron position still projects.
    #[test]
    fn test_project_to_transcript_refuses_a_flanking_position() {
        let projector = Projector::new(create_test_mapper());

        for pos in [999, 3150] {
            let result = projector.project_to_transcript("chr1", pos, "NM_000001.1");
            match result {
                Err(FerroError::InvalidCoordinates { msg }) => assert!(
                    msg.contains("outside the span of"),
                    "g.{pos}: refused, but not by the out-of-span guard: {msg}"
                ),
                other => panic!(
                    "g.{pos} is outside NM_000001.1 and must be refused, got {:?}",
                    other.map(|p| p.to_hgvs_string())
                ),
            }
            assert!(
                projector
                    .mapper()
                    .find_overlapping_transcripts("chr1", pos)
                    .is_empty(),
                "g.{pos}: the overlap query must exclude every transcript"
            );
        }

        let intronic = projector
            .project_to_transcript("chr1", 1500, "NM_000001.1")
            .unwrap();
        assert_eq!(intronic.cds_position.to_string(), "50+401");
        assert!(intronic.mapping_info.is_intronic);
    }

    /// #2332: on a secondary-build contig the overlap query answers with that
    /// build's record. `project` used to map the hit by accession, i.e. against
    /// the primary build's exons, so a GRCh37 position inside the GRCh37 exon
    /// was numbered as an intron offset off the GRCh38 exon; with the span
    /// guard that became a refusal and the transcript vanished from the
    /// fan-out. It must map against the record the query returned.
    #[test]
    fn test_project_maps_a_secondary_build_hit_against_its_own_record() {
        let json = r#"
        {
            "transcripts": {
                "NM_MB.1": {
                    "gene_name": "MB",
                    "genome_builds": {
                        "GRCh37": {
                            "contig": "NC_000001.10",
                            "strand": "+",
                            "exons": [[10000, 10010, 1, 0, 10, "M10"]]
                        },
                        "GRCh38": {
                            "contig": "NC_000001.11",
                            "strand": "+",
                            "exons": [[20000, 20010, 1, 0, 10, "M10"]]
                        }
                    },
                    "start_codon": 0,
                    "stop_codon": 10
                }
            }
        }
        "#;
        let cdot = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh38").unwrap();
        let projector = Projector::new(cdot);
        for (contig, pos) in [("NC_000001.10", 10005), ("NC_000001.11", 20005)] {
            let result = projector.project(contig, pos).unwrap();
            let hgvs: Vec<String> = result
                .projections
                .iter()
                .map(|p| p.to_hgvs_string())
                .collect();
            assert_eq!(hgvs, ["NM_MB.1:c.5"], "{contig}:g.{pos}");
        }
    }

    #[test]
    fn test_mane_status() {
        let cdot = create_test_mapper();
        let projector = Projector::new(cdot).with_mane(
            vec!["NM_000001.1".to_string()],
            vec!["NM_000001.2".to_string()],
        );

        assert_eq!(projector.get_mane_status("NM_000001.1"), ManeStatus::Select);
        assert_eq!(
            projector.get_mane_status("NM_000001.2"),
            ManeStatus::PlusClinical
        );
        assert_eq!(projector.get_mane_status("NM_000099.1"), ManeStatus::None);
    }

    #[test]
    fn test_projection_result_methods() {
        let cdot = create_test_mapper();
        let projector = Projector::new(cdot)
            .with_mane(vec!["NM_000001.1".to_string()], vec![])
            .with_canonical(vec!["NM_000001.1".to_string()]);

        let result = projector.project("chr1", 1050).unwrap();

        // Test is_coding
        assert!(result.is_coding());

        // Test for_gene
        let gene_results = result.for_gene("TESTGENE");
        assert!(!gene_results.is_empty());

        // Test mane_only
        let mane_results = result.mane_only();
        assert!(!mane_results.is_empty());
    }

    #[test]
    fn test_to_hgvs_string() {
        let cdot = create_test_mapper();
        let projector = Projector::new(cdot);

        let result = projector
            .project_to_transcript("chr1", 1050, "NM_000001.1")
            .unwrap();

        assert_eq!(result.to_hgvs_string(), "NM_000001.1:c.1");
    }

    /// Every projection is CDS-relative (`genome_to_cds` declines a transcript
    /// with no CDS), so it renders on the `c.` axis for exonic positions in
    /// each region and for intronic ones. An intron inside the CDS used to
    /// render as `n.`, because the intronic arm clears `in_cds` and sets no
    /// other region flag.
    ///
    /// Introns in the 3'UTR (#2325) and positions outside the transcript span
    /// (#2332) have their own fixes and tests; this pins only the axis.
    #[test]
    fn to_hgvs_string_is_on_the_c_axis_for_exonic_and_intronic_positions() {
        let projector = Projector::new(create_test_mapper());
        // NM_000001.1: exons genome [1000,1100) [2000,2200) [3000,3150) = tx
        // [0,100) [100,300) [300,450); CDS tx [50,400), so c.1 is genome 1050,
        // c.50 is genome 1099 (last base of exon 1) and c.*6 is genome 3105.
        for (pos, expected) in [
            (1050, "NM_000001.1:c.1"),
            (1020, "NM_000001.1:c.-30"),
            (3105, "NM_000001.1:c.*6"),
            // Intron 1 is inside the CDS: its 5' half anchors on exon 1's last
            // base (c.50+N), its 3' half on exon 2's first base (c.51-N).
            (1101, "NM_000001.1:c.50+2"),
            (1500, "NM_000001.1:c.50+401"),
            (1999, "NM_000001.1:c.51-1"),
        ] {
            let projection = projector
                .project_to_transcript("chr1", pos, "NM_000001.1")
                .unwrap_or_else(|e| panic!("genome {pos}: {e}"));
            assert_eq!(projection.to_hgvs_string(), expected, "genome {pos}");
        }
    }

    /// A single-transcript projector over `tx`, registered as `id`.
    fn projector_with(id: &str, tx: CdotTranscript) -> Projector {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(id.to_string(), tx);
        Projector::new(cdot)
    }

    /// A `chr1` transcript with the given strand, exons and CDS (`None` makes
    /// it non-coding).
    fn coding_tx(strand: Strand, exons: Vec<[u64; 4]>, cds: Option<(u64, u64)>) -> CdotTranscript {
        CdotTranscript {
            cds_start_incomplete: false,
            gene_name: Some("TESTGENE".to_string()),
            contig: "chr1".to_string(),
            strand,
            exons,
            cds_start: cds.map(|c| c.0),
            cds_end: cds.map(|c| c.1),
            gene_id: None,
            protein: None,
            exon_cigars: Vec::new(),
        }
    }

    /// An intron inside the 5'UTR and an intron inside the CDS on the minus
    /// strand render on the `c.` axis too, numbered from the flanking exon.
    #[test]
    fn to_hgvs_string_is_on_the_c_axis_for_5utr_and_minus_strand_introns() {
        let plus_exons = vec![
            [1000, 1100, 0, 100],
            [2000, 2200, 100, 300],
            [3000, 3150, 300, 450],
        ];
        // CDS tx [150, 350): exon 1 (tx [0, 100)) is all 5'UTR, so intron 1
        // lies in the 5'UTR. tx 99 is c.-51 and tx 100 is c.-50.
        let utr5 = projector_with(
            "NM_UTR5.1",
            coding_tx(Strand::Plus, plus_exons, Some((150, 350))),
        );
        // Minus strand: exon 1 is genome [3000, 3150) = tx [0, 150) and exon 2
        // genome [2000, 2200) = tx [150, 350). CDS tx [50, 400), so tx 149
        // (genome 3000) is c.100 and tx 150 (genome 2199) is c.101.
        let minus = projector_with(
            "NM_MINUS.1",
            coding_tx(
                Strand::Minus,
                vec![
                    [3000, 3150, 0, 150],
                    [2000, 2200, 150, 350],
                    [1000, 1100, 350, 450],
                ],
                Some((50, 400)),
            ),
        );
        for (projector, id, pos, expected) in [
            (&utr5, "NM_UTR5.1", 1101, "NM_UTR5.1:c.-51+2"),
            (&utr5, "NM_UTR5.1", 1999, "NM_UTR5.1:c.-50-1"),
            (&minus, "NM_MINUS.1", 2999, "NM_MINUS.1:c.100+1"),
            (&minus, "NM_MINUS.1", 2200, "NM_MINUS.1:c.101-1"),
        ] {
            let projection = projector
                .project_to_transcript("chr1", pos, id)
                .unwrap_or_else(|e| panic!("{id} genome {pos}: {e}"));
            assert_eq!(projection.to_hgvs_string(), expected, "{id} genome {pos}");
        }
    }

    /// `to_hgvs_string` always renders `c.` on the premise that no projection
    /// exists for a transcript with no CDS. Pin that premise on both mapping
    /// arms: an exonic and an intronic position on a non-coding transcript are
    /// declined by `project_to_transcript` and left out of `project`.
    #[test]
    fn a_non_coding_transcript_is_never_projected() {
        let projector = projector_with(
            "NR_000001.1",
            coding_tx(
                Strand::Plus,
                vec![[1000, 1100, 0, 100], [2000, 2200, 100, 300]],
                None,
            ),
        );
        for pos in [1050, 1500] {
            match projector.project_to_transcript("chr1", pos, "NR_000001.1") {
                Err(FerroError::InvalidCoordinates { .. }) => {}
                other => panic!("genome {pos}: expected InvalidCoordinates, got {other:?}"),
            }
            let all = projector.project("chr1", pos).unwrap();
            assert!(
                all.projections.is_empty(),
                "genome {pos}: a non-coding transcript must not be projected"
            );
        }
    }
}
