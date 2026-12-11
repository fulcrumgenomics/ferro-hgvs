//! VCF conversion endpoints - bidirectional VCF ↔ HGVS conversion

use axum::{extract::State, http::StatusCode, response::Json};
use std::sync::Arc;
use std::time::Instant;

use crate::data::cdot::{CdotMapper, CdsPosition};
#[cfg(test)]
use crate::reference::Strand;
use crate::service::{
    server::AppState,
    types::{
        ErrorResponse, GenomeBuild, HgvsToVcfRequest, HgvsToVcfResponse, ServiceError, VcfRecord,
        VcfToHgvsRequest, VcfToHgvsResponse,
    },
    validation::validate_hgvs,
};

/// Convert VCF record to HGVS notation
///
/// This endpoint converts a VCF-style variant representation (CHROM, POS, REF, ALT)
/// to HGVS notation. Optionally provide a transcript for c. notation.
pub async fn vcf_to_hgvs(
    State(state): State<AppState>,
    Json(request): Json<VcfToHgvsRequest>,
) -> Result<Json<VcfToHgvsResponse>, (StatusCode, Json<ErrorResponse>)> {
    let start = Instant::now();

    // Validate inputs
    if request.ref_allele.is_empty() {
        let error = ServiceError::BadRequest("ref allele cannot be empty".to_string());
        return Err((
            StatusCode::from_u16(error.status_code()).unwrap_or(StatusCode::INTERNAL_SERVER_ERROR),
            Json(error.to_response()),
        ));
    }
    if request.alt.is_empty() {
        let error = ServiceError::BadRequest("alt allele cannot be empty".to_string());
        return Err((
            StatusCode::from_u16(error.status_code()).unwrap_or(StatusCode::INTERNAL_SERVER_ERROR),
            Json(error.to_response()),
        ));
    }

    let vcf = VcfRecord {
        chrom: request.chrom.clone(),
        pos: request.pos,
        ref_allele: request.ref_allele.clone(),
        alt: request.alt.clone(),
        build: request.build.as_str().to_string(),
    };

    // Convert VCF to HGVS
    let (hgvs_g, hgvs_c, hgvs_p, error) = convert_vcf_to_hgvs(
        &request.chrom,
        request.pos,
        &request.ref_allele,
        &request.alt,
        &request.build,
        request.transcript.as_deref(),
        state.cdot.as_ref(),
    );

    let elapsed_ms = start.elapsed().as_millis() as u64;

    Ok(Json(VcfToHgvsResponse {
        vcf,
        hgvs_g,
        hgvs_c,
        hgvs_p,
        error,
        processing_time_ms: elapsed_ms,
    }))
}

/// Convert HGVS notation to VCF record
///
/// This endpoint converts an HGVS variant to VCF-style representation.
pub async fn hgvs_to_vcf(
    State(state): State<AppState>,
    Json(request): Json<HgvsToVcfRequest>,
) -> Result<Json<HgvsToVcfResponse>, (StatusCode, Json<ErrorResponse>)> {
    let start = Instant::now();

    // Validate input HGVS
    if let Err(validation_error) = validate_hgvs(&request.hgvs) {
        let error = ServiceError::InvalidHgvs(validation_error.to_string());
        return Err((
            StatusCode::from_u16(error.status_code()).unwrap_or(StatusCode::INTERNAL_SERVER_ERROR),
            Json(error.to_response()),
        ));
    }

    let hgvs_str = request.hgvs.clone();
    let build = request.build;
    // Parsing, transcript lookup, projection and reference reads all run off the
    // async executor. Provider errors are never returned verbatim to clients.
    let (vcf, error) = tokio::task::spawn_blocking(move || {
        match crate::hgvs::parser::parse_hgvs_lenient(&hgvs_str) {
            Ok(result) => convert_hgvs_to_vcf(
                &result.result,
                &build,
                state.cdot.as_ref(),
                state.reference.as_ref(),
            ),
            Err(e) => (None, Some(format!("Failed to parse input: {}", e))),
        }
    })
    .await
    .map_err(|e| {
        tracing::error!(error = %e, "HGVS to VCF task failed");
        let error = ServiceError::InternalError("HGVS to VCF task failed".to_string());
        (StatusCode::INTERNAL_SERVER_ERROR, Json(error.to_response()))
    })?;

    Ok(Json(HgvsToVcfResponse {
        input: request.hgvs,
        vcf,
        error,
        processing_time_ms: start.elapsed().as_millis() as u64,
    }))
}

/// Convert VCF fields to HGVS notation
fn convert_vcf_to_hgvs(
    chrom: &str,
    pos: u64,
    ref_allele: &str,
    alt: &str,
    build: &GenomeBuild,
    transcript: Option<&str>,
    cdot: Option<&Arc<CdotMapper>>,
) -> (
    Option<String>,
    Option<String>,
    Option<String>,
    Option<String>,
) {
    // Get RefSeq accession for the chromosome
    let accession = match get_refseq_accession(chrom, build) {
        Some(acc) => acc,
        None => {
            return (
                None,
                None,
                None,
                Some(format!("Unknown chromosome: {}", chrom)),
            );
        }
    };

    // Determine variant type and generate genomic HGVS
    let (hgvs_g, variant_type) = match generate_genomic_hgvs(&accession, pos, ref_allele, alt) {
        Ok(generated) => generated,
        Err(msg) => return (None, None, None, Some(msg)),
    };

    // c. and p. notation require transcript mapping
    let (hgvs_c, hgvs_p, tx_error) = if let Some(tx_id) = transcript {
        convert_to_transcript_notation(pos, ref_allele, alt, tx_id, cdot, &variant_type)
    } else {
        (None, None, None)
    };

    // Combine errors
    let error = if transcript.is_some() && hgvs_c.is_none() && tx_error.is_some() {
        tx_error
    } else {
        None
    };

    (hgvs_g, hgvs_c, hgvs_p, error)
}

/// Variant type for internal use
#[derive(Debug, Clone)]
enum VariantType {
    Substitution,
    Deletion,
    Insertion,
    Delins,
    Unknown,
}

/// Generate genomic HGVS notation from VCF fields
///
/// Returns `Err` with a message for the response's `error` field when the
/// description would need a position past `u64::MAX` (#2296): a REF whose last
/// base is past it, or an insertion at `pos = u64::MAX`, whose right flank is.
/// The REF end is checked once, before the arms, so every arm that consumes
/// the REF span refuses an unrepresentable one the same way.
fn generate_genomic_hgvs(
    accession: &str,
    pos: u64,
    ref_allele: &str,
    alt: &str,
) -> Result<(Option<String>, VariantType), String> {
    // The last REF base, `pos + len(REF) - 1`. An empty REF has no last base
    // and is left to the arms below.
    let ref_end = match ref_allele.len() as u64 {
        0 => pos,
        len => pos.checked_add(len - 1).ok_or_else(|| {
            format!(
                "POS {pos} with a {len}-base REF ends past the largest representable position ({})",
                u64::MAX
            )
        })?,
    };
    if ref_allele.len() == 1 && alt.len() == 1 && ref_allele != alt {
        // Simple substitution
        let hgvs = format!("{}:g.{}{}>{}", accession, pos, ref_allele, alt);
        Ok((Some(hgvs), VariantType::Substitution))
    } else if ref_allele.len() > alt.len() && alt.len() == 1 && ref_allele.starts_with(alt) {
        // Deletion (VCF style with padding base). REF has at least two bases,
        // so `pos + 1 <= ref_end` and cannot overflow.
        let del_start = pos + 1;
        let del_end = ref_end;
        let hgvs = if del_start == del_end {
            format!("{}:g.{}del", accession, del_start)
        } else {
            format!("{}:g.{}_{}del", accession, del_start, del_end)
        };
        Ok((Some(hgvs), VariantType::Deletion))
    } else if alt.len() > ref_allele.len() && ref_allele.len() == 1 && alt.starts_with(ref_allele) {
        // Insertion (VCF style with padding base), between POS and the base after it.
        let inserted = &alt[1..];
        let right_flank = pos.checked_add(1).ok_or_else(|| {
            format!(
                "An insertion after POS {pos} needs the base after it, which is past the largest representable position ({})",
                u64::MAX
            )
        })?;
        let hgvs = format!("{}:g.{}_{}ins{}", accession, pos, right_flank, inserted);
        Ok((Some(hgvs), VariantType::Insertion))
    } else if ref_allele != alt {
        // Delins. This emits a single-position span at `pos` whatever the REF
        // length, and does not trim a shared anchor base; that is #2303.
        let hgvs = format!("{}:g.{}delins{}", accession, pos, alt);
        Ok((Some(hgvs), VariantType::Delins))
    } else {
        Ok((None, VariantType::Unknown))
    }
}

/// Convert genomic position to transcript (c.) and protein (p.) notation
fn convert_to_transcript_notation(
    genomic_pos: u64,
    ref_allele: &str,
    alt: &str,
    transcript_id: &str,
    cdot: Option<&Arc<CdotMapper>>,
    variant_type: &VariantType,
) -> (Option<String>, Option<String>, Option<String>) {
    // Need cdot data for transcript lookups
    let cdot = match cdot {
        Some(c) => c,
        None => {
            return (
                None,
                None,
                Some(
                    "Transcript mapping requires cdot data. Configure 'data.cdot_path' in settings."
                        .to_string(),
                ),
            );
        }
    };

    // Get the transcript
    let cdot_tx = match cdot.get_transcript(transcript_id) {
        Some(tx) => tx,
        None => {
            return (
                None,
                None,
                Some(format!(
                    "Transcript {} not found in cdot data",
                    transcript_id
                )),
            );
        }
    };

    // Try to convert genomic position to transcript position
    let tx_pos = match cdot_tx.genome_to_tx(genomic_pos) {
        Some(pos) => pos,
        None => {
            return (
                None,
                None,
                Some(format!(
                    "Genomic position {} not found in transcript {} exons",
                    genomic_pos, transcript_id
                )),
            );
        }
    };

    // Convert to CDS position if available
    let cds_pos = cdot_tx.tx_to_cds(tx_pos);

    // Generate c. notation
    let hgvs_c = generate_cds_hgvs(
        transcript_id,
        cds_pos.as_ref(),
        variant_type,
        ref_allele,
        alt,
    );

    // Generate p. notation for coding variants (if applicable)
    let hgvs_p = match &cds_pos {
        Some(CdsPosition::Cds(base)) if *base > 0 => {
            // Calculate protein position: (cds_pos - 1) / 3 + 1
            let prot_position = ((*base - 1) / 3 + 1) as u64;
            // Reaching this arm already proves the variant is in the CDS:
            // `tx_to_cds` returns `Some(CdsPosition::Cds(_))` only for a
            // transcript that has CDS bounds (`cds_start`/`cds_end` present) and
            // a position inside them. A non-coding transcript (no `cds_start`)
            // yields `None` and falls through to the `_ => None` arm below, so no
            // prefix gate is needed to suppress its `p.`.
            //
            // Protein accession: the authoritative cdot value if present, else
            // the transcript accession itself. We do NOT infer `NP_*`/`XP_*`
            // from `NM_*`/`XM_*` by preserving the number — RefSeq does not
            // guarantee the NM and NP numbers match, so that is frequently
            // wrong (#808). Emitting unconditionally here also keeps the `p.`
            // for coding `ENST_`/custom transcripts that have CDS bounds but no
            // authoritative `cdot.protein`.
            let prot_acc = cdot_tx
                .protein
                .clone()
                .unwrap_or_else(|| transcript_id.to_string());
            Some(format!("{}:p.{}", prot_acc, prot_position))
        }
        _ => None, // UTR, intronic, or non-coding (no CDS) variant
    };

    (hgvs_c, hgvs_p, None)
}

/// Generate c. HGVS notation from CDS position
fn generate_cds_hgvs(
    transcript_id: &str,
    cds_pos: Option<&CdsPosition>,
    variant_type: &VariantType,
    ref_allele: &str,
    alt: &str,
) -> Option<String> {
    let pos_str = match cds_pos {
        Some(CdsPosition::Cds(base)) => format!("{}", base),
        Some(CdsPosition::FivePrimeUtr(offset)) => format!("-{}", offset),
        Some(CdsPosition::ThreePrimeUtr(offset)) => format!("*{}", offset),
        None => return None, // Can't generate c. without CDS info
    };

    let edit_str = match variant_type {
        VariantType::Substitution => {
            format!("{}>{}", ref_allele, alt)
        }
        VariantType::Deletion => "del".to_string(),
        VariantType::Insertion => {
            let inserted = if alt.len() > 1 { &alt[1..] } else { alt };
            format!("ins{}", inserted)
        }
        VariantType::Delins => format!("delins{}", alt),
        VariantType::Unknown => return None,
    };

    Some(format!("{}:c.{}{}", transcript_id, pos_str, edit_str))
}

/// Convert through the library's genomic record builder, projecting c./n. edits
/// first so both interval endpoints and the edit are in genomic strand order.
fn convert_hgvs_to_vcf(
    variant: &crate::hgvs::variant::HgvsVariant,
    build: &GenomeBuild,
    cdot: Option<&Arc<CdotMapper>>,
    reference: Option<&Arc<dyn crate::reference::ReferenceProvider + Send + Sync>>,
) -> (Option<VcfRecord>, Option<String>) {
    match reference_backed_vcf(variant, build, cdot, reference) {
        Ok(record) => (Some(record), None),
        Err(error) => (None, Some(error)),
    }
}

/// Keep provider diagnostics (which can contain server paths) in server logs.
fn vcf_conversion_error(error: crate::error::FerroError) -> String {
    use crate::error::FerroError;
    tracing::debug!(error = %error, "HGVS to VCF conversion declined");
    match error {
        FerroError::ReferenceNotFound { .. }
        | FerroError::GenomicReferenceNotAvailable { .. }
        | FerroError::Io { .. } =>
            "Reference sequence or transcript unavailable for HGVS to VCF conversion".to_string(),
        FerroError::InvalidCoordinates { .. } =>
            "HGVS coordinates cannot be represented as a VCF record (including a missing preceding anchor at chromosome start)".to_string(),
        _ => "HGVS description cannot be converted to a single VCF record with the available reference data".to_string(),
    }
}

/// Request-scoped sequence policy for the raw transcript-to-genome projection.
/// Realignment keeps its transcript reads, but every genomic read uses the
/// selected placement's exact accession. Length-based fallbacks remain disabled.
#[derive(Clone)]
struct ExactProjectionReference {
    inner: Arc<dyn crate::reference::ReferenceProvider + Send + Sync>,
    contig: String,
    accession: String,
    transcript: String,
    read_failure: Arc<std::sync::Mutex<Option<crate::FerroError>>>,
}

impl ExactProjectionReference {
    fn unavailable(error: &crate::FerroError) -> bool {
        matches!(
            error,
            crate::FerroError::ReferenceNotFound { .. }
                | crate::FerroError::GenomicReferenceNotAvailable { .. }
        )
    }

    /// Optional realignment swallows provider errors. Retain them across provider
    /// clones so the service checks integrity before using the mapped coordinate.
    fn observe_read(
        &self,
        result: Result<String, crate::FerroError>,
        start: u64,
        end: u64,
    ) -> Result<String, crate::FerroError> {
        let result = end
            .checked_sub(start)
            .ok_or_else(|| crate::FerroError::InvalidCoordinates {
                msg: "Projection reference range is reversed".to_string(),
            })
            .and_then(|expected| {
                result.and_then(|sequence| {
                    crate::reference::provider::check_exact_genomic_read(sequence, expected)
                })
            });
        if let Err(error) = &result {
            let mut failure = self
                .read_failure
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            // A later missing-data error must not erase a hard/integrity error.
            if failure.as_ref().is_none_or(Self::unavailable) {
                *failure = Some(error.clone());
            }
        }
        result
    }

    fn check_projection_reads(&self, authored_substitution: bool) -> Result<(), crate::FerroError> {
        let failure = self
            .read_failure
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .clone();
        let Some(error) = failure else {
            return Ok(());
        };
        if authored_substitution && Self::unavailable(&error) {
            // Empty exact ranges are supported even at record boundaries. A
            // refusal here means exact access is unavailable (not necessarily
            // physical absence). A present exact record with missing exon data
            // must refuse, even though its smaller allele reads could succeed.
            match self.inner.get_genomic_sequence_exact(&self.accession, 0, 0) {
                Err(unavailable) if Self::unavailable(&unavailable) => return Ok(()),
                Err(other) => return Err(other),
                Ok(_) => {}
            }
        }
        Err(error)
    }
}

impl crate::reference::ReferenceProvider for ExactProjectionReference {
    fn get_transcript(
        &self,
        id: &str,
    ) -> Result<Arc<crate::reference::Transcript>, crate::FerroError> {
        self.inner.get_transcript(id)
    }

    fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, crate::FerroError> {
        if id == self.transcript {
            self.observe_read(self.inner.get_sequence(id, start, end), start, end)
        } else {
            self.get_genomic_sequence(id, start, end)
        }
    }

    fn get_genomic_sequence(
        &self,
        contig: &str,
        start: u64,
        end: u64,
    ) -> Result<String, crate::FerroError> {
        let result = if contig != self.contig && contig != self.accession {
            Err(crate::FerroError::GenomicReferenceNotAvailable {
                contig: contig.to_string(),
                start,
                end,
            })
        } else {
            self.inner
                .get_genomic_sequence_exact(&self.accession, start, end)
        };
        self.observe_read(result, start, end)
    }

    fn get_genomic_sequence_exact(
        &self,
        accession: &str,
        start: u64,
        end: u64,
    ) -> Result<String, crate::FerroError> {
        self.get_genomic_sequence(accession, start, end)
    }

    fn has_genomic_data(&self) -> bool {
        // The exact API is independent of the legacy capability flag.
        true
    }

    fn has_transcript_version_exact(&self, id: &str) -> bool {
        self.inner.has_transcript_version_exact(id)
    }

    fn genomic_placement(
        &self,
        parent: &crate::hgvs::variant::Accession,
    ) -> Option<crate::reference::GenomicPlacement> {
        self.inner.genomic_placement(parent)
    }

    fn genomic_placement_on_build(
        &self,
        parent: &crate::hgvs::variant::Accession,
        build: Option<&str>,
    ) -> Option<crate::reference::GenomicPlacement> {
        self.inner.genomic_placement_on_build(parent, build)
    }

    fn infer_genome_build(
        &self,
        accession: &crate::hgvs::variant::Accession,
    ) -> Option<&'static str> {
        self.inner.infer_genome_build(accession)
    }
}

/// Recover VCF alleles using existing reference and projection policies. An empty
/// provider is intentional: the library still accepts authored substitutions but
/// refuses any edit whose reference bases or anchor must be fetched.
fn reference_backed_vcf(
    variant: &crate::hgvs::variant::HgvsVariant,
    build: &GenomeBuild,
    cdot: Option<&Arc<CdotMapper>>,
    reference: Option<&Arc<dyn crate::reference::ReferenceProvider + Send + Sync>>,
) -> Result<VcfRecord, String> {
    use crate::data::projection::Projector;
    use crate::hgvs::parser::accession::parse_accession;
    use crate::hgvs::variant::HgvsVariant;
    use crate::project::VariantProjector;
    use crate::reference::mock::JsonProvider;
    use crate::reference::transcript::GenomeBuild as ReferenceBuild;
    use crate::reference::ReferenceProvider;
    use nom::Parser;

    let provider: Arc<dyn ReferenceProvider + Send + Sync> = reference
        .cloned()
        .unwrap_or_else(|| Arc::new(JsonProvider::new()));
    let reference_build = match build {
        GenomeBuild::GRCh37 => ReferenceBuild::GRCh37,
        GenomeBuild::GRCh38 => ReferenceBuild::GRCh38,
    };
    let genomic = match variant {
        HgvsVariant::Genome(_) => variant.clone(),
        HgvsVariant::Cds(_) | HgvsVariant::Tx(_) => {
            let mut input = variant.clone();
            let accession = match &mut input {
                HgvsVariant::Cds(v) => &mut v.accession,
                HgvsVariant::Tx(v) => &mut v.accession,
                _ => unreachable!("c./n. branch"),
            };
            // Provider-only lookup must see the authored build before selecting
            // a transcript, not a primary-build fallback for an assembly alias.
            if let Some(parent) = accession.genomic_context.as_deref_mut() {
                if let Some(assembly) = parent
                    .assembly
                    .as_deref()
                    .and_then(crate::liftover::aliases::normalize_assembly_name)
                {
                    parent.assembly = Some(assembly.into());
                }
            }
            let transcript_id = accession.transcript_accession();
            // Preserve the mapper's build/version/alias metadata. Re-keying a
            // selected record in a fresh mapper would lose those policies.
            let mapper = if let Some(mapper) = cdot.filter(|mapper| {
                mapper
                    .get_transcript_on_build(&transcript_id, build.as_str())
                    .is_some()
            }) {
                Arc::clone(mapper)
            } else {
                let tx = provider
                    .get_transcript_for_variant(&input)
                    .map_err(vcf_conversion_error)?;
                if tx.genome_build != ReferenceBuild::Unknown && tx.genome_build != reference_build
                {
                    return Err(
                        "Transcript mapping is not available for the requested genome build"
                            .to_string(),
                    );
                }
                Arc::new(CdotMapper::from_transcripts_with_build(
                    [tx.as_ref()],
                    build.as_str(),
                ))
            };
            let tx = mapper
                .get_transcript_on_build(&transcript_id, build.as_str())
                .ok_or_else(|| {
                    "Transcript mapping unavailable for HGVS to VCF conversion".to_string()
                })?;
            // The endpoint already selects a genome build, so a bare transcript
            // can use its cdot placement as the projector's explicit parent.
            let parent =
                get_refseq_accession(&tx.contig, build).unwrap_or_else(|| tx.contig.clone());
            let accession = match &mut input {
                HgvsVariant::Cds(v) => &mut v.accession,
                HgvsVariant::Tx(v) => &mut v.accession,
                _ => unreachable!("c./n. branch"),
            };
            let resolve_chromosome_parent = accession
                .genomic_context
                .as_deref()
                .is_none_or(|parent| parent.is_assembly_ref());
            if let Some(authored_parent) = accession.genomic_context.as_deref() {
                let chromosome = if let (Some(assembly), Some(chromosome)) = (
                    authored_parent.assembly.as_deref(),
                    authored_parent.chromosome.as_deref(),
                ) {
                    if crate::liftover::aliases::normalize_assembly_name(assembly)
                        != Some(build.as_str())
                    {
                        return Err("Genomic parent does not match the transcript placement on the requested genome build".to_string());
                    }
                    chromosome.to_string()
                } else if authored_parent.prefix.as_ref() == "NG" || authored_parent.is_lrg() {
                    provider
                        .genomic_placement_on_build(authored_parent, Some(build.as_str()))
                        .map(|placement| placement.nc.to_string())
                        .ok_or_else(|| {
                            "Genomic parent placement unavailable for the requested genome build"
                                .to_string()
                        })?
                } else {
                    authored_parent.to_string()
                };
                if !crate::liftover::aliases::default_human_aliases().are_equivalent(
                    &chromosome,
                    &parent,
                    reference_build,
                ) {
                    return Err("Genomic parent does not match the transcript placement on the requested genome build".to_string());
                }
            }
            if resolve_chromosome_parent {
                // Assembly/chromosome expressions identify the selected record,
                // but are not literal FASTA keys. Keep NG/LRG parents in their
                // own frames; only lower typed chromosome parents to the NC key.
                let (_, parent) = nom::combinator::all_consuming(parse_accession)
                    .parse(parent.as_str())
                    .map_err(|_| {
                        "Transcript contig cannot be resolved for VCF conversion".to_string()
                    })?;
                accession.genomic_context = Some(Box::new(parent));
            }
            let projection_reference = ExactProjectionReference {
                inner: provider.clone(),
                contig: tx.contig.clone(),
                accession: parent,
                transcript: transcript_id,
                read_failure: Arc::new(std::sync::Mutex::new(None)),
            };
            let projected =
                VariantProjector::new(Projector::from_shared(mapper), projection_reference.clone())
                    .with_assembly(Some(build.as_str()))
                    .without_length_dependent_projection()
                    .project_to_genomic(&input);
            let authored_substitution = match &input {
                HgvsVariant::Cds(v) => v.loc_edit.edit.inner(),
                HgvsVariant::Tx(v) => v.loc_edit.edit.inner(),
                _ => None,
            }
            .is_some_and(|edit| matches!(edit, crate::hgvs::edit::NaEdit::Substitution { .. }));
            projection_reference
                .check_projection_reads(authored_substitution)
                .map_err(vcf_conversion_error)?;
            projected.map_err(vcf_conversion_error)?
        }
        _ => {
            return Err("VCF conversion is only supported for g., c., and n. variants".to_string())
        }
    };
    let HgvsVariant::Genome(genomic) = genomic else {
        return Err("HGVS description does not resolve to a single genomic variant".to_string());
    };
    // Repeat expansion was not supported by this endpoint. Do not introduce
    // count-driven allocations when routing through the more general converter.
    if matches!(
        genomic.loc_edit.edit.inner(),
        Some(crate::hgvs::edit::NaEdit::Repeat { .. })
    ) {
        return Err("Repeat edits are not supported by this endpoint".to_string());
    }
    let record = crate::vcf::genomic_hgvs_to_vcf_with_reference(
        &genomic,
        provider.as_ref(),
        reference_build,
    )
    .map_err(vcf_conversion_error)?
    .record;
    // The existing response has one ALT field and no INFO fields: do not drop
    // additional alleles or structural metadata from a library result.
    if record.alternate.len() != 1 || record.alternate[0].starts_with('<') {
        return Err(
            "HGVS description requires VCF fields not supported by this endpoint".to_string(),
        );
    }
    Ok(VcfRecord {
        // Preserve the service's existing contig labels; reference lookup still
        // follows the library's accession policy (handled separately in #2344).
        chrom: extract_chromosome_from_accession(&genomic.accession.to_string()),
        pos: record.pos,
        ref_allele: record.reference,
        alt: record
            .alternate
            .into_iter()
            .next()
            .expect("one ALT checked above"),
        build: build.as_str().to_string(),
    })
}

/// Get RefSeq accession for a chromosome and build
fn get_refseq_accession(chrom: &str, build: &GenomeBuild) -> Option<String> {
    let chrom_normalized = chrom.trim_start_matches("chr");
    let chrom_num = chrom_normalized
        .parse::<u32>()
        .ok()
        .or(match chrom_normalized {
            "X" => Some(23),
            "Y" => Some(24),
            "M" | "MT" => Some(12920),
            _ => None,
        })?;

    let version = match build {
        GenomeBuild::GRCh37 => match chrom_num {
            1 => "10",
            2 => "11",
            3 => "11",
            4 => "11",
            5 => "9",
            6 => "11",
            7 => "13",
            8 => "10",
            9 => "11",
            10 => "10",
            11 => "9",
            12 => "11",
            13 => "10",
            14 => "8",
            15 => "9",
            16 => "9",
            17 => "10",
            18 => "9",
            19 => "9",
            20 => "10",
            21 => "8",
            22 => "10",
            23 => "10",
            24 => "9",
            12920 => "1",
            _ => return None,
        },
        GenomeBuild::GRCh38 => match chrom_num {
            1 => "11",
            2 => "12",
            3 => "12",
            4 => "12",
            5 => "10",
            6 => "12",
            7 => "14",
            8 => "11",
            9 => "12",
            10 => "11",
            11 => "10",
            12 => "12",
            13 => "11",
            14 => "9",
            15 => "10",
            16 => "10",
            17 => "11",
            18 => "10",
            19 => "10",
            20 => "11",
            21 => "9",
            22 => "11",
            23 => "11",
            24 => "10",
            12920 => "1",
            _ => return None,
        },
    };

    if chrom_num == 12920 {
        Some(format!("NC_012920.{}", version))
    } else {
        Some(format!("NC_{:06}.{}", chrom_num, version))
    }
}

/// Extract the UCSC chromosome name from a RefSeq accession.
///
/// Resolves the primary-assembly `NC_` → UCSC mapping through the shared,
/// build-aware [`ContigAliases`](crate::liftover::aliases::ContigAliases)
/// reverse table rather than a hand-rolled accession ladder, so the forward and
/// reverse directions share one source of truth. Accessions the table does not
/// describe are returned unchanged.
fn extract_chromosome_from_accession(accession: &str) -> String {
    crate::liftover::aliases::default_human_aliases()
        .refseq_to_ucsc(accession)
        .map(|ucsc| ucsc.to_string())
        .unwrap_or_else(|| accession.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::cdot::CdotTranscript;
    use crate::hgvs::edit::{Base, NaEdit};
    use crate::hgvs::interval::TxInterval;
    use crate::hgvs::location::TxPos;
    use crate::hgvs::variant::LocEdit;

    #[test]
    fn projection_read_failures_survive_clones_successes_and_later_missing_data() {
        use crate::FerroError;
        for hard_first in [true, false] {
            for short in [true, false] {
                let provider = ExactProjectionReference {
                    inner: Arc::new(crate::reference::mock::JsonProvider::new()),
                    contig: "chr1".into(),
                    accession: "NC_000001.11".into(),
                    transcript: "NM_TEST.1".into(),
                    read_failure: Arc::new(std::sync::Mutex::new(None)),
                };
                let cloned = provider.clone();
                let hard = if short {
                    Ok("A".into())
                } else {
                    Err(FerroError::Io {
                        msg: "read failed".into(),
                    })
                };
                let missing = Err(FerroError::ReferenceNotFound {
                    id: "NM_TEST.1".into(),
                });
                let (first, second) = if hard_first {
                    (hard, missing)
                } else {
                    (missing, hard)
                };
                assert!(provider.observe_read(first, 0, 11).is_err());
                assert!(cloned.observe_read(second, 0, 11).is_err());
                assert_eq!(
                    provider.observe_read(Ok("A".repeat(11)), 0, 11).unwrap(),
                    "A".repeat(11)
                );
                assert!(matches!(
                    cloned.check_projection_reads(true),
                    Err(FerroError::Io { .. })
                ));
                assert!(matches!(
                    provider.check_projection_reads(false),
                    Err(FerroError::Io { .. })
                ));
            }
        }
    }

    /// One 9-base exon at genome 1000..1009, so every `n.` base in range maps
    /// to a genomic coordinate and a divergence cannot be an artifact of the
    /// exon walk declining.
    fn single_exon_mapper() -> Arc<CdotMapper> {
        let mut cdot = CdotMapper::new();
        cdot.add_transcript(
            "NM_TEST.1".to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TESTGENE".to_string()),
                contig: "chr1".to_string(),
                strand: Strand::Plus,
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: Some("NP_TEST.1".to_string()),
                exon_cigars: Vec::new(),
            },
        );
        Arc::new(cdot)
    }

    /// The second drop route, at the handler seam: `n.5` and `n.*5` are
    /// different nucleotides, so the VCF record emitted for them must not be
    /// the same.
    ///
    /// Before the fix this read `base` alone, so both sides emitted a record at
    /// the genomic coordinate of in-transcript base 5 — a *collapse*, and one
    /// that leaves the wrong `POS` in a VCF with no diagnostic. Asserted as a
    /// divergence rather than against a pinned message so it cannot be
    /// satisfied by a wording change.
    #[test]
    fn n_to_vcf_does_not_emit_a_downstream_position_as_its_in_transcript_twin() {
        let cdot = single_exon_mapper();
        let edit = || NaEdit::Substitution {
            reference: Base::C,
            alternative: Base::A,
        };
        let convert = |pos: TxPos| {
            convert_hgvs_to_vcf(
                &crate::hgvs::variant::HgvsVariant::Tx(crate::hgvs::variant::TxVariant {
                    accession: crate::hgvs::variant::Accession::new("NM", "TEST", Some(1)),
                    gene_symbol: None,
                    loc_edit: LocEdit::new(TxInterval::point(pos), edit()),
                }),
                &GenomeBuild::GRCh38,
                Some(&cdot),
                None,
            )
        };

        let (plain, plain_err) = convert(TxPos::new(5));
        let (downstream, downstream_err) = convert(TxPos::downstream(5));

        assert!(
            plain.is_some() && plain_err.is_none(),
            "control: a plain in-transcript n.5 must still emit a record, \
             got {plain:?} / {plain_err:?}"
        );
        assert_ne!(
            plain.map(|r| r.pos),
            downstream.as_ref().map(|r| r.pos),
            "n.5 and n.*5 are different nucleotides and must not emit the same POS"
        );
        assert!(
            downstream.is_none(),
            "n.*5 names a nucleotide past the transcript's last base and has no \
             genomic position; the handler emitted {downstream:?} instead of refusing"
        );
        assert!(
            downstream_err.is_some(),
            "the decline must include a client-safe diagnostic"
        );
    }

    #[test]
    fn test_get_refseq_accession_grch38() {
        assert_eq!(
            get_refseq_accession("chr7", &GenomeBuild::GRCh38),
            Some("NC_000007.14".to_string())
        );
        assert_eq!(
            get_refseq_accession("7", &GenomeBuild::GRCh38),
            Some("NC_000007.14".to_string())
        );
        assert_eq!(
            get_refseq_accession("chrX", &GenomeBuild::GRCh38),
            Some("NC_000023.11".to_string())
        );
    }

    #[test]
    fn test_get_refseq_accession_grch37() {
        assert_eq!(
            get_refseq_accession("chr7", &GenomeBuild::GRCh37),
            Some("NC_000007.13".to_string())
        );
        assert_eq!(
            get_refseq_accession("chr1", &GenomeBuild::GRCh37),
            Some("NC_000001.10".to_string())
        );
    }

    #[test]
    fn test_extract_chromosome_from_accession() {
        assert_eq!(extract_chromosome_from_accession("NC_000007.14"), "chr7");
        assert_eq!(extract_chromosome_from_accession("NC_000001.11"), "chr1");
        assert_eq!(extract_chromosome_from_accession("NC_000023.11"), "chrX");
        assert_eq!(extract_chromosome_from_accession("NC_000024.10"), "chrY");
        assert_eq!(extract_chromosome_from_accession("NC_012920.1"), "chrM");
    }

    #[test]
    fn test_extract_chromosome_from_accession_unmapped_passthrough() {
        // An accession the shared alias table does not know is returned
        // unchanged rather than being coerced to a fabricated chrN.
        assert_eq!(
            extract_chromosome_from_accession("NC_000025.11"),
            "NC_000025.11"
        );
        assert_eq!(
            extract_chromosome_from_accession("NW_009646201.1"),
            "NW_009646201.1"
        );
    }

    #[test]
    fn test_generate_genomic_hgvs_substitution() {
        let (hgvs, var_type) =
            generate_genomic_hgvs("NC_000007.14", 117559593, "G", "A").expect("in range");
        assert_eq!(hgvs, Some("NC_000007.14:g.117559593G>A".to_string()));
        assert!(matches!(var_type, VariantType::Substitution));
    }

    #[test]
    fn test_generate_genomic_hgvs_deletion() {
        let (hgvs, var_type) =
            generate_genomic_hgvs("NC_000007.14", 117559592, "AG", "A").expect("in range");
        assert_eq!(hgvs, Some("NC_000007.14:g.117559593del".to_string()));
        assert!(matches!(var_type, VariantType::Deletion));
    }

    #[test]
    fn test_generate_genomic_hgvs_multi_deletion() {
        let (hgvs, var_type) =
            generate_genomic_hgvs("NC_000007.14", 117559592, "AGT", "A").expect("in range");
        assert_eq!(
            hgvs,
            Some("NC_000007.14:g.117559593_117559594del".to_string())
        );
        assert!(matches!(var_type, VariantType::Deletion));
    }

    #[test]
    fn test_generate_genomic_hgvs_insertion() {
        let (hgvs, var_type) =
            generate_genomic_hgvs("NC_000007.14", 117559593, "G", "GA").expect("in range");
        assert_eq!(
            hgvs,
            Some("NC_000007.14:g.117559593_117559594insA".to_string())
        );
        assert!(matches!(var_type, VariantType::Insertion));
    }

    /// A multi-base REF or an insertion at `pos = u64::MAX` needs a position
    /// past `u64::MAX`; it must be refused with a message, not panic (#2296).
    /// This includes the delins arm, which never added to `pos` but whose REF
    /// span is just as unrepresentable. A substitution there needs no arithmetic
    /// and still converts.
    #[test]
    fn test_generate_genomic_hgvs_refuses_overflow_at_u64_max() {
        const PAST_MAX: &str = "past the largest representable position";
        for (reference, alt) in [("AG", "A"), ("AGT", "A"), ("G", "GA"), ("AT", "GC")] {
            let err = generate_genomic_hgvs("NC_000007.14", u64::MAX, reference, alt)
                .expect_err("a position past u64::MAX must be refused");
            assert!(err.contains(PAST_MAX), "{reference}>{alt}: {err}");
        }
        let (hgvs, _) = generate_genomic_hgvs("NC_000007.14", u64::MAX, "G", "A")
            .expect("a substitution at u64::MAX needs no arithmetic");
        assert_eq!(hgvs, Some(format!("NC_000007.14:g.{}G>A", u64::MAX)));

        // One below u64::MAX: only a REF ending past u64::MAX is refused, and
        // the last positions that still fit are emitted exactly.
        let below = u64::MAX - 1;
        let err = generate_genomic_hgvs("NC_000007.14", below, "AGT", "A")
            .expect_err("a 3-base REF at u64::MAX - 1 ends past u64::MAX");
        assert!(err.contains(PAST_MAX), "AGT>A: {err}");
        let (hgvs, _) = generate_genomic_hgvs("NC_000007.14", below, "AG", "A")
            .expect("a 2-base REF at u64::MAX - 1 ends at u64::MAX");
        assert_eq!(
            hgvs.as_deref(),
            Some("NC_000007.14:g.18446744073709551615del")
        );
        let (hgvs, _) = generate_genomic_hgvs("NC_000007.14", below, "G", "GA")
            .expect("the insertion's right flank is u64::MAX");
        assert_eq!(
            hgvs.as_deref(),
            Some("NC_000007.14:g.18446744073709551614_18446744073709551615insA")
        );

        // The refusal reaches the response's `error` field.
        let (hgvs_g, hgvs_c, hgvs_p, error) = convert_vcf_to_hgvs(
            "chr7",
            u64::MAX,
            "AG",
            "A",
            &GenomeBuild::GRCh38,
            None,
            None,
        );
        assert_eq!((hgvs_g, hgvs_c, hgvs_p), (None, None, None));
        assert!(error.is_some_and(|e| e.contains(PAST_MAX)));
    }

    #[test]
    fn test_unknown_chromosome() {
        assert_eq!(get_refseq_accession("chrW", &GenomeBuild::GRCh38), None);
        assert_eq!(get_refseq_accession("unknown", &GenomeBuild::GRCh37), None);
    }

    #[test]
    fn test_vcf_to_hgvs_without_cdot() {
        // Without cdot, should still produce g. notation but not c./p.
        let (hgvs_g, hgvs_c, hgvs_p, error) = convert_vcf_to_hgvs(
            "chr7",
            117559593,
            "G",
            "A",
            &GenomeBuild::GRCh38,
            Some("NM_000249.4"),
            None,
        );

        assert!(hgvs_g.is_some());
        assert_eq!(hgvs_g.unwrap(), "NC_000007.14:g.117559593G>A");
        assert!(hgvs_c.is_none());
        assert!(hgvs_p.is_none());
        assert!(error.is_some());
        assert!(error.unwrap().contains("cdot"));
    }

    /// Build a single-transcript cdot mapper on a `chr1`-style contig with the
    /// canonical projector test layout: genome [1000, 1009) (0-based excl) /
    /// tx [0, 9), CDS = whole transcript. `protein` is the authoritative
    /// protein accession or `None`. With this layout genome position 1003
    /// maps to CDS base 4 (protein codon 2).
    #[cfg(test)]
    fn coding_cdot(tx_id: &str, contig: &str, protein: Option<&str>) -> Arc<CdotMapper> {
        use crate::data::cdot::CdotTranscript;
        use crate::reference::Strand;
        let mut mapper = CdotMapper::new();
        mapper.add_transcript(
            tx_id.to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TESTGENE".to_string()),
                contig: contig.to_string(),
                strand: Strand::Plus,
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: Some(0),
                cds_end: Some(9),
                gene_id: None,
                protein: protein.map(str::to_string),
                exon_cigars: Vec::new(),
            },
        );
        Arc::new(mapper)
    }

    /// Build a CdotMapper for a non-coding transcript: same exon span as
    /// `coding_cdot` but with NO CDS bounds (`cds_start`/`cds_end` are `None`).
    /// `tx_to_cds` returns `None` for such a transcript, so no `p.` is produced —
    /// modeling "non-coding" by the absence of a CDS rather than by accession
    /// prefix (#808).
    fn noncoding_cdot(tx_id: &str, contig: &str) -> Arc<CdotMapper> {
        use crate::data::cdot::CdotTranscript;
        use crate::reference::Strand;
        let mut mapper = CdotMapper::new();
        mapper.add_transcript(
            tx_id.to_string(),
            CdotTranscript {
                cds_start_incomplete: false,
                gene_name: Some("TESTGENE".to_string()),
                contig: contig.to_string(),
                strand: Strand::Plus,
                exons: vec![[1000, 1009, 0, 9]],
                cds_start: None,
                cds_end: None,
                gene_id: None,
                protein: None,
                exon_cigars: Vec::new(),
            },
        );
        Arc::new(mapper)
    }

    #[test]
    fn vcf_convert_p_prefers_authoritative_protein() {
        // When cdot carries the authoritative protein accession, the p. uses
        // it (here NP_000068.1, whose number differs from the NM_).
        let cdot = coding_cdot("NM_000077.4", "chr1", Some("NP_000068.1"));
        let (_c, p, err) = convert_to_transcript_notation(
            1003,
            "C",
            "A",
            "NM_000077.4",
            Some(&cdot),
            &VariantType::Substitution,
        );
        assert!(err.is_none(), "unexpected error: {err:?}");
        assert_eq!(p.as_deref(), Some("NP_000068.1:p.2"));
    }

    #[test]
    fn vcf_convert_p_coding_nm_without_protein_uses_transcript_id_not_inferred_np() {
        // #808: a coding NM_ transcript with no authoritative protein must
        // still emit a p. (it is coding), keyed off the transcript id — NOT a
        // fabricated number-preserving NP_. The old prefix-proxy gate would
        // have emitted NP_000077.4; the rework must not.
        let cdot = coding_cdot("NM_000077.4", "chr1", None);
        let (_c, p, err) = convert_to_transcript_notation(
            1003,
            "C",
            "A",
            "NM_000077.4",
            Some(&cdot),
            &VariantType::Substitution,
        );
        assert!(err.is_none(), "unexpected error: {err:?}");
        assert_eq!(p.as_deref(), Some("NM_000077.4:p.2"));
        assert!(
            !p.as_deref().unwrap().starts_with("NP_"),
            "must not fabricate an NP_: {p:?}"
        );
    }

    #[test]
    fn vcf_convert_p_noncoding_transcript_without_cds_drops_p() {
        // A non-coding transcript — modeled by the ABSENCE of CDS bounds, not by
        // an accession prefix — has no protein product. `tx_to_cds` returns
        // `None`, so no `p.` is emitted. The NR_ accession here is incidental;
        // the suppression is driven by the missing CDS, which is the correct
        // signal (#808).
        let cdot = noncoding_cdot("NR_000077.4", "chr1");
        let (_c, p, err) = convert_to_transcript_notation(
            1003,
            "C",
            "A",
            "NR_000077.4",
            Some(&cdot),
            &VariantType::Substitution,
        );
        assert!(err.is_none(), "unexpected error: {err:?}");
        assert!(
            p.is_none(),
            "transcript without CDS bounds must not emit a p.: {p:?}"
        );
    }

    #[test]
    fn vcf_convert_p_coding_non_nm_transcript_without_protein_emits_p() {
        // A coding transcript whose accession is NOT an NM_/XM_ RefSeq mRNA
        // (e.g. an Ensembl ENST_ or a custom id) but which HAS CDS bounds and no
        // authoritative `cdot.protein` must still emit a `p.`, keyed off the
        // transcript id. The old NM_/XM_ prefix gate wrongly dropped this valid
        // coding `p.` (#808); removing the gate restores it.
        let cdot = coding_cdot("ENST00000367770.5", "chr1", None);
        let (_c, p, err) = convert_to_transcript_notation(
            1003,
            "C",
            "A",
            "ENST00000367770.5",
            Some(&cdot),
            &VariantType::Substitution,
        );
        assert!(err.is_none(), "unexpected error: {err:?}");
        assert_eq!(p.as_deref(), Some("ENST00000367770.5:p.2"));
    }
}
