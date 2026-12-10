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

    // Build-aware lookup may materialize a deferred reference from disk.
    let (hgvs_g, hgvs_c, hgvs_p, error) = tokio::task::spawn_blocking(move || {
        convert_vcf_to_hgvs(
            &request.chrom,
            request.pos,
            &request.ref_allele,
            &request.alt,
            &request.build,
            request.transcript.as_deref(),
            state.cdot.as_ref(),
        )
    })
    .await
    .map_err(|e| {
        tracing::error!(error = %e, "VCF to HGVS task failed");
        let error = ServiceError::InternalError("VCF to HGVS task failed".to_string());
        (StatusCode::INTERNAL_SERVER_ERROR, Json(error.to_response()))
    })?;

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
    let (vcf, error) = tokio::task::spawn_blocking(move || match parse_hgvs_for_vcf(&hgvs_str) {
        Ok(variant) => convert_hgvs_to_vcf(
            &variant,
            &build,
            state.cdot.as_ref(),
            state.reference.as_ref(),
        ),
        Err(e) => (None, Some(format!("Failed to parse input: {}", e))),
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

/// Preserve point-NoRef edit intent while retaining all other lenient repairs.
fn parse_hgvs_for_vcf(input: &str) -> Result<crate::hgvs::variant::HgvsVariant, crate::FerroError> {
    use crate::error_handling::{ErrorConfig, ErrorOverride, ErrorType};
    use crate::hgvs::{edit::NaEdit, variant::HgvsVariant};

    let config = || {
        ErrorConfig::lenient()
            .with_override(ErrorType::DelExplicitSeq, ErrorOverride::Accept)
            .with_override(ErrorType::DupExplicitSeq, ErrorOverride::Accept)
    };
    let parsed = crate::hgvs::parser::parse_hgvs_with_config(input, config())?;
    if parsed
        .warnings
        .iter()
        .any(|warning| warning.error_type == ErrorType::OldSubstitutionSyntax)
    {
        // W3003 rewrites even point >X to delinsX. Retain the typed NoRef
        // candidate so exact substitution checks cannot be bypassed by that repair.
        if let Ok(candidate) = crate::hgvs::parser::parse_hgvs_with_config(
            input,
            config().with_override(ErrorType::OldSubstitutionSyntax, ErrorOverride::Accept),
        ) {
            let (edit, point) = match &candidate.result {
                HgvsVariant::Genome(v) => (
                    &v.loc_edit.edit,
                    !v.loc_edit.location.has_complex_boundaries()
                        && v.loc_edit.location.start == v.loc_edit.location.end,
                ),
                HgvsVariant::Cds(v) => (
                    &v.loc_edit.edit,
                    !v.loc_edit.location.has_complex_boundaries()
                        && v.loc_edit.location.start == v.loc_edit.location.end,
                ),
                HgvsVariant::Tx(v) => (
                    &v.loc_edit.edit,
                    !v.loc_edit.location.has_complex_boundaries()
                        && v.loc_edit.location.start == v.loc_edit.location.end,
                ),
                _ => return Ok(parsed.result),
            };
            if point && matches!(edit.inner(), Some(NaEdit::SubstitutionNoRef { .. })) {
                return Ok(candidate.result);
            }
        }
    }
    Ok(parsed.result)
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
    let accession = match resolve_service_contig(chrom, build) {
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
        convert_to_transcript_notation(
            pos,
            ref_allele,
            alt,
            tx_id,
            cdot,
            &variant_type,
            TranscriptPlacement {
                build,
                accession: &accession,
            },
        )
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
    if alt.is_empty() || !crate::vcf::all_vcf_bases(alt) {
        return Err("ALT must contain only literal nucleotide bases (A, C, G, T, N)".to_string());
    }
    // An empty REF is left to the arms below; any other REF names reference
    // bases, so it must be literal before its span or padding is read.
    if !ref_allele.is_empty() && !crate::vcf::all_vcf_bases(ref_allele) {
        return Err("REF must contain only literal nucleotide bases (A, C, G, T, N)".to_string());
    }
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
    } else if pos == 1 && ref_allele.len() > 1 && alt.len() == 1 && ref_allele.ends_with(alt) {
        // At chromosome start VCF may pad a pure deletion with the following base.
        let del_end = ref_end - 1;
        let hgvs = if del_end == pos {
            format!("{}:g.{}del", accession, pos)
        } else {
            format!("{}:g.{}_{}del", accession, pos, del_end)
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
        // Keep the complete replaced REF span, including unpadded position-one delins.
        let hgvs = if pos == ref_end {
            format!("{}:g.{}delins{}", accession, pos, alt)
        } else {
            format!("{}:g.{}_{}delins{}", accession, pos, ref_end, alt)
        };
        Ok((Some(hgvs), VariantType::Delins))
    } else {
        Ok((None, VariantType::Unknown))
    }
}

/// Build and canonical contig already validated for the incoming record.
struct TranscriptPlacement<'a> {
    build: &'a GenomeBuild,
    accession: &'a str,
}

/// Select a transcript without substituting a sibling for an explicit version.
fn service_transcript_on_build<'a>(
    cdot: &'a CdotMapper,
    transcript_id: &str,
    build: &GenomeBuild,
) -> Option<&'a crate::data::cdot::CdotTranscript> {
    let versioned = transcript_id.rsplit_once('.').is_some_and(|(_, version)| {
        !version.is_empty() && version.bytes().all(|byte| byte.is_ascii_digit())
    });
    if versioned {
        cdot.get_transcript_on_build_exact(transcript_id, build.as_str())
    } else {
        cdot.get_transcript_on_build(transcript_id, build.as_str())
    }
}

/// Convert a genomic substitution to transcript (c.) and protein (p.) notation.
fn convert_to_transcript_notation(
    genomic_pos: u64,
    ref_allele: &str,
    alt: &str,
    transcript_id: &str,
    cdot: Option<&Arc<CdotMapper>>,
    variant_type: &VariantType,
    placement: TranscriptPlacement<'_>,
) -> (Option<String>, Option<String>, Option<String>) {
    // The point formatter cannot preserve affected intervals or VCF padding.
    // Retain genomic HGVS rather than manufacture a partial transcript edit.
    if !matches!(variant_type, VariantType::Substitution) {
        return (
            None,
            None,
            Some("Transcript annotation for non-substitution variants is unavailable".to_string()),
        );
    }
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

    let cdot_tx = match service_transcript_on_build(cdot, transcript_id, placement.build) {
        Some(tx) => tx,
        None => {
            return (
                None,
                None,
                Some(format!(
                    "Transcript {} has no alignment on {} in cdot data",
                    transcript_id,
                    placement.build.as_str()
                )),
            );
        }
    };

    if resolve_service_contig(&cdot_tx.contig, placement.build).as_deref()
        != Some(placement.accession)
    {
        return (
            None,
            None,
            Some(format!(
                "Transcript {transcript_id} is not on the requested contig on {}",
                placement.build.as_str()
            )),
        );
    }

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
    let hgvs_c = generate_cds_hgvs(transcript_id, cds_pos.as_ref(), ref_allele, alt);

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

/// Generate substitution c. HGVS notation from a CDS position.
fn generate_cds_hgvs(
    transcript_id: &str,
    cds_pos: Option<&CdsPosition>,
    ref_allele: &str,
    alt: &str,
) -> Option<String> {
    let pos_str = match cds_pos {
        Some(CdsPosition::Cds(base)) => format!("{}", base),
        Some(CdsPosition::FivePrimeUtr(offset)) => format!("-{}", offset),
        Some(CdsPosition::ThreePrimeUtr(offset)) => format!("*{}", offset),
        None => return None, // Can't generate c. without CDS info
    };

    Some(format!("{transcript_id}:c.{pos_str}{ref_allele}>{alt}"))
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
            "HGVS coordinates cannot be represented as a VCF record".to_string(),
        FerroError::ReferenceMismatch { .. } =>
            "Authored reference bases do not match the selected reference".to_string(),
        FerroError::UnsupportedProjection { reason } if reason == UNDEPOSITED_TRANSCRIPT_REFERENCE => {
            reason
        }
        _ => "HGVS description cannot be converted to a single VCF record with the available reference data".to_string(),
    }
}

/// Why an authored transcript REF is declined when the reference has no
/// deposited sequence for the transcript: bases rebuilt from the genome follow
/// the genome, so matching them does not check the transcript's own bases.
const UNDEPOSITED_TRANSCRIPT_REFERENCE: &str = "Authored transcript reference bases cannot be checked: the reference has no deposited sequence for this transcript version";

/// Request-scoped sequence policy for the raw transcript-to-genome projection.
/// Realignment keeps its transcript reads, but every genomic read uses the
/// selected placement's exact accession. Length-based fallbacks remain disabled.
#[derive(Clone)]
struct ExactProjectionReference {
    inner: Arc<dyn crate::reference::ReferenceProvider + Send + Sync>,
    contig: String,
    accession: String,
    transcript: String,
    transcript_source: Option<Arc<crate::reference::Transcript>>,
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

    /// Bound realignment slices before calling providers that may allocate the
    /// entire interval. Retain the refusal like any other integrity failure.
    fn check_read_range(start: u64, end: u64) -> Result<(), crate::FerroError> {
        let length =
            end.checked_sub(start)
                .ok_or_else(|| crate::FerroError::InvalidCoordinates {
                    msg: "Projection reference range is reversed".to_string(),
                })?;
        if length > MAX_VCF_REFERENCE_SPAN {
            return Err(crate::FerroError::ConversionError {
                msg: format!("Projection reference read exceeds the service limit of {MAX_VCF_REFERENCE_SPAN} bases"),
            });
        }
        Ok(())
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
        if id == self.transcript {
            if let Some(source) = &self.transcript_source {
                return Ok(source.clone());
            }
        }
        self.inner.get_transcript(id)
    }

    fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, crate::FerroError> {
        if id == self.transcript {
            let result =
                Self::check_read_range(start, end).and_then(|()| match &self.transcript_source {
                    Some(source) => bound_transcript_sequence(source, start, end),
                    None => self.inner.get_sequence(id, start, end),
                });
            self.observe_read(result, start, end)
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
            Self::check_read_range(start, end).and_then(|()| {
                self.inner
                    .get_genomic_sequence_exact(&self.accession, start, end)
            })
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

/// Bound reference-dependent service records; the public library is unrestricted.
const MAX_VCF_REFERENCE_SPAN: u64 = 1_000_000;

/// Reject oversized genomic intervals before allele reads or response allocation.
fn check_vcf_reference_span(variant: &crate::hgvs::variant::GenomeVariant) -> Result<(), String> {
    let interval = &variant.loc_edit.location;
    let span = interval
        .start
        .inner()
        .zip(interval.end.inner())
        .and_then(|(start, end)| end.base.checked_sub(start.base)?.checked_add(1));
    if span.is_some_and(|span| span > MAX_VCF_REFERENCE_SPAN) {
        return Err(format!(
            "HGVS allele span exceeds the service limit of {MAX_VCF_REFERENCE_SPAN} bases"
        ));
    }
    Ok(())
}

/// Validate genomic-frame SNP claims, or recover the target REF after source validation.
/// An unavailable exact capability remains optional; a present but broken record does not.
fn validate_authored_substitution<P: crate::reference::ReferenceProvider + ?Sized>(
    variant: &mut crate::hgvs::variant::GenomeVariant,
    accession: &str,
    provider: &P,
    source_validated: bool,
) -> Result<(), crate::FerroError> {
    use crate::reference::provider::check_exact_genomic_read;
    let Some(crate::hgvs::edit::NaEdit::Substitution { reference, .. }) =
        variant.loc_edit.edit.inner()
    else {
        return Ok(());
    };
    let authored = reference.to_string();
    let position = variant
        .loc_edit
        .location
        .start
        .inner()
        .map(|position| position.base)
        .ok_or_else(|| crate::FerroError::InvalidCoordinates {
            msg: "Authored substitution has no exact position".to_string(),
        })?;
    let start = position
        .checked_sub(1)
        .ok_or_else(|| crate::FerroError::InvalidCoordinates {
            msg: "Authored substitution position must be positive".to_string(),
        })?;
    match provider
        .get_genomic_sequence_exact(accession, start, position)
        .and_then(|sequence| check_exact_genomic_read(sequence, 1))
    {
        Ok(sequence) => {
            if source_validated {
                use crate::hgvs::edit::{Base, NaEdit};
                let reference = sequence
                    .chars()
                    .next()
                    .and_then(Base::from_char)
                    .ok_or_else(|| crate::FerroError::Io {
                        msg: "Exact substitution reference is not a nucleotide".to_string(),
                    })?;
                // The authored REF was checked in the transcript frame. Recover
                // the target allele here without authenticating it in that frame.
                variant.loc_edit.edit = variant.loc_edit.edit.map_ref(|edit| match edit {
                    NaEdit::Substitution { alternative, .. } => NaEdit::Substitution {
                        reference,
                        alternative: *alternative,
                    },
                    _ => unreachable!("only substitutions materialize a target REF"),
                });
                Ok(())
            } else if sequence.eq_ignore_ascii_case(&authored) {
                Ok(())
            } else {
                Err(crate::FerroError::ReferenceMismatch {
                    location: format!("{accession}:g.{position}"),
                    expected: sequence,
                    found: authored,
                })
            }
        }
        // A REF checked in the transcript frame says nothing about the genome
        // base, which can differ; the VCF REF must then be read.
        Err(error) if source_validated => Err(error),
        Err(error) if ExactProjectionReference::unavailable(&error) => {
            // A successful empty probe proves this record is present: its missing
            // requested base cannot be treated as unavailable optional data.
            match provider
                .get_genomic_sequence_exact(accession, 0, 0)
                .and_then(|sequence| check_exact_genomic_read(sequence, 0))
            {
                Err(missing) if ExactProjectionReference::unavailable(&missing) => Ok(()),
                Err(hard) => Err(hard),
                Ok(_) => Err(error),
            }
        }
        Err(hard) => Err(hard),
    }
}

/// Select source metadata using the request build without inventing a chromosome.
fn lookup_transcript_for_build<P: crate::reference::ReferenceProvider + ?Sized>(
    input: &crate::hgvs::variant::HgvsVariant,
    build: &GenomeBuild,
    provider: &P,
) -> Result<Arc<crate::reference::Transcript>, crate::FerroError> {
    use crate::hgvs::variant::{Accession, HgvsVariant};
    let mut lookup = input.clone();
    let accession = match &mut lookup {
        HgvsVariant::Cds(v) => &mut v.accession,
        HgvsVariant::Tx(v) => &mut v.accession,
        _ => unreachable!("transcript-only lookup"),
    };
    let parent = accession
        .genomic_context
        .get_or_insert_with(|| Box::new(Accession::new("", "", None)));
    if parent.assembly.is_none() && provider.infer_genome_build(parent).is_none() {
        parent.assembly = Some(build.as_str().into());
    }
    provider.get_transcript_for_variant(&lookup)
}

/// An inferred genomic copy or inverse must preserve the complete source span.
struct SourceEquivalence {
    bases: String,
    operation: &'static str,
}

/// Source record pinned to the mapper selection for validation and realignment.
struct BoundTranscriptSource {
    transcript: Arc<crate::reference::Transcript>,
    equivalence: Option<SourceEquivalence>,
    substitution_validated: bool,
}

/// Read only the selected record's embedded sequence, never a fresh alias lookup.
fn bound_transcript_sequence(
    transcript: &crate::reference::Transcript,
    start: u64,
    end: u64,
) -> Result<String, crate::FerroError> {
    use crate::FerroError;
    ExactProjectionReference::check_read_range(start, end)?;
    let sequence = transcript
        .sequence
        .as_ref()
        .ok_or_else(|| FerroError::ReferenceNotFound {
            id: transcript.id.clone(),
        })?;
    let invalid = || FerroError::InvalidCoordinates {
        msg: "Source transcript range is outside the bound sequence".to_string(),
    };
    let start = usize::try_from(start).map_err(|_| invalid())?;
    let end = usize::try_from(end).map_err(|_| invalid())?;
    let bases = sequence.get(start..end).ok_or_else(invalid)?;
    if bases
        .bytes()
        .any(|byte| crate::sequence::complement_base(byte).is_none())
    {
        return Err(FerroError::Io {
            msg: "Bound source transcript contains an unsupported nucleotide byte".to_string(),
        });
    }
    Ok(bases.to_string())
}

/// Validate and consume bounded exonic transcript claims before genomic projection.
/// Bind the selected source through realignment; inferred copies and inverses also
/// require complete source/target equivalence in genomic orientation.
fn prepare_transcript_source_edit<P: crate::reference::ReferenceProvider + ?Sized>(
    input: &mut crate::hgvs::variant::HgvsVariant,
    build: &GenomeBuild,
    provider: &P,
    mapper: &CdotMapper,
    selected: &crate::data::cdot::CdotTranscript,
    provider_selection: Option<Arc<crate::reference::Transcript>>,
) -> Result<Option<BoundTranscriptSource>, crate::FerroError> {
    use crate::hgvs::edit::NaEdit;
    use crate::hgvs::variant::HgvsVariant;
    use crate::reference::provider::check_exact_genomic_read;
    use crate::FerroError;

    let (accession, edit) = match &*input {
        HgvsVariant::Cds(v) => (&v.accession, &v.loc_edit.edit),
        HgvsVariant::Tx(v) => (&v.accession, &v.loc_edit.edit),
        _ => unreachable!("transcript-only source validation"),
    };
    // An explicit genomic parent supplies the reference frame, including introns.
    // Its transformed payload remains subject to the exact genomic builder check.
    if accession.genomic_context.is_some() {
        return Ok(None);
    }
    let Some(source_edit) = edit.inner() else {
        return Ok(None);
    };
    if !matches!(
        source_edit,
        NaEdit::Deletion { .. }
            | NaEdit::Duplication { .. }
            | NaEdit::Delins { .. }
            | NaEdit::Inversion { .. }
            | NaEdit::Substitution { .. }
            | NaEdit::SubstitutionNoRef { .. }
    ) {
        return Ok(None);
    }
    let intronic = match &*input {
        HgvsVariant::Cds(v) => [
            v.loc_edit.location.start.inner(),
            v.loc_edit.location.end.inner(),
        ]
        .into_iter()
        .flatten()
        .any(|position| position.is_intronic()),
        HgvsVariant::Tx(v) => [
            v.loc_edit.location.start.inner(),
            v.loc_edit.location.end.inner(),
        ]
        .into_iter()
        .flatten()
        .any(|position| position.is_intronic()),
        _ => unreachable!("transcript-only source interval"),
    };
    if intronic {
        // Preserve the characterized genomic route for introns. The existing
        // bare deletion-payload and duplication refusals remain distinct.
        return match source_edit {
            NaEdit::Deletion {
                sequence: Some(_), ..
            }
            | NaEdit::Duplication { .. } => Err(FerroError::UnsupportedProjection {
                reason: "Transcript payload requires a bounded, exonic source interval".to_string(),
            }),
            _ => Ok(None),
        };
    }
    let substitution_validated = matches!(source_edit, NaEdit::Substitution { .. });
    let transcript_id = accession.transcript_accession();
    let transcript = match provider_selection {
        Some(transcript) => transcript,
        None => match lookup_transcript_for_build(input, build, provider) {
            Ok(transcript) => transcript,
            Err(error)
                if substitution_validated && ExactProjectionReference::unavailable(&error) =>
            {
                // Metadata-only mappers retain the existing authored-SNP fallback
                // only when exact target access is genuinely unavailable too.
                let target = get_refseq_accession(&selected.contig, build)
                    .unwrap_or_else(|| selected.contig.clone());
                match provider
                    .get_genomic_sequence_exact(&target, 0, 0)
                    .and_then(|sequence| check_exact_genomic_read(sequence, 0))
                {
                    Err(missing) if ExactProjectionReference::unavailable(&missing) => {
                        return Ok(None)
                    }
                    Err(hard) => return Err(hard),
                    Ok(_) => return Err(error),
                }
            }
            Err(error) => return Err(error),
        },
    };
    if accession.version.is_some() && transcript.id != transcript_id {
        return Err(FerroError::UnsupportedProjection {
            reason: "Authored source payload requires the exact transcript version".to_string(),
        });
    }
    let reference_build = match build {
        GenomeBuild::GRCh37 => crate::reference::transcript::GenomeBuild::GRCh37,
        GenomeBuild::GRCh38 => crate::reference::transcript::GenomeBuild::GRCh38,
    };
    let same_selection = mapper
        .get_transcript_on_build_exact(&transcript.id, build.as_str())
        .is_some_and(|candidate| std::ptr::eq(candidate, selected));
    if !same_selection
        || (transcript.genome_build != crate::reference::transcript::GenomeBuild::Unknown
            && transcript.genome_build != reference_build)
        || transcript.strand != selected.strand
        || transcript.cds_start == Some(0)
        || transcript.cds_start.and_then(|start| start.checked_sub(1)) != selected.cds_start
        || transcript.cds_end != selected.cds_end
    {
        return Err(FerroError::UnsupportedProjection {
            reason:
                "Source transcript cannot be bound to the selected version, build, and coding frame"
                    .to_string(),
        });
    }
    // Authored REF bases are checked only against the transcript's deposited
    // sequence. Bases rebuilt from the genome through an alignment follow the
    // genome wherever the transcript differs from it, so matching them would
    // not check the claim.
    let authored_reference = match source_edit {
        NaEdit::Substitution { .. } => true,
        NaEdit::Deletion { sequence, .. }
        | NaEdit::Duplication { sequence, .. }
        | NaEdit::Inversion { sequence, .. } => sequence.is_some(),
        NaEdit::Delins {
            deleted,
            substitution_reference,
            ..
        } => deleted.is_some() || substitution_reference.is_some(),
        _ => false,
    };
    if authored_reference && !provider.has_deposited_transcript_sequence(&transcript.id) {
        return Err(FerroError::UnsupportedProjection {
            reason: UNDEPOSITED_TRANSCRIPT_REFERENCE.to_string(),
        });
    }
    let source_sequence =
        transcript
            .sequence
            .as_deref()
            .ok_or_else(|| FerroError::ReferenceNotFound {
                id: transcript.id.clone(),
            })?;
    // Byte coordinates require a nucleotide-only source, including regions that
    // modeled alignments or exon-local correction reads never visit.
    if source_sequence
        .bytes()
        .any(|byte| crate::sequence::complement_base(byte).is_none())
    {
        return Err(FerroError::Io {
            msg: format!(
                "Bound source transcript '{}' contains an unsupported nucleotide byte",
                transcript.id
            ),
        });
    }
    let invalid = || FerroError::UnsupportedProjection {
        reason: "Transcript payload requires a bounded, exonic source interval".to_string(),
    };
    let (start, end) = match &*input {
        HgvsVariant::Cds(v) => {
            let mapper = crate::convert::mapper::CoordinateMapper::new(&transcript);
            (
                mapper.cds_to_tx(v.loc_edit.location.start.inner().ok_or_else(invalid)?)?,
                mapper.cds_to_tx(v.loc_edit.location.end.inner().ok_or_else(invalid)?)?,
            )
        }
        HgvsVariant::Tx(v) => (
            *v.loc_edit.location.start.inner().ok_or_else(invalid)?,
            *v.loc_edit.location.end.inner().ok_or_else(invalid)?,
        ),
        _ => unreachable!("transcript-only source interval"),
    };
    if start.is_intronic() || end.is_intronic() || start.downstream || end.downstream {
        return Err(invalid());
    }
    let start = u64::try_from(start.base).map_err(|_| invalid())?;
    let end = u64::try_from(end.base).map_err(|_| invalid())?;
    let read_start = start.checked_sub(1).ok_or_else(invalid)?;
    let length = end.checked_sub(read_start).ok_or_else(invalid)?;
    if length == 0 || length > MAX_VCF_REFERENCE_SPAN {
        return Err(invalid());
    }
    let reference = bound_transcript_sequence(&transcript, read_start, end)
        .and_then(|sequence| check_exact_genomic_read(sequence, length))?;
    let validate_sequence = |authored: &str| -> Result<(), FerroError> {
        if !reference.eq_ignore_ascii_case(authored) {
            return Err(FerroError::ReferenceMismatch {
                location: format!("{transcript_id}:n.{start}_{end}"),
                expected: reference.clone(),
                found: authored.to_string(),
            });
        }
        Ok(())
    };
    let validate_length = |count: Option<u64>| -> Result<(), FerroError> {
        if count.is_some_and(|count| count != length) {
            return Err(FerroError::InvalidCoordinates {
                msg: "Authored length does not match the transcript source interval".to_string(),
            });
        }
        Ok(())
    };
    let operation = match source_edit {
        NaEdit::Substitution { reference, .. } => {
            validate_sequence(&reference.to_string())?;
            None
        }
        NaEdit::Deletion { sequence, length }
        | NaEdit::Duplication {
            sequence, length, ..
        }
        | NaEdit::Inversion { sequence, length } => {
            validate_length(*length)?;
            if let Some(sequence) = sequence {
                validate_sequence(&sequence.to_string())?;
            }
            match source_edit {
                NaEdit::Duplication { .. } => Some("duplication"),
                NaEdit::Inversion { .. } => Some("inversion"),
                _ => None,
            }
        }
        NaEdit::Delins {
            deleted,
            deleted_length,
            substitution_reference,
            ..
        } => {
            validate_length(*deleted_length)?;
            for sequence in [deleted.as_ref(), substitution_reference.as_ref()]
                .into_iter()
                .flatten()
            {
                validate_sequence(&sequence.to_string())?;
            }
            None
        }
        NaEdit::SubstitutionNoRef { .. } => None,
        _ => unreachable!("only source-bound edit families are validated"),
    };
    use nom::Parser;
    // Custom accessions require the HGVS separator to delimit their identifier.
    let context = format!("{}:n.", transcript.id);
    let (_, bound_accession) = nom::combinator::all_consuming(nom::sequence::terminated(
        crate::hgvs::parser::accession::parse_accession,
        nom::bytes::complete::tag(":n."),
    ))
    .parse(context.as_str())
    .map_err(|_| invalid())?;
    if bound_accession.transcript_accession() != transcript.id {
        return Err(invalid());
    }
    let edit = match &mut *input {
        HgvsVariant::Cds(v) => {
            v.accession = bound_accession;
            &mut v.loc_edit.edit
        }
        HgvsVariant::Tx(v) => {
            v.accession = bound_accession;
            &mut v.loc_edit.edit
        }
        _ => unreachable!("transcript-only source edit"),
    };
    *edit = edit.map_ref(|edit| match edit {
        NaEdit::Deletion { .. } => NaEdit::Deletion {
            sequence: None,
            length: None,
        },
        NaEdit::Duplication {
            uncertain_extent, ..
        } => NaEdit::Duplication {
            sequence: None,
            length: None,
            uncertain_extent: uncertain_extent.clone(),
        },
        NaEdit::Delins { sequence, .. } => NaEdit::Delins {
            sequence: sequence.clone(),
            deleted: None,
            deleted_length: None,
            substitution_reference: None,
        },
        NaEdit::Inversion { .. } => NaEdit::Inversion {
            sequence: None,
            length: None,
        },
        NaEdit::Substitution { .. } | NaEdit::SubstitutionNoRef { .. } => edit.clone(),
        _ => unreachable!("only source-bound edit families consume claims"),
    });
    let equivalence = if let Some(operation) = operation {
        let bases = match selected.strand {
            crate::reference::Strand::Plus => reference,
            crate::reference::Strand::Minus => crate::sequence::reverse_complement(&reference),
            _ => return Err(invalid()),
        };
        Some(SourceEquivalence { bases, operation })
    } else {
        None
    };
    Ok(Some(BoundTranscriptSource {
        transcript,
        equivalence,
        substitution_validated,
    }))
}

/// Genomic duplication/inversion must operate on the complete oriented source
/// span, not different target bases or an intron absent from that source.
fn validate_projected_source_equivalence<P: crate::reference::ReferenceProvider + ?Sized>(
    genomic: &crate::hgvs::variant::GenomeVariant,
    source: &SourceEquivalence,
    provider: &P,
) -> Result<(), crate::FerroError> {
    use crate::reference::provider::check_exact_genomic_read;
    use crate::FerroError;
    let invalid = || FerroError::UnsupportedProjection {
        reason: format!(
            "Transcript {} is not sequence-equivalent on the genomic reference",
            source.operation
        ),
    };
    let start = genomic
        .loc_edit
        .location
        .start
        .inner()
        .ok_or_else(invalid)?
        .base;
    let end = genomic
        .loc_edit
        .location
        .end
        .inner()
        .ok_or_else(invalid)?
        .base;
    let start = start.checked_sub(1).ok_or_else(invalid)?;
    let length = end.checked_sub(start).ok_or_else(invalid)?;
    if length != source.bases.len() as u64 || length > MAX_VCF_REFERENCE_SPAN {
        return Err(invalid());
    }
    let reference = provider
        .get_genomic_sequence_exact(&genomic.accession.to_string(), start, end)
        .and_then(|sequence| check_exact_genomic_read(sequence, length))?;
    if !reference.eq_ignore_ascii_case(&source.bases) {
        return Err(invalid());
    }
    Ok(())
}

/// Recover VCF alleles using existing reference and projection policies. An empty
/// provider remains intentional: authored substitutions tolerate unavailable exact
/// access, but invalid coordinates and hard/integrity failures are refused.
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
    let mut display_contig = None;
    let mut transcript_source_equivalence = None;
    let mut source_validated_substitution = false;
    let genomic = match variant {
        HgvsVariant::Genome(v) => {
            display_contig = Some(extract_chromosome_from_accession(&v.accession.to_string()));
            let mut genomic = v.clone();
            if let (Some(assembly), Some(chromosome)) = (
                v.accession.assembly.as_deref(),
                v.accession.chromosome.as_deref(),
            ) {
                let assembly = crate::liftover::aliases::normalize_assembly_name(assembly)
                    .ok_or_else(|| "Unsupported genomic assembly for VCF conversion".to_string())?;
                if assembly != build.as_str() {
                    return Err(
                        "Genomic accession does not match the requested genome build".to_string(),
                    );
                }
                let parent = resolve_service_contig(chromosome, build).ok_or_else(|| {
                    "Genomic contig cannot be resolved for VCF conversion".to_string()
                })?;
                let (_, accession) = nom::combinator::all_consuming(parse_accession)
                    .parse(parent.as_str())
                    .map_err(|_| {
                        "Genomic contig cannot be resolved for VCF conversion".to_string()
                    })?;
                genomic.accession = accession;
            }
            HgvsVariant::Genome(genomic)
        }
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
            let mut transcript_id = accession.transcript_accession();
            // Preserve the mapper's build/version/alias metadata. Re-keying a
            // selected record in a fresh mapper would lose those policies.
            let mut provider_selection = None;
            let mapper = if let Some(mapper) = cdot.filter(|mapper| {
                service_transcript_on_build(mapper, &transcript_id, build).is_some()
            }) {
                Arc::clone(mapper)
            } else {
                let tx = lookup_transcript_for_build(&input, build, provider.as_ref())
                    .map_err(vcf_conversion_error)?;
                if tx.genome_build != ReferenceBuild::Unknown && tx.genome_build != reference_build
                {
                    return Err(
                        "Transcript mapping is not available for the requested genome build"
                            .to_string(),
                    );
                }
                provider_selection = Some(tx.clone());
                Arc::new(CdotMapper::from_transcripts_with_build(
                    [tx.as_ref()],
                    build.as_str(),
                ))
            };
            let tx =
                service_transcript_on_build(&mapper, &transcript_id, build).ok_or_else(|| {
                    "Transcript mapping unavailable for HGVS to VCF conversion".to_string()
                })?;
            let source = prepare_transcript_source_edit(
                &mut input,
                build,
                provider.as_ref(),
                &mapper,
                tx,
                provider_selection,
            )
            .map_err(vcf_conversion_error)?;
            let transcript_source = if let Some(source) = source {
                transcript_id = source.transcript.id.clone();
                transcript_source_equivalence = source.equivalence;
                source_validated_substitution = source.substitution_validated;
                Some(source.transcript)
            } else {
                None
            };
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
                    resolve_service_contig(chromosome, build).ok_or_else(|| {
                        "Genomic parent does not match the transcript placement on the requested genome build".to_string()
                    })?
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
            let chromosome_frame = accession
                .genomic_context
                .as_deref()
                .is_some_and(|parent| parent.prefix.as_ref() != "NG" && !parent.is_lrg());
            if chromosome_frame {
                display_contig = Some(tx.contig.clone());
            }
            let projection_reference = ExactProjectionReference {
                inner: provider.clone(),
                contig: tx.contig.clone(),
                accession: parent,
                transcript: transcript_id,
                transcript_source,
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
    let HgvsVariant::Genome(mut genomic) = genomic else {
        return Err("HGVS description does not resolve to a single genomic variant".to_string());
    };
    let exact_accession = genomic.accession.to_string();
    let other_build = match build {
        GenomeBuild::GRCh37 => GenomeBuild::GRCh38,
        GenomeBuild::GRCh38 => GenomeBuild::GRCh37,
    };
    // A shared accession (for example rCRS) names the same sequence on either
    // build. Reject only known other-build identities, before any allele read.
    if genomic.accession.prefix.as_ref() == "NC"
        && resolve_service_contig(&exact_accession, build).is_none()
        && resolve_service_contig(&exact_accession, &other_build).is_some()
    {
        return Err("Genomic accession does not match the requested genome build".to_string());
    }
    if genomic
        .loc_edit
        .edit
        .inner()
        .is_some_and(|edit| edit.is_whole_entity_identity())
    {
        return Err("Whole-entity identity edits are not supported by this endpoint".to_string());
    }
    // Repeat expansion was not supported by this endpoint. Do not introduce
    // count-driven allocations when routing through the more general converter.
    if matches!(
        genomic.loc_edit.edit.inner(),
        Some(crate::hgvs::edit::NaEdit::Repeat { .. })
    ) {
        return Err("Repeat edits are not supported by this endpoint".to_string());
    }
    check_vcf_reference_span(&genomic)?;
    if let Some(source) = transcript_source_equivalence.as_ref() {
        validate_projected_source_equivalence(&genomic, source, provider.as_ref())
            .map_err(vcf_conversion_error)?;
    }
    validate_authored_substitution(
        &mut genomic,
        &exact_accession,
        provider.as_ref(),
        source_validated_substitution,
    )
    .map_err(vcf_conversion_error)?;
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
        chrom: display_contig.unwrap_or_else(|| genomic.accession.to_string()),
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

/// Resolve only recognized build-compatible contigs, including typed labels
/// emitted by reverse conversion. An arbitrary NC prefix is not a build proof.
fn resolve_service_contig(chrom: &str, build: &GenomeBuild) -> Option<String> {
    use crate::reference::transcript::GenomeBuild as ReferenceBuild;
    use nom::Parser;
    let reference_build = match build {
        GenomeBuild::GRCh37 => ReferenceBuild::GRCh37,
        GenomeBuild::GRCh38 => ReferenceBuild::GRCh38,
    };
    let aliases = crate::liftover::aliases::default_human_aliases();
    let resolve = |name: &str| {
        if let Some(accession) = aliases.resolve_to_refseq(name, reference_build) {
            return Some(accession.to_string());
        }
        // Preserve the service's existing numeric/sex/mitochondrial spellings,
        // but do not repeat the legacy helper's permissive prefix stripping.
        let bare = name.strip_prefix("chr").unwrap_or(name);
        if bare.starts_with("chr") {
            return None;
        }
        let accession = get_refseq_accession(bare, build)?;
        aliases
            .resolve_to_refseq(&accession, reference_build)
            .map(str::to_string)
    };
    if let Some(accession) = resolve(chrom) {
        return Some(accession);
    }
    let (_, accession) =
        nom::combinator::all_consuming(crate::hgvs::parser::accession::parse_accession)
            .parse(chrom)
            .ok()?;
    let assembly = accession.assembly.as_deref()?;
    if crate::liftover::aliases::normalize_assembly_name(assembly) != Some(build.as_str()) {
        return None;
    }
    resolve(accession.chromosome.as_deref()?)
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
    fn projection_read_limit_is_retained_across_clones_and_later_reads() {
        use crate::reference::ReferenceProvider;
        struct NoReads;
        impl ReferenceProvider for NoReads {
            fn get_transcript(
                &self,
                _: &str,
            ) -> Result<Arc<crate::reference::Transcript>, crate::FerroError> {
                unreachable!()
            }
            fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, crate::FerroError> {
                panic!("oversized read reached provider")
            }
            fn get_genomic_sequence_exact(
                &self,
                _: &str,
                _: u64,
                _: u64,
            ) -> Result<String, crate::FerroError> {
                panic!("oversized exact read reached provider")
            }
        }
        assert!(ExactProjectionReference::check_read_range(0, MAX_VCF_REFERENCE_SPAN).is_ok());
        let provider = ExactProjectionReference {
            inner: Arc::new(NoReads),
            contig: "chr1".into(),
            accession: "NC_000001.11".into(),
            transcript: "NM_LARGE.1".into(),
            transcript_source: None,
            read_failure: Arc::new(std::sync::Mutex::new(None)),
        };
        let clone = provider.clone();
        assert!(matches!(
            clone.get_sequence("NM_LARGE.1", 0, MAX_VCF_REFERENCE_SPAN + 1),
            Err(crate::FerroError::ConversionError { .. })
        ));
        assert!(matches!(
            provider.get_genomic_sequence_exact("NC_000001.11", 0, MAX_VCF_REFERENCE_SPAN + 1),
            Err(crate::FerroError::ConversionError { .. })
        ));
        assert!(provider.observe_read(Ok("A".into()), 0, 1).is_ok());
        assert!(matches!(
            provider.check_projection_reads(true),
            Err(crate::FerroError::ConversionError { .. })
        ));
    }

    #[test]
    fn strict_service_resolver_preserves_the_legacy_standard_alias_vocabulary() {
        for build in [GenomeBuild::GRCh37, GenomeBuild::GRCh38] {
            let mut names: Vec<String> = (1..=24)
                .chain(std::iter::once(12920))
                .flat_map(|n| [n.to_string(), format!("chr{n}")])
                .collect();
            names.extend(
                [
                    "X",
                    "Y",
                    "M",
                    "MT",
                    "chrX",
                    "chrY",
                    "chrM",
                    "chrMT",
                    "01",
                    "chr01",
                    "+1",
                    "chr+1",
                    "00023",
                    "chr00023",
                    "+12920",
                    "chr+12920",
                ]
                .map(str::to_string),
            );
            for name in names {
                let previous = get_refseq_accession(&name, &build);
                assert!(
                    previous.is_some(),
                    "vocabulary fixture must be supported: {name}"
                );
                assert_eq!(
                    resolve_service_contig(&name, &build),
                    previous,
                    "{build:?} {name}"
                );
            }
            for name in [
                "chrchr1",
                "chrchrX",
                "chrchrMT",
                "25",
                "chr25",
                "NC_999999.1",
                "NC_000001.9",
            ] {
                assert!(
                    resolve_service_contig(name, &build).is_none(),
                    "{build:?} {name}"
                );
            }
        }
    }

    #[test]
    fn service_vcf_reference_span_limit_is_inclusive() {
        for (span, accepted) in [
            (MAX_VCF_REFERENCE_SPAN, true),
            (MAX_VCF_REFERENCE_SPAN + 1, false),
        ] {
            let variant = crate::parse_hgvs(&format!("NC_000001.11:g.2_{}del", span + 1)).unwrap();
            let crate::hgvs::variant::HgvsVariant::Genome(variant) = variant else {
                unreachable!()
            };
            assert_eq!(check_vcf_reference_span(&variant).is_ok(), accepted);
        }
    }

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
                    transcript_source: None,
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
            TranscriptPlacement {
                build: &GenomeBuild::GRCh38,
                accession: "NC_000001.11",
            },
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
            TranscriptPlacement {
                build: &GenomeBuild::GRCh38,
                accession: "NC_000001.11",
            },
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
            TranscriptPlacement {
                build: &GenomeBuild::GRCh38,
                accession: "NC_000001.11",
            },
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
            TranscriptPlacement {
                build: &GenomeBuild::GRCh38,
                accession: "NC_000001.11",
            },
        );
        assert!(err.is_none(), "unexpected error: {err:?}");
        assert_eq!(p.as_deref(), Some("ENST00000367770.5:p.2"));
    }
}
