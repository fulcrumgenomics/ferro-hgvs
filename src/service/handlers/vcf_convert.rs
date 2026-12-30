//! VCF conversion endpoints - bidirectional VCF ↔ HGVS conversion

use axum::{extract::State, http::StatusCode, response::Json};
use std::sync::Arc;
use std::time::Instant;

use crate::data::cdot::{CdotMapper, CdotTranscript, CigarOp};
use crate::data::projection::Projector;
use crate::error_handling::ErrorConfig;
use crate::hgvs::bare_transcript_introns::names_intronic_position;
use crate::hgvs::edit::NaEdit;
use crate::hgvs::variant::{CdsVariant, GenomeVariant, HgvsVariant};
use crate::normalize::{NormalizeConfig, Normalizer, ShuffleDirection};
use crate::project::accession::parse_accession;
use crate::project::VariantProjector;
use crate::reference::mock::JsonProvider;
use crate::reference::transcript::GenomeBuild as LibGenomeBuild;
use crate::reference::{ReferenceProvider, Strand, Transcript};
use crate::service::{
    server::AppState,
    types::{
        ErrorResponse, GenomeBuild, HgvsToVcfRequest, HgvsToVcfResponse, ServiceError, VcfRecord,
        VcfToHgvsRequest, VcfToHgvsResponse,
    },
    validation::validate_hgvs,
};
use crate::vcf::{genomic_loc_edit, VcfRecord as LibVcfRecord, VcfToHgvsConverter};

/// Convert VCF record to HGVS notation
///
/// This endpoint converts a VCF-style variant representation (CHROM, POS, REF, ALT)
/// to HGVS notation. Optionally provide a transcript for c. notation.
///
/// `error` explains a description that is absent, and can be set alongside the
/// descriptions that are present (for example `hgvs_g` and `hgvs_c` with no
/// `hgvs_p`); clients should use every description in the response.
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

    // Convert VCF to HGVS. The work grows with the allele lengths and the
    // transcript's exon count, and a build-aware lookup may materialize a
    // deferred reference from disk, so it runs off the async executor, as
    // parsing does in `hgvs_to_vcf`.
    let cdot = state.cdot.clone();
    let reference = state.reference.clone();
    let (hgvs_g, hgvs_c, hgvs_p, error) = tokio::task::spawn_blocking(move || {
        convert_vcf_to_hgvs(
            &request.chrom,
            request.pos,
            &request.ref_allele,
            &request.alt,
            &request.build,
            request.transcript.as_deref(),
            ForwardReferences {
                cdot: cdot.as_deref(),
                sequence: reference.as_deref(),
            },
        )
    })
    .await
    .map_err(super::blocking_task_error)?;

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
    .map_err(super::blocking_task_error)?;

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

/// The optional data a VCF-to-HGVS conversion reads: cdot for transcript
/// notation, and the reference for checking an insertion's right flank and
/// for the transcript-side reads.
#[derive(Clone, Copy, Default)]
struct ForwardReferences<'a> {
    cdot: Option<&'a CdotMapper>,
    sequence: Option<&'a (dyn ReferenceProvider + Send + Sync)>,
}

/// Convert VCF fields to HGVS notation
///
/// The g. edit and interval come from the library's VCF edit builder (the one
/// behind [`crate::vcf::vcf_to_genomic_hgvs`]), named with this service's own
/// contig table. The c. comes from [`VcfToHgvsConverter`] on a [`Transcript`]
/// built from the cdot record; see [`convert_to_transcript_notation`].
///
/// A record the library refuses (a reserved or symbolic ALT such as `*` or
/// `<DEL>`, more than one ALT, a non-nucleotide base, a position that would
/// overflow) comes back with no g. and the reason in the error.
///
/// An insertion after the last base of a contig the configured reference
/// holds has no right flank, so its g. is the replaced REF span instead.
fn convert_vcf_to_hgvs(
    chrom: &str,
    pos: u64,
    ref_allele: &str,
    alt: &str,
    build: &GenomeBuild,
    transcript: Option<&str>,
    references: ForwardReferences<'_>,
) -> (
    Option<String>,
    Option<String>,
    Option<String>,
    Option<String>,
) {
    // The service names the genomic reference from its own contig vocabulary
    // (which accepts `M` and `chrMT`, unlike the library's alias table alone),
    // plus the build's own accessions and the typed labels reverse conversion
    // emits.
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

    // The request carries one ALT. A VCF-style list would otherwise reach the
    // edit builder as one allele and be refused for its comma, after the
    // builder had trimmed a base the alleles share.
    if alt.contains(',') {
        return (
            None,
            None,
            None,
            Some(format!(
                "ALT '{alt}' lists more than one allele; send one ALT per request"
            )),
        );
    }

    // A non-empty REF names reference bases, so it must be literal before the
    // builder matches any padding against it (a chromosome-start deletion is
    // padded with the base after it).
    if !ref_allele.is_empty() && !crate::vcf::all_vcf_bases(ref_allele) {
        return (
            None,
            None,
            None,
            Some("REF must contain only literal nucleotide bases (A, C, G, T, N)".to_string()),
        );
    }

    // The edit and interval are the ones `vcf_to_genomic_hgvs` builds.
    let loc_edit = match genomic_loc_edit(chrom, pos, ref_allele, alt) {
        Ok(loc_edit) => loc_edit,
        Err(e) => return (None, None, None, Some(e.to_string())),
    };
    let span = (
        loc_edit.location.start.inner().map(|p| p.base),
        loc_edit.location.end.inner().map(|p| p.base),
    );
    // An insertion needs a base on each side. When the configured reference
    // shows the contig ends at its left flank, keep the replaced REF span
    // instead, which the reverse conversion accepts on the same reference.
    // Without a readable contig the right flank cannot be checked, and the
    // insertion is kept.
    let past_contig_end = matches!(loc_edit.edit.inner(), Some(NaEdit::Insertion { .. }))
        && span.0.is_some_and(|flank| {
            references
                .sequence
                .is_some_and(|provider| contig_ends_at(provider, &accession, flank))
        });
    let hgvs_g = if past_contig_end {
        // The insertion was built from this REF, so its last base is
        // representable.
        let ref_end = pos + (ref_allele.len() as u64).saturating_sub(1);
        if ref_end == pos {
            format!("{accession}:g.{pos}delins{alt}")
        } else {
            format!("{accession}:g.{pos}_{ref_end}delins{alt}")
        }
    } else {
        GenomeVariant {
            accession: parse_accession(&accession),
            gene_symbol: None,
            loc_edit,
        }
        .to_string()
    };

    // c. and p. notation require transcript mapping
    let (hgvs_c, hgvs_p, tx_error) = match (transcript, span) {
        (Some(tx_id), (Some(start), Some(end))) => {
            let record = LibVcfRecord::new(
                accession.clone(),
                pos,
                ref_allele.to_string(),
                vec![alt.to_string()],
            )
            .with_genome_build(build.library_build());
            let request = TranscriptRequest {
                record: &record,
                accession: &accession,
                build,
                span: (start, end),
                reference: references.sequence,
            };
            convert_to_transcript_notation(&request, tx_id, references.cdot)
        }
        (Some(tx_id), _) => (
            None,
            None,
            Some(format!(
                "The g. interval of this record has no plain position to map onto {tx_id}"
            )),
        ),
        (None, _) => (None, None, None),
    };

    (Some(hgvs_g), hgvs_c, hgvs_p, tx_error)
}

/// A VCF record to describe on a transcript, with what the g. side already
/// worked out for it.
struct TranscriptRequest<'a> {
    /// The record, holding exactly one ALT.
    record: &'a LibVcfRecord,
    /// The service's RefSeq accession for the record's contig.
    accession: &'a str,
    /// The record's genome build.
    build: &'a GenomeBuild,
    /// First and last base of the record's g. interval (the two flanks for an
    /// insertion).
    span: (u64, u64),
    reference: Option<&'a (dyn ReferenceProvider + Send + Sync)>,
}

/// Whether `id` names a version: any dotted identifier, including one with a
/// suffix after its version (`NM_000088.3`, `ENST00000000001.1_PAR_Y`). cdot's
/// version fallback strips at the first dot, so a suffixed ID must be exact.
fn has_version(id: &str) -> bool {
    id.contains('.')
}

/// The 1-based transcript positions of the converted variant's two ends, when
/// the converter described it on c. or n. with both ends exonic, and whether
/// the edit is an insertion (whose ends are its two flanks).
fn exonic_transcript_ends(
    variant: &HgvsVariant,
    transcript: &Transcript,
) -> Option<(i64, i64, bool)> {
    let is_insertion = |edit: Option<&NaEdit>| matches!(edit, Some(NaEdit::Insertion { .. }));
    match variant {
        HgvsVariant::Cds(v) => {
            let start = v.loc_edit.location.start.inner()?;
            let end = v.loc_edit.location.end.inner()?;
            if start.offset.is_some() || end.offset.is_some() {
                return None;
            }
            let mapper = crate::convert::CoordinateMapper::new(transcript);
            let before = mapper.cds_to_tx(start).ok()?;
            let after = mapper.cds_to_tx(end).ok()?;
            Some((
                before.base,
                after.base,
                is_insertion(v.loc_edit.edit.inner()),
            ))
        }
        HgvsVariant::Tx(v) => {
            let start = v.loc_edit.location.start.inner()?;
            let end = v.loc_edit.location.end.inner()?;
            if start.offset.is_some() || end.offset.is_some() || start.downstream || end.downstream
            {
                return None;
            }
            Some((start.base, end.base, is_insertion(v.loc_edit.edit.inner())))
        }
        _ => None,
    }
}

/// How many of the genome bases in `span` (1-based, inclusive, either order)
/// lie in one of `transcript`'s exons. Intronic bases have no transcript base.
fn exonic_genome_bases(transcript: &Transcript, span: (u64, u64)) -> u64 {
    let (lo, hi) = (span.0.min(span.1), span.0.max(span.1));
    transcript
        .exons
        .iter()
        .filter_map(|exon| {
            let start = exon.genomic_start?.max(lo);
            let end = exon.genomic_end?.min(hi);
            (start <= end).then(|| end - start + 1)
        })
        .sum()
}

/// Whether the converted edit names exactly the record's genome bases, so its
/// transcript interval must be as long as the record's g. span. A duplication
/// (an insertion on the genome) and an insertion are checked separately or not
/// at all.
fn names_record_bases(variant: &HgvsVariant) -> bool {
    let edit = match variant {
        HgvsVariant::Cds(v) => v.loc_edit.edit.inner(),
        HgvsVariant::Tx(v) => v.loc_edit.edit.inner(),
        _ => None,
    };
    matches!(
        edit,
        Some(
            NaEdit::Substitution { .. }
                | NaEdit::Deletion { .. }
                | NaEdit::Delins { .. }
                | NaEdit::Inversion { .. }
                | NaEdit::Identity { .. }
        )
    )
}

/// The RefSeq accession of a cdot contig name under `build`: an `NC_`
/// accession as is, a chromosome name through the service's contig table.
fn cdot_contig_accession(contig: &str, build: &GenomeBuild) -> Option<String> {
    if contig.starts_with("NC_") {
        Some(contig.to_string())
    } else {
        get_refseq_accession(contig, build)
    }
}

/// The index of a gapped exon: a CIGAR with an insertion or deletion, or
/// genome and transcript spans of different lengths. `span` restricts the
/// search to overlapping exons; `None` checks the whole alignment.
fn gapped_exon(tx: &CdotTranscript, span: Option<(u64, u64)>) -> Option<usize> {
    tx.exons.iter().enumerate().position(|(i, e)| {
        // `e[1]` is exclusive.
        let overlaps = span.is_none_or(|(start, end)| start < e[1] && end >= e[0]);
        let cigar_gap = tx
            .exon_cigars
            .get(i)
            .and_then(Option::as_ref)
            .is_some_and(|ops| ops.iter().any(|op| !matches!(op, CigarOp::Match(_))));
        let span_differs = e[1].saturating_sub(e[0]) != e[3].saturating_sub(e[2]);
        overlaps && (cigar_gap || span_differs)
    })
}

/// A [`Transcript`] for [`VcfToHgvsConverter`] from a cdot record.
///
/// Only the coordinate tables are carried: cdot holds no sequence, and the
/// converter needs none. The exon table and CDS bounds are cdot's flat ones,
/// read by [`CdotTranscript::flat_coordinates`] as the FASTA-backed
/// `MultiFastaProvider` path reads them. The converter maps a position by its
/// offset into the exon and does not apply the exon CIGARs, so the caller
/// refuses records on gapped exons and intronic output on gapped alignments.
///
/// `None` when the record's coordinates have no 1-based value
/// ([`CdotTranscript::flat_coordinates`]).
fn transcript_from_cdot(
    id: &str,
    tx: &CdotTranscript,
    build: LibGenomeBuild,
) -> Option<Transcript> {
    let flat = tx.flat_coordinates()?;
    Some(Transcript {
        id: id.to_string(),
        // The service names the c. reference without a gene selector.
        gene_symbol: None,
        strand: tx.strand,
        sequence: None,
        cds_start: flat.cds_start,
        cds_end: flat.cds_end,
        exons: flat.exons,
        chromosome: Some(tx.contig.clone()),
        genomic_start: flat.genomic_start,
        genomic_end: flat.genomic_end,
        genome_build: build,
        protein_id: tx.protein.clone(),
        cds_start_incomplete: tx.cds_start_incomplete,
        ..Default::default()
    })
}

/// Convert a VCF record to transcript (c.) and protein (p.) notation.
///
/// The c. description is [`VcfToHgvsConverter`]'s, so it names the changed
/// bases on the transcript's strand, an intronic position with its offset,
/// and an insertion by its two flanking positions. Its reference is
/// `transcript_id` exactly as the client sent it, with no gene selector.
///
/// The transcript is refused, with the reason as the error, when cdot holds a
/// different version of a versioned `transcript_id` (#714), when it has no
/// exon alignment, when it lies on another contig or build than the record,
/// when the record touches an exon whose alignment has a gap, when intronic
/// output would use a gapped alignment or lack a representable genomic reference,
/// and when the converter refuses the record (for example one outside the transcript).
///
/// A transcript the converter describes on n. (no CDS, or an incomplete CDS
/// start, #972) gets neither c. nor p.; if the alignment and reference checks
/// pass, the error says why and carries the n. description.
///
/// The p. is the typed effect predictor's description, using verified reference
/// sequence and identity. A protein-only refusal retains the g./c. descriptions.
fn convert_to_transcript_notation(
    request: &TranscriptRequest<'_>,
    transcript_id: &str,
    cdot: Option<&CdotMapper>,
) -> (Option<String>, Option<String>, Option<String>) {
    let refuse = |msg: String| (None, None, Some(msg));

    // Need cdot data for transcript lookups
    let Some(cdot) = cdot else {
        return refuse(
            "Transcript mapping requires cdot data. Configure 'data.cdot_path' in settings."
                .to_string(),
        );
    };

    // A versioned identifier is described on that version only: another
    // version's exons and CDS would give positions that do not hold on the
    // named one (#714). An unversioned identifier takes the version cdot has.
    // Any dotted identifier counts as versioned, including one with a suffix
    // after its version (`.1_PAR_Y`): cdot's fallback strips at the first dot,
    // so it would otherwise take a sibling (`.2_PAR_Y`) under the requested name.
    let build = request.build.as_str();
    let versioned = has_version(transcript_id);
    let selected = select_cdot_transcript(cdot, transcript_id, build, versioned);
    let Some((cdot_tx, established)) = selected else {
        if versioned && cdot.get_transcript_on_build(transcript_id, build).is_some() {
            return refuse(format!(
                "Transcript {transcript_id} not found in cdot data; it holds another version \
                 of this transcript, whose positions may differ"
            ));
        }
        return refuse(format!(
            "Transcript {transcript_id} has no alignment on {build} in cdot data; available builds: {}",
            cdot.available_builds_for(transcript_id).join(", ")
        ));
    };

    if cdot_tx.exons.is_empty() {
        return refuse(format!(
            "Transcript {transcript_id} has no exon alignment in cdot data, so the record \
             cannot be mapped onto it"
        ));
    }

    // An alignment whose build is not established (a flat cdot row that did not
    // name its build) can be placed by an exact NC accession, compared with the
    // record's below, but not by a chromosome alias: the alias would be read on
    // the requested build without evidence that the row is on it.
    if !established && !cdot_tx.contig.starts_with("NC_") {
        let why = if cdot.primary_build().is_none() {
            "is unknown in cdot data"
        } else {
            "is not established in cdot data (a flat row without genome_build)"
        };
        return refuse(format!(
            "Transcript {transcript_id} alignment build {why}; \
             cannot resolve chromosome alias {} on {build}",
            cdot_tx.contig
        ));
    }
    let contig = cdot_contig_accession(&cdot_tx.contig, request.build);
    if contig.as_deref() != Some(request.accession) {
        let on = match contig.as_deref() {
            Some(acc) if acc == cdot_tx.contig => acc.to_string(),
            Some(acc) => format!("{} ({acc})", cdot_tx.contig),
            None => format!(
                "{}, which is not a {} contig",
                cdot_tx.contig, request.build
            ),
        };
        return refuse(format!(
            "Transcript {transcript_id} is on {on}, not on the record's contig {} ({} on {})",
            request.record.chrom, request.accession, request.build,
        ));
    }

    if let Some(i) = gapped_exon(cdot_tx, Some(request.span)) {
        return refuse(format!(
            "Transcript {transcript_id} exon {} aligns to the genome with a gap, which this \
             endpoint does not apply; the record is not described on it",
            i + 1
        ));
    }

    let Some(mut transcript) =
        transcript_from_cdot(transcript_id, cdot_tx, request.record.genome_build)
    else {
        return refuse(format!(
            "Transcript {transcript_id} has cdot coordinates out of range, so the record \
             cannot be mapped onto it"
        ));
    };
    // Both contigs have been validated against the service's table. Pass the
    // canonical accession so library alias gaps cannot drop genomic context.
    transcript.chromosome = Some(request.accession.to_string());
    let Some(alt) = request.record.alternate.first() else {
        return refuse("The record has no ALT".to_string());
    };
    let annotation = match VcfToHgvsConverter::new(&transcript).convert_allele(request.record, alt)
    {
        Ok(annotation) => annotation,
        Err(e) => return refuse(e.to_string()),
    };

    if names_intronic_position(&annotation.variant) {
        // The exon model carries no CIGAR. Even a record outside a gapped
        // exon can use its terminal base as an intronic anchor, so overlap
        // alone cannot establish safe offsets. Keep ungapped exonic output.
        if let Some(i) = gapped_exon(cdot_tx, None) {
            return refuse(format!(
                "Transcript {transcript_id} exon {} aligns to the genome with a gap; \
                 this endpoint cannot validate intronic anchors on a gapped alignment. \
                 Use the g. description or an ungapped transcript alignment",
                i + 1
            ));
        }
        if annotation.variant.accession().is_some_and(|accession| {
            accession.genomic_context.is_none() && !parse_accession(transcript_id).is_lrg()
        }) {
            return refuse(format!(
                "Transcript {transcript_id} requires a genomic reference for intronic positions, \
                 but its identifier cannot be represented in a compound reference; \
                 use the g. description or a versioned transcript identifier"
            ));
        }
    }

    // An insertion names one site: two adjacent transcript bases. Its genomic
    // flanks can each be exonic yet map to transcript bases that are not
    // adjacent, where the alignment leaves transcript bases with no genome
    // base between two abutting exons.
    //
    // Likewise an edit that names the record's bases (a substitution,
    // deletion, delins, inversion or identity) must name as many transcript
    // bases as the record has exonic genome bases: an interval across such an
    // alignment boundary would claim transcript bases the record does not
    // cover. Bases in an ordinary intron have no transcript base, so they are
    // not counted.
    if let Some((before, after, insertion)) =
        exonic_transcript_ends(&annotation.variant, &transcript)
    {
        if insertion && after != before + 1 {
            return refuse(format!(
                "Transcript {transcript_id} has no single insertion site for this record: its \
                 flanks map to transcript bases {before} and {after}, which are not adjacent"
            ));
        }
        let genome_bases = exonic_genome_bases(&transcript, request.span);
        if !insertion
            && names_record_bases(&annotation.variant)
            && after.abs_diff(before) + 1 != genome_bases
        {
            return refuse(format!(
                "Transcript {transcript_id} has no interval for this record: its {genome_bases} \
                 exonic genome bases map to transcript bases {before} to {after}, which include \
                 transcript bases with no genome base"
            ));
        }
    }

    // Render the requested identifier verbatim: parsed accessions store
    // versions as integers, which would change an exact cdot key such as .01.
    // The location and edit still come entirely from the converter.
    let reference =
        |accession: &crate::hgvs::variant::Accession| match accession.genomic_context.as_deref() {
            Some(genomic) => format!("{genomic}({transcript_id})"),
            None => transcript_id.to_string(),
        };
    match annotation.variant {
        HgvsVariant::Cds(variant) => {
            let hgvs_c = format!("{}:c.{}", reference(&variant.accession), variant.loc_edit);
            // Predict on the identifier the client sent, as rendered above,
            // keeping the converter's genomic context.
            let mut requested = variant.clone();
            requested.accession = parse_accession(transcript_id);
            requested.accession.genomic_context = variant.accession.genomic_context.clone();
            requested.gene_symbol = None;
            // The predictor looks the transcript up by the parsed identifier;
            // predict only when that is the identifier c. was rendered with.
            let prediction = if requested.accession.transcript_accession() == transcript_id {
                predict_service_protein(request, &requested, cdot, cdot_tx)
            } else {
                Err("the transcript identifier does not read back as requested")
            };
            match prediction {
                Ok(protein) => (Some(hgvs_c), Some(protein), None),
                Err(reason) => (
                    Some(hgvs_c),
                    None,
                    Some(format!("Protein prediction unavailable: {reason}")),
                ),
            }
        }
        HgvsVariant::Tx(variant) => {
            // A transcript with no CDS, or with an incomplete CDS start (#972),
            // is described on n.; there is no c. or p. to give. Say so, with
            // the n. description, rather than return nothing.
            let hgvs_n = format!("{}:n.{}", reference(&variant.accession), variant.loc_edit);
            refuse(format!(
                "Transcript {transcript_id} has no complete CDS, so there is no c. description; \
                 on n. the variant is {hgvs_n}"
            ))
        }
        // The transcript has exons, so the converter maps onto it; any other
        // description is not one this endpoint can give.
        other => refuse(format!(
            "Transcript {transcript_id} gave a description that is not on c. or n.: {other}"
        )),
    }
}

/// The cdot record for `transcript_id` on `build` (the exact version when
/// `exact`), and whether its build is established.
///
/// A flat cdot row that did not name its build sits on the loader's default
/// build, which may not be the requested one, so it is also offered when the
/// build has no alignment. Its contig can still place it: the caller accepts
/// it only through the record's exact accession.
fn select_cdot_transcript<'a>(
    cdot: &'a CdotMapper,
    transcript_id: &str,
    build: &str,
    exact: bool,
) -> Option<(&'a CdotTranscript, bool)> {
    cdot.get_transcript_on_build_with_provenance(transcript_id, build, exact)
        .or_else(|| {
            cdot.get_transcript_with_provenance(transcript_id, exact)
                .filter(|(_, established)| !established)
        })
}

/// Freeze only a verified selected record, not the shared mapper/provider corpus.
/// Diagnostics at this boundary are fixed text: provider errors may expose paths.
fn predict_service_protein(
    request: &TranscriptRequest<'_>,
    variant: &CdsVariant,
    mapper: &CdotMapper,
    selected: &CdotTranscript,
) -> Result<String, &'static str> {
    let provider = request
        .reference
        .ok_or("reference provider is not configured")?;
    let requested_id = variant.accession.transcript_accession();
    if has_version(&requested_id) && !provider.has_transcript_version_exact(&requested_id) {
        return Err("the exact transcript version is unavailable");
    }
    let accession =
        parse_accession(&requested_id).with_genomic_context(parse_accession(request.accession));
    let transcript = provider
        .get_transcript_for_accession(&accession)
        .map_err(|_| "the selected transcript sequence could not be read")?;
    let concrete_id = &transcript.id;
    // For unversioned requests, certify the provider's concrete ID against the
    // very record used for c., not an equal-looking sibling version/build.
    if (has_version(&requested_id) && concrete_id != &requested_id)
        || (!has_version(&requested_id)
            && concrete_id.split('.').next() != requested_id.split('.').next())
        || !provider.has_transcript_version_exact(concrete_id)
        || !select_cdot_transcript(mapper, concrete_id, request.build.as_str(), true)
            .is_some_and(|(record, _)| std::ptr::eq(record, selected))
    {
        return Err("the selected transcript identity or build could not be verified");
    }
    let expected = transcript_from_cdot(concrete_id, selected, request.record.genome_build)
        .ok_or("reference metadata disagrees with the selected transcript frame")?;
    if transcript.genome_build != expected.genome_build
        || transcript.strand != expected.strand
        || transcript.cds_start != expected.cds_start
        || transcript.cds_end != expected.cds_end
        || transcript.cds_start_incomplete != expected.cds_start_incomplete
        || transcript.exons != expected.exons
        || transcript.genomic_start != expected.genomic_start
        || transcript.genomic_end != expected.genomic_end
        || transcript
            .chromosome
            .as_deref()
            .and_then(|c| cdot_contig_accession(c, request.build))
            .as_deref()
            != Some(request.accession)
    {
        return Err("reference metadata disagrees with the selected transcript frame");
    }
    let protein_id = match (
        selected.protein.as_deref(),
        transcript.protein_id.as_deref(),
    ) {
        (Some(a), Some(b)) if a != b => return Err("reference protein identities conflict"),
        (Some(id), _) | (_, Some(id)) if !id.trim().is_empty() => id,
        _ => return Err("an authoritative protein accession is unavailable"),
    };
    let sequence = transcript
        .sequence
        .as_deref()
        .ok_or("transcript sequence is unavailable")?;
    // Bases rebuilt from the genome follow it wherever the transcript differs
    // at a site the alignment does not record, so only deposited bases are
    // the transcript's own codons.
    if !provider.has_deposited_transcript_sequence(concrete_id) {
        return Err("the transcript sequence is not a deposited sequence");
    }
    verify_protein_sequence(&transcript, sequence)?;
    verify_original_reference(request, selected, sequence)?;
    // Ordinary UTR edits do not describe a protein change. Keep the predictor's
    // bounded CDS-spanning policies, rather than treating *N as c.N.
    let (Some(start), Some(end)) = (
        variant.loc_edit.location.start.inner(),
        variant.loc_edit.location.end.inner(),
    ) else {
        return Err("the effect predictor requires known edit bounds");
    };
    if matches!(variant.loc_edit.edit.inner(), Some(NaEdit::Identity { .. })) {
        return Err("the effect predictor does not support identity edits");
    }
    if start.utr3 || (end.base <= 0 && !end.utr3) || start.offset.is_some() || end.offset.is_some()
    {
        return Err("the effect predictor does not support this noncoding edit");
    }

    // The predictor uses the standard nuclear code, not mitochondrial or
    // transcript-specific recoding. Gate the resolved reference, not its alias.
    if request.accession.starts_with("NC_012920.") {
        return Err("the mitochondrial genetic code is not supported");
    }
    // Seed the build without round-tripping any records (which would lose CIGARs).
    let mut local_mapper = CdotMapper::from_transcripts_with_build(
        std::iter::empty::<&Transcript>(),
        request.build.as_str(),
    );
    let mut local_record = selected.clone();
    // Fill only absent protein metadata from the verified authoritative source.
    local_record.protein = Some(protein_id.to_string());
    local_mapper.add_transcript(concrete_id.clone(), local_record);
    let mut frozen = JsonProvider::new();
    frozen.add_transcript((*transcript).clone());
    let normalize_config =
        NormalizeConfig::for_entry_point(ShuffleDirection::ThreePrime, ErrorConfig::strict());
    let mut input = variant.clone();
    input.accession = parse_accession(concrete_id);
    // Normalization can move an initiation-overlapping indel into the CDS.
    // Certify the exact edit consumed below, not its pre-shuffle placement.
    let normalized = Normalizer::with_config(frozen.clone(), normalize_config.clone())
        .normalize(&HgvsVariant::Cds(input))
        .map_err(|_| "the effect predictor could not resolve this edit")?;
    let HgvsVariant::Cds(normalized_cds) = &normalized else {
        return Err("the effect predictor could not resolve this edit");
    };
    if normalized_cds.accession != parse_accession(concrete_id) {
        return Err("the normalized transcript identity could not be verified");
    }
    verify_supported_translation(normalized_cds, &transcript, sequence)?;
    let predictor = VariantProjector::new(Projector::new(local_mapper), frozen)
        .with_normalize_config(normalize_config);
    let prediction = predictor
        .project_normalized(&normalized, concrete_id)
        .map_err(|_| "the effect predictor could not resolve this edit")?
        .protein
        .ok_or("the effect predictor does not support this edit")?;
    // The service must not accept an inferred namespace or transcript-ID fallback.
    if prediction
        .accession()
        .is_none_or(|a| a.transcript_accession() != protein_id)
    {
        return Err("the predicted protein identity could not be verified");
    }
    Ok(prediction.to_string())
}

fn verify_protein_sequence(transcript: &Transcript, sequence: &str) -> Result<(), &'static str> {
    let mut end = 0_u64;
    for exon in &transcript.exons {
        if end.checked_add(1) != Some(exon.start) || exon.end < exon.start {
            return Err("transcript sequence bounds are incomplete");
        }
        end = exon.end;
    }
    let aligned_end = end;
    if aligned_end > sequence.len() as u64
        || !sequence
            .bytes()
            .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
    {
        return Err("transcript sequence is incomplete or ambiguous");
    }
    let (Some(start), Some(end)) = (transcript.cds_start, transcript.cds_end) else {
        return Err("complete CDS bounds are unavailable");
    };
    if start == 0
        || start > end
        || end > aligned_end
        || (end - start + 1) % 3 != 0
        || transcript.cds_start_incomplete
    {
        return Err("CDS bounds are incomplete or invalid");
    }
    let terminal = &sequence.as_bytes()[(end - 3) as usize..end as usize];
    if !is_standard_stop(terminal) {
        return Err("the reference CDS has no complete termination codon");
    }
    Ok(())
}

fn is_standard_stop(codon: &[u8]) -> bool {
    [b"TAA", b"TAG", b"TGA"]
        .iter()
        .any(|stop| codon.eq_ignore_ascii_case(*stop))
}

/// An internal standard-code stop does not prove Sec/readthrough, but translating
/// through it without recoding support cannot justify a whole-CDS consequence.
/// Independent non-stop codon substitutions and initiation-unknown forms remain
/// supported, even before or after a potentially recoded codon.
fn verify_supported_translation(
    variant: &CdsVariant,
    transcript: &Transcript,
    sequence: &str,
) -> Result<(), &'static str> {
    let refuse = "this effect requires unsupported CDS translation semantics";
    let (Some(cds_start), Some(cds_end)) = (transcript.cds_start, transcript.cds_end) else {
        return Err(refuse);
    };
    // Bounds, complete codons, and DNA alphabet were checked by the caller.
    let cds = &sequence.as_bytes()[(cds_start - 1) as usize..cds_end as usize];
    if !cds[..cds.len() - 3].chunks_exact(3).any(is_standard_stop) {
        return Ok(());
    }
    let (Some(start), Some(end), Some(edit)) = (
        variant.loc_edit.location.start.inner(),
        variant.loc_edit.location.end.inner(),
        variant.loc_edit.edit.inner(),
    ) else {
        return Err(refuse);
    };
    if !start.utr3
        && !end.utr3
        && crate::project::protein::edit_reaches_initiation_codon(edit, start, end, false)
    {
        return Ok(());
    }
    if matches!(edit, NaEdit::Substitution { .. })
        && start.base > 0
        && !start.utr3
        && !end.utr3
        && start.base == end.base
    {
        let codon = cds
            .chunks_exact(3)
            .nth((start.base as usize - 1) / 3)
            .ok_or(refuse)?;
        if !is_standard_stop(codon) {
            return Ok(());
        }
    }
    Err(refuse)
}

/// Authenticate the original full VCF REF, including anchors normalization trims.
/// Intronic or gapped spans cannot be authenticated from spliced bases alone.
fn verify_original_reference(
    request: &TranscriptRequest<'_>,
    selected: &CdotTranscript,
    sequence: &str,
) -> Result<(), &'static str> {
    let reference = request.record.reference.as_bytes();
    let mut offset = 0;
    while offset < reference.len() {
        let position = request
            .record
            .pos
            .checked_add(offset as u64)
            .ok_or("original REF bounds overflow")?;
        // A gapped REF-only anchor has no safe affine transcript offset.
        // Reject it before the combined lookup performs unchecked arithmetic.
        if gapped_exon(selected, Some((position, position))).is_some() {
            return Err("original REF crosses a gapped alignment");
        }
        let (first_tx, exon) = selected
            .locate_genome_pos(position)
            .ok_or("original REF cannot be verified from the selected transcript sequence")?;
        let length = (exon.genome_end - position).min((reference.len() - offset) as u64);
        let last = position
            .checked_add(length - 1)
            .ok_or("original REF bounds overflow")?;
        if gapped_exon(selected, Some((position, last))).is_some() {
            return Err("original REF crosses a gapped alignment");
        }
        // Resolve endpoints once per exon segment; never rescan all exons for
        // every padded REF base. Lookup cost still scales with segment count.
        let last_tx = selected
            .genome_to_tx(last)
            .ok_or("original REF cannot be verified from the selected transcript sequence")?;
        let observed = sequence
            .as_bytes()
            .get(first_tx.min(last_tx) as usize..=first_tx.max(last_tx) as usize)
            .filter(|s| s.len() as u64 == length)
            .ok_or("original REF is outside the transcript sequence")?;
        for (i, supplied) in reference[offset..offset + length as usize]
            .iter()
            .enumerate()
        {
            let observed = if selected.strand == Strand::Minus {
                crate::sequence::complement_base(observed[observed.len() - 1 - i])
                    .ok_or("original REF is ambiguous")?
            } else {
                observed[i].to_ascii_uppercase()
            };
            if supplied.to_ascii_uppercase() != observed {
                return Err("original VCF REF disagrees with the selected transcript sequence");
            }
        }
        offset += length as usize;
    }
    Ok(())
}

/// Whether the configured reference holds `accession` and its last base is
/// `pos` (1-based), so no base follows it.
fn contig_ends_at<P: crate::reference::ReferenceProvider + ?Sized>(
    provider: &P,
    accession: &str,
    pos: u64,
) -> bool {
    let Some(next) = pos.checked_add(1) else {
        return false;
    };
    provider.get_genomic_sequence_exact(accession, 0, 0).is_ok()
        && provider
            .get_genomic_sequence_exact(accession, pos.saturating_sub(1), pos)
            .is_ok()
        && matches!(
            provider.get_genomic_sequence_exact(accession, pos, next),
            Err(crate::FerroError::InvalidCoordinates { .. })
        )
}

/// Select a transcript, the key it is loaded under, and whether its alignment's
/// build is established, without substituting a sibling for an explicit version.
fn service_transcript_on_build<'a>(
    cdot: &'a CdotMapper,
    transcript_id: &str,
    build: &GenomeBuild,
) -> Option<(&'a str, &'a crate::data::cdot::CdotTranscript, bool)> {
    // Reads the version of an Ensembl PAR-Y ID (`ENST….1_PAR_Y`) too.
    let versioned = crate::hgvs::accession_identity::accession_version_sort_key(transcript_id)
        .0
        .is_some();
    cdot.get_transcript_on_build_with_provenance_key(transcript_id, build.as_str(), versioned)
}

/// Parse a loaded transcript key. A custom accession parses only up to the HGVS
/// separator that delimits it, so the key is read in that context.
fn parse_transcript_key(key: &str) -> Option<crate::hgvs::variant::Accession> {
    use nom::Parser;
    let context = format!("{key}:n.");
    let (_, accession) = nom::combinator::all_consuming(nom::sequence::terminated(
        crate::hgvs::parser::accession::parse_accession,
        nom::bytes::complete::tag(":n."),
    ))
    .parse(context.as_str())
    .ok()?;
    Some(accession)
}

/// Give a versionless accession the version of the record selected for it, so
/// every later read names that record. The mapper and the provider each resolve
/// a versionless ID to their own highest version, which can differ.
///
/// Left alone when the selected key is not the same accession with a version:
/// an LRG transcript, whose record is loaded under its RefSeq ID, or a
/// versionless record.
fn bind_selected_version(accession: &mut crate::hgvs::variant::Accession, selected_key: &str) {
    if accession.version.is_some() {
        return;
    }
    let Some(selected) = parse_transcript_key(selected_key) else {
        return;
    };
    let mut bound = accession.clone();
    bound.version = selected.version;
    if bound.transcript_accession() == selected_key {
        *accession = bound;
    }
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
    /// The build the placement was selected on.
    build: &'static str,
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

    fn transcript_alignment_key_on_build(&self, id: &str, build: &str) -> Option<String> {
        self.inner.transcript_alignment_key_on_build(id, build)
    }

    fn transcript_build_is_established(&self, id: &str, build: &str) -> bool {
        self.inner.transcript_build_is_established(id, build)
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
        // An accession can belong to both builds (`NC_012920.1`), and inference
        // then picks GRCh38. The selected placement already says which build
        // its contig is on.
        if accession.full() == self.accession {
            return Some(self.build);
        }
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
    let Some(crate::hgvs::edit::NaEdit::Substitution {
        reference,
        alternative,
    }) = variant.loc_edit.edit.inner()
    else {
        return Ok(());
    };
    // A same-base substitution names no change. Refuse it before a REF checked
    // in the transcript frame is replaced by the genome base, which can differ
    // from the ALT and would otherwise emit a changed record.
    if reference == alternative {
        return Err(crate::FerroError::ConversionError {
            msg: "Exact substitution must change the reference allele".to_string(),
        });
    }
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
    let bound_accession = parse_transcript_key(&transcript.id).ok_or_else(invalid)?;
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
            let mut provider_established = true;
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
                // The mapper built below is labelled with the requested build,
                // so ask the record and its provider whether that is known.
                provider_established = tx.genome_build == reference_build
                    && provider.transcript_build_is_established(&tx.id, build.as_str());
                provider_selection = Some(tx.clone());
                Arc::new(CdotMapper::from_transcripts_with_build(
                    [tx.as_ref()],
                    build.as_str(),
                ))
            };
            let (selected_key, tx, established) =
                service_transcript_on_build(&mapper, &transcript_id, build).ok_or_else(|| {
                    "Transcript mapping unavailable for HGVS to VCF conversion".to_string()
                })?;
            // As in the VCF-to-HGVS direction: an exact NC accession places a
            // record that did not name its build, but a chromosome name would be
            // read on the requested build without evidence the record is on it.
            if !(established && provider_established) && !tx.contig.starts_with("NC_") {
                return Err(format!(
                    "Transcript {selected_key} alignment build is not established; \
                     cannot resolve chromosome alias {} on {}",
                    tx.contig,
                    build.as_str()
                ));
            }
            let accession = match &mut input {
                HgvsVariant::Cds(v) => &mut v.accession,
                HgvsVariant::Tx(v) => &mut v.accession,
                _ => unreachable!("c./n. branch"),
            };
            bind_selected_version(accession, selected_key);
            transcript_id = accession.transcript_accession();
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
                build: build.as_str(),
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
    use crate::reference::Strand;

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
            build: "GRCh38",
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

    /// A cdot snapshot written before the primary build was stored names no
    /// build, and a lookup matches its rows for any requested one. A `chr1` row
    /// is refused, whether the mapper or the FASTA provider serves it; a row on
    /// an exact accession of the requested build is still placed.
    #[tokio::test]
    async fn a_snapshot_without_a_primary_build_does_not_place_a_chromosome_name() {
        use crate::data::cdot::CdotMapper;
        use crate::reference::multi_fasta::MultiFastaProvider;

        let genome = "ACGTTGCACTGATCGAACGTACGA";
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("genome.fna");
        let (mut records, mut index) = (String::new(), String::new());
        for id in ["NC_000001.10", "NM_FLAT.1"] {
            records.push_str(&format!(">{id}\n"));
            let (length, offset) = (genome.len(), records.len());
            index.push_str(&format!(
                "{id}\t{length}\t{offset}\t{length}\t{}\n",
                length + 1
            ));
            records.push_str(&format!("{genome}\n"));
        }
        std::fs::write(&fasta, records).unwrap();
        std::fs::write(dir.path().join("genome.fna.fai"), index).unwrap();

        for (contig, legacy, placed) in [
            ("chr1", true, false),
            ("chr1", false, true),
            ("NC_000001.10", true, true),
        ] {
            let json = serde_json::json!({"transcripts": {"NM_FLAT.1": {
                "contig": contig, "strand": "+", "exons": [[1, 25, 0, 24]],
                "cds_start": 2, "cds_end": 23, "genome_build": "GRCh37",
            }}})
            .to_string();
            let mut mapper = CdotMapper::from_reader_with_build(json.as_bytes(), "GRCh37").unwrap();
            if legacy {
                mapper.clear_primary_build();
            }
            let snapshot = dir.path().join(format!("{contig}.{legacy}.rkyv"));
            mapper.to_rkyv_file(&snapshot).unwrap();
            let loaded = CdotMapper::load(&snapshot).unwrap();
            assert_eq!(loaded.primary_build().is_none(), legacy);
            let provider = MultiFastaProvider::with_cdot(&fasta, &snapshot).unwrap();
            let provider: Arc<dyn crate::reference::ReferenceProvider + Send + Sync> =
                Arc::new(provider);
            for cdot in [None, Some(Arc::new(loaded))] {
                let case = format!("{contig} legacy={legacy} mapper={}", cdot.is_some());
                let state = AppState {
                    tool_manager: Arc::new(crate::service::tools::ToolManager::empty()),
                    config: Arc::new(crate::service::config::ServiceConfig::default()),
                    health_cache: Default::default(),
                    cdot,
                    reference: Some(provider.clone()),
                    liftover: None,
                };
                let request = HgvsToVcfRequest {
                    hgvs: "NM_FLAT.1:c.6_7insAG".into(),
                    build: GenomeBuild::GRCh37,
                };
                let response = hgvs_to_vcf(State(state), Json(request)).await.unwrap().0;
                assert_eq!(response.vcf.is_some(), placed, "{case}: {response:?}");
                if !placed {
                    let error = response.error.as_deref().unwrap_or_default();
                    assert!(error.contains("not established"), "{case}: {response:?}");
                }
            }
        }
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

    /// The projector asks the provider, not its own cdot, which version the
    /// provider's bases come from; the wrapper must pass the answer on.
    #[test]
    fn projection_reference_forwards_the_providers_alignment_key() {
        use crate::reference::ReferenceProvider;
        struct SiblingAlignment;
        impl ReferenceProvider for SiblingAlignment {
            fn get_transcript(
                &self,
                _: &str,
            ) -> Result<Arc<crate::reference::Transcript>, crate::FerroError> {
                unreachable!()
            }
            fn get_sequence(&self, _: &str, _: u64, _: u64) -> Result<String, crate::FerroError> {
                unreachable!()
            }
            fn transcript_alignment_key_on_build(&self, id: &str, build: &str) -> Option<String> {
                (id == "NM_TEST.1" && build == "GRCh37").then(|| "NM_TEST.2".into())
            }
        }
        let provider = ExactProjectionReference {
            inner: Arc::new(SiblingAlignment),
            contig: "chr1".into(),
            accession: "NC_000001.10".into(),
            build: "GRCh37",
            transcript: "NM_TEST.1".into(),
            transcript_source: None,
            read_failure: Arc::new(std::sync::Mutex::new(None)),
        };
        assert_eq!(
            provider.transcript_alignment_key_on_build("NM_TEST.1", "GRCh37"),
            Some("NM_TEST.2".to_string())
        );
        assert_eq!(
            provider.transcript_alignment_key_on_build("NM_TEST.1", "GRCh38"),
            None
        );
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
                    build: "GRCh38",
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

    /// The g. description and error for a GRCh38 chr7 record with no transcript.
    fn genomic(pos: u64, reference: &str, alt: &str) -> (Option<String>, Option<String>) {
        let (hgvs_g, hgvs_c, hgvs_p, error) = convert_vcf_to_hgvs(
            "chr7",
            pos,
            reference,
            alt,
            &GenomeBuild::GRCh38,
            None,
            ForwardReferences::default(),
        );
        assert_eq!((hgvs_c, hgvs_p), (None, None));
        (hgvs_g, error)
    }

    #[test]
    fn test_genomic_substitution_deletion_insertion() {
        for (pos, reference, alt, expected) in [
            (117559593, "G", "A", "NC_000007.14:g.117559593G>A"),
            (117559592, "AG", "A", "NC_000007.14:g.117559593del"),
            (
                117559592,
                "AGT",
                "A",
                "NC_000007.14:g.117559593_117559594del",
            ),
            (
                117559593,
                "G",
                "GA",
                "NC_000007.14:g.117559593_117559594insA",
            ),
        ] {
            assert_eq!(
                genomic(pos, reference, alt),
                (Some(expected.to_string()), None),
                "{pos} {reference}>{alt}"
            );
        }
    }

    /// A multi-base REF or an insertion at `pos = u64::MAX` needs a position
    /// past `u64::MAX`; it must be refused with a message, not panic (#2296).
    /// A substitution there needs no arithmetic and still converts.
    #[test]
    fn test_genomic_refuses_overflow_at_u64_max() {
        const OVERFLOW: &str = "Position overflow";
        for (reference, alt) in [("AG", "A"), ("AGT", "A"), ("G", "GA"), ("AT", "GC")] {
            let (hgvs_g, error) = genomic(u64::MAX, reference, alt);
            assert_eq!(hgvs_g, None, "{reference}>{alt}");
            assert!(
                error.as_deref().is_some_and(|e| e.contains(OVERFLOW)),
                "{reference}>{alt}: {error:?}"
            );
        }
        assert_eq!(
            genomic(u64::MAX, "G", "A"),
            (Some(format!("NC_000007.14:g.{}G>A", u64::MAX)), None)
        );

        // One below u64::MAX: only a REF ending past u64::MAX is refused, and
        // the last positions that still fit are emitted exactly.
        let below = u64::MAX - 1;
        let (hgvs_g, error) = genomic(below, "AGT", "A");
        assert_eq!(hgvs_g, None);
        assert!(error.is_some_and(|e| e.contains(OVERFLOW)));
        assert_eq!(
            genomic(below, "AG", "A").0.as_deref(),
            Some("NC_000007.14:g.18446744073709551615del")
        );
        assert_eq!(
            genomic(below, "G", "GA").0.as_deref(),
            Some("NC_000007.14:g.18446744073709551614_18446744073709551615insA")
        );
    }

    /// The g. accession is the service table's, not the library alias
    /// table's, which refuses `M` and `chrMT`: every contig the table accepts
    /// still converts, under the accession it names.
    #[test]
    fn accepted_contigs_keep_the_gates_accession() {
        let names = (1..=22)
            .map(|n| n.to_string())
            .chain(["X", "Y", "M", "MT"].map(str::to_string));
        for name in names {
            for chrom in [name.clone(), format!("chr{name}")] {
                for build in [GenomeBuild::GRCh37, GenomeBuild::GRCh38] {
                    let expected = get_refseq_accession(&chrom, &build).expect("accepted");
                    let (hgvs_g, _, _, error) = convert_vcf_to_hgvs(
                        &chrom,
                        100,
                        "G",
                        "A",
                        &build,
                        None,
                        ForwardReferences::default(),
                    );
                    assert_eq!(
                        hgvs_g,
                        Some(format!("{expected}:g.100G>A")),
                        "{chrom} on {}: {error:?}",
                        build.as_str()
                    );
                }
            }
        }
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
            ForwardReferences::default(),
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

    /// c./p./error for a GRCh38 `chr1:1003 C>A` record on `tx_id`.
    fn transcript_notation_at_1003(
        tx_id: &str,
        cdot: &Arc<CdotMapper>,
    ) -> (Option<String>, Option<String>, Option<String>) {
        let record = LibVcfRecord::new(
            "chr1".to_string(),
            1003,
            "C".to_string(),
            vec!["A".to_string()],
        )
        .with_genome_build(LibGenomeBuild::GRCh38);
        let mut transcript = transcript_from_cdot(
            tx_id,
            cdot.get_transcript_exact(tx_id).unwrap(),
            LibGenomeBuild::GRCh38,
        )
        .unwrap();
        transcript.sequence = Some("ATGCCCTAA".to_string());
        let mut provider = JsonProvider::new();
        provider.add_transcript(transcript);
        let request = TranscriptRequest {
            reference: Some(&provider),
            record: &record,
            accession: "NC_000001.11",
            build: &GenomeBuild::GRCh38,
            span: (1003, 1003),
        };
        convert_to_transcript_notation(&request, tx_id, Some(cdot))
    }

    #[test]
    fn vcf_convert_p_prefers_authoritative_protein() {
        // When cdot carries the authoritative protein accession, the p. uses
        // it (here NP_000068.1, whose number differs from the NM_).
        let cdot = coding_cdot("NM_000077.4", "chr1", Some("NP_000068.1"));
        let (_c, p, err) = transcript_notation_at_1003("NM_000077.4", &cdot);
        assert!(err.is_none(), "unexpected error: {err:?}");
        assert_eq!(p.as_deref(), Some("NP_000068.1:p.(Pro2Thr)"));
    }

    #[test]
    fn vcf_convert_p_coding_nm_without_protein_declines() {
        let cdot = coding_cdot("NM_000077.4", "chr1", None);
        let (c, p, err) = transcript_notation_at_1003("NM_000077.4", &cdot);
        assert_eq!(c.as_deref(), Some("NM_000077.4:c.4C>A"));
        assert!(p.is_none());
        assert!(err.is_some_and(|e| e.contains("authoritative protein accession")));
    }

    #[test]
    fn vcf_convert_p_noncoding_transcript_without_cds_drops_p() {
        // A non-coding transcript — modeled by the ABSENCE of CDS bounds, not by
        // an accession prefix — has no protein product. The converter describes
        // it on n., so neither c. nor p. is emitted, and the error carries the
        // n. description instead of the record vanishing. The NR_ accession
        // here is incidental; the suppression is driven by the missing CDS,
        // which is the correct signal (#808).
        let cdot = noncoding_cdot("NR_000077.4", "chr1");
        let (c, p, err) = transcript_notation_at_1003("NR_000077.4", &cdot);
        assert_eq!((c, p), (None, None));
        assert!(
            err.as_deref()
                .is_some_and(|e| e.ends_with("NR_000077.4:n.4C>A")),
            "{err:?}"
        );
    }

    /// A transcript on a contig the service's table does not know (an alt
    /// scaffold) is not on the record's contig, and the error names it.
    #[test]
    fn vcf_convert_refuses_a_transcript_on_an_unknown_contig() {
        let cdot = coding_cdot("NM_000077.4", "NW_009646201.1", None);
        let (c, p, err) = transcript_notation_at_1003("NM_000077.4", &cdot);
        assert_eq!((c, p), (None, None));
        assert!(
            err.as_deref().is_some_and(|e| e.contains("NW_009646201.1")
                && e.contains("not a GRCh38 contig")
                && e.contains("NC_000001.11")),
            "{err:?}"
        );
    }

    /// A chromosome-style cdot contig resolves through the service's table,
    /// so it matches the record's accession.
    #[test]
    fn vcf_convert_accepts_a_chromosome_style_cdot_contig() {
        for contig in ["chr1", "1", "NC_000001.11"] {
            let cdot = coding_cdot("NM_000077.4", contig, None);
            let (c, _, err) = transcript_notation_at_1003("NM_000077.4", &cdot);
            assert_eq!(
                c.as_deref(),
                Some("NM_000077.4:c.4C>A"),
                "{contig}: {err:?}"
            );
        }
    }

    #[test]
    fn vcf_convert_p_coding_non_nm_transcript_without_protein_declines() {
        let cdot = coding_cdot("ENST00000367770.5", "chr1", None);
        let (c, p, err) = transcript_notation_at_1003("ENST00000367770.5", &cdot);
        assert_eq!(c.as_deref(), Some("ENST00000367770.5:c.4C>A"));
        assert!(p.is_none());
        assert!(err.is_some_and(|e| e.contains("authoritative protein accession")));
    }
    #[test]
    fn original_ref_rejects_gapped_geometry_before_interpolation() {
        for strand in [Strand::Plus, Strand::Minus] {
            let mut selected = coding_cdot("NM_TEST.1", "chr7", Some("NP_TEST.1"))
                .get_transcript_exact("NM_TEST.1")
                .unwrap()
                .clone();
            selected.strand = strand;
            selected.cds_start = Some(0);
            selected.cds_end = Some(9);
            selected.exons = if strand == Strand::Plus {
                vec![
                    [1, 2, 0, 5],
                    [2, u64::MAX - 1, 5, 8],
                    [u64::MAX - 1, u64::MAX, 8, 9],
                ]
            } else {
                vec![
                    [u64::MAX - 1, u64::MAX, 0, 5],
                    [2, u64::MAX - 1, 5, 8],
                    [1, 2, 8, 9],
                ]
            };
            // Transcript extents remain small and contiguous, but the gapped
            // anchor exon cannot safely use affine coordinate interpolation.
            let (position, reference, alternate, changed) = if strand == Strand::Plus {
                (u64::MAX - 2, "AA", "AG", u64::MAX - 1)
            } else {
                (1, "TT", "CT", 1)
            };
            assert!(gapped_exon(&selected, Some((changed, changed))).is_none());
            let transcript =
                transcript_from_cdot("NM_TEST.1", &selected, LibGenomeBuild::GRCh38).unwrap();
            assert_eq!(verify_protein_sequence(&transcript, "ATGAAATAA"), Ok(()));
            let record = LibVcfRecord::new(
                "chr7".into(),
                position,
                reference.into(),
                vec![alternate.into()],
            );
            let request = TranscriptRequest {
                record: &record,
                accession: "NC_000007.14",
                build: &GenomeBuild::GRCh38,
                span: (changed, changed),
                reference: None,
            };
            assert_eq!(
                verify_original_reference(&request, &selected, "ATGAAATAA"),
                Err("original REF crosses a gapped alignment"),
                "{strand:?}"
            );
        }
    }

    #[test]
    fn original_ref_validation_checks_each_exon_segment_and_full_bounds() {
        let mut selected = coding_cdot("NM_TEST.1", "chr7", Some("NP_TEST.1"))
            .get_transcript_exact("NM_TEST.1")
            .unwrap()
            .clone();
        for strand in [Strand::Plus, Strand::Minus] {
            selected.strand = strand;
            selected.exons = if strand == Strand::Plus {
                vec![[100, 104, 0, 4], [104, 108, 4, 8]]
            } else {
                vec![[104, 108, 0, 4], [100, 104, 4, 8]]
            };
            let sequence = if strand == Strand::Plus {
                "ACGTTGCA"
            } else {
                "TGCAACGT"
            };
            let record = LibVcfRecord::new("chr7".into(), 102, "GTTG".into(), vec!["GCTG".into()]);
            let request = TranscriptRequest {
                record: &record,
                accession: "NC_000007.14",
                build: &GenomeBuild::GRCh38,
                span: (103, 103),
                reference: None,
            };
            assert_eq!(
                verify_original_reference(&request, &selected, sequence),
                Ok(())
            );
            for reference in ["CATG", "GTCA", "GTTC"] {
                let mut mismatched = record.clone();
                mismatched.reference = reference.into();
                assert_eq!(
                    verify_original_reference(
                        &TranscriptRequest {
                            record: &mismatched,
                            ..request
                        },
                        &selected,
                        sequence
                    ),
                    Err("original VCF REF disagrees with the selected transcript sequence")
                );
            }
            assert!(verify_original_reference(&request, &selected, &sequence[..3]).is_err());
            let mut intronic = selected.clone();
            intronic.exons.iter_mut().find(|e| e[0] == 104).unwrap()[0] = 106;
            assert_eq!(
                verify_original_reference(&request, &intronic, sequence),
                Err("original REF cannot be verified from the selected transcript sequence")
            );
            let mut gapped = selected.clone();
            gapped.exon_cigars = vec![Some(vec![CigarOp::Deletion(1)]); 2];
            assert_eq!(
                verify_original_reference(&request, &gapped, sequence),
                Err("original REF crosses a gapped alignment")
            );
            let mut second_segment_gapped = selected.clone();
            second_segment_gapped.exon_cigars = vec![None; selected.exons.len()];
            let second_exon = selected.exons.iter().position(|e| e[0] == 104).unwrap();
            second_segment_gapped.exon_cigars[second_exon] = Some(vec![CigarOp::Deletion(1)]);
            assert_eq!(
                verify_original_reference(&request, &second_segment_gapped, sequence),
                Err("original REF crosses a gapped alignment")
            );
            // The initial exon lookup refuses this position before arithmetic
            // could overflow. Service-level overflow has a separate regression.
            let mut out_of_exon = record.clone();
            out_of_exon.pos = u64::MAX - 1;
            assert_eq!(
                verify_original_reference(
                    &TranscriptRequest {
                        record: &out_of_exon,
                        ..request
                    },
                    &selected,
                    sequence
                ),
                Err("original REF cannot be verified from the selected transcript sequence")
            );
        }
    }

    /// The optional iteration override measures this exact bounded helper workload.
    #[test]
    fn original_ref_validation_handles_padded_late_exon() {
        const EXONS: u64 = 128;
        const EXON_BASES: u64 = 128;
        let iterations = std::env::var("FERRO_SERVICE_REF_BENCH_ITERS")
            .map(|s| s.parse::<usize>().unwrap())
            .unwrap_or(1);
        for strand in [Strand::Plus, Strand::Minus] {
            let mut selected = CdotTranscript {
                cds_start_incomplete: false,
                gene_name: None,
                contig: "NC_000007.14".into(),
                strand,
                exons: (0..EXONS)
                    .map(|i| {
                        [
                            1000 + i * 256,
                            1000 + i * 256 + EXON_BASES,
                            i * EXON_BASES,
                            (i + 1) * EXON_BASES,
                        ]
                    })
                    .collect(),
                cds_start: Some(0),
                cds_end: Some(EXONS * EXON_BASES),
                gene_id: None,
                protein: Some("NP_TEST.1".into()),
                exon_cigars: Vec::new(),
            };
            if strand == Strand::Minus {
                selected.exons.reverse();
                for (i, e) in selected.exons.iter_mut().enumerate() {
                    e[2] = i as u64 * EXON_BASES;
                    e[3] = (i as u64 + 1) * EXON_BASES;
                }
            }
            // Late in transcript order on both strands, with long correct VCF padding.
            let exon = selected.exons.last().unwrap();
            let position = exon[0] + 4;
            let sequence = "A".repeat((EXONS * EXON_BASES) as usize);
            let reference = if strand == Strand::Plus { "A" } else { "T" }.repeat(120);
            let mut alternate = reference.clone();
            alternate.replace_range(60..61, "G");
            let record = LibVcfRecord::new("chr7".into(), position, reference, vec![alternate]);
            let request = TranscriptRequest {
                record: &record,
                accession: "NC_000007.14",
                build: &GenomeBuild::GRCh38,
                span: (position + 60, position + 60),
                reference: None,
            };
            assert_eq!(
                verify_original_reference(&request, &selected, &sequence),
                Ok(())
            );
            let mut mismatch = record.clone();
            mismatch.reference.replace_range(119..120, "C");
            let mismatched = TranscriptRequest {
                record: &mismatch,
                ..request
            };
            assert_eq!(
                verify_original_reference(&mismatched, &selected, &sequence),
                Err("original VCF REF disagrees with the selected transcript sequence")
            );
            for rep in 0..2 {
                let start = Instant::now();
                for _ in 0..iterations {
                    assert_eq!(
                        verify_original_reference(
                            std::hint::black_box(&request),
                            std::hint::black_box(&selected),
                            std::hint::black_box(&sequence)
                        ),
                        Ok(())
                    );
                }
                if iterations > 1 {
                    println!("REF_BENCH\tstrand={strand:?}\texons={EXONS}\tref_len=120\titerations={iterations}\trep={rep}\telapsed_ns={}",start.elapsed().as_nanos());
                }
            }
        }
    }
}
