//! VCF (Variant Call Format) support
//!
//! This module provides types and utilities for working with VCF files,
//! including parsing, writing, and converting between VCF and HGVS formats.

mod annotate;
mod annotator;
mod batch;
mod from_hgvs;
mod line;
mod parser;
mod record;
mod to_hgvs;

#[cfg(test)]
pub(crate) mod test_support;

pub use annotate::{
    annotate_info_column, annotate_info_column_with_version, determine_consequence,
    generate_info_header_lines, is_annotation_info_header_line, prepare_vcf_annotation_line,
    validate_vcf_header_width, write_annotated_vcf_header, Consequence, VcfAnnotator, INFO_ANN,
    INFO_CONSEQUENCE, INFO_GENE, INFO_HGVS_C, INFO_HGVS_P, INFO_TRANSCRIPT, VCF_FILEFORMAT_LINE,
};
pub use annotator::{
    AlleleFailure, AnnotationConfig, BatchAnnotationResult, MultiIsoformAnnotation,
    MultiIsoformAnnotator,
};
pub use batch::{BatchConfig, BatchProcessor, BatchStats};
#[cfg(feature = "web-service")]
pub(crate) use from_hgvs::genomic_hgvs_to_vcf_with_reference;
pub use from_hgvs::{genomic_hgvs_to_vcf, HgvsToVcfConverter, VcfConversionResult};
pub use line::{
    parse_vcf_line, parse_vcf_line_extended, parse_vcf_line_extended_with_build,
    parse_vcf_line_with_build,
};
pub use parser::{
    input_vcf_version, open_vcf, parse_vcf_string, read_header_lines, read_header_lines_with_eof,
    split_multiallelic, validate_vcf_required_fields, VcfHeader, VcfLineParser, VcfReader,
};
pub use record::{
    is_reserved_allele, percent_decode_info_value, percent_encode_info_value, InfoValue, VcfRecord,
};
pub(crate) use to_hgvs::all_vcf_bases;
// Only the web service names the g. reference itself, so only it needs this.
#[cfg(feature = "web-service")]
pub(crate) use to_hgvs::genomic_loc_edit;
pub use to_hgvs::{vcf_to_genomic_hgvs, HgvsAnnotation, VcfToHgvsConverter};
