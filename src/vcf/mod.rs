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
    determine_consequence, generate_info_header_lines, is_annotation_info_header_line, Consequence,
    VcfAnnotator, INFO_ANN, INFO_CONSEQUENCE, INFO_GENE, INFO_HGVS_C, INFO_HGVS_P, INFO_TRANSCRIPT,
    VCF_FILEFORMAT_LINE,
};
pub use annotator::{
    AlleleFailure, AnnotationConfig, BatchAnnotationResult, MultiIsoformAnnotation,
    MultiIsoformAnnotator,
};
pub use batch::{BatchConfig, BatchProcessor, BatchStats};
pub use from_hgvs::{genomic_hgvs_to_vcf, HgvsToVcfConverter, VcfConversionResult};
pub use line::{
    parse_vcf_line, parse_vcf_line_extended, parse_vcf_line_extended_with_build,
    parse_vcf_line_with_build,
};
pub use parser::{open_vcf, parse_vcf_string, split_multiallelic, VcfHeader, VcfReader};
pub use record::{
    is_reserved_allele, percent_decode_info_value, percent_encode_info_value, InfoValue, VcfRecord,
};
// Only the web service names the g. reference itself, so only it needs this.
#[cfg(feature = "web-service")]
pub(crate) use to_hgvs::genomic_loc_edit;
pub use to_hgvs::{vcf_to_genomic_hgvs, HgvsAnnotation, VcfToHgvsConverter};
