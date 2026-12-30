//! Python bindings for ferro-hgvs using PyO3
//!
//! This module provides Python bindings for the HGVS parser and normalizer.
//! Enable with the `python` feature flag.

use pyo3::exceptions::{PyDeprecationWarning, PyRuntimeError, PyUserWarning, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

use crate::backtranslate::{Backtranslator, CodonChange, CodonTable};
use crate::batch::{BatchProcessor, BatchProgress, BatchResult, ItemResult, BATCH_CHUNK_ITEMS};
use crate::convert::CoordinateMapper;
use crate::coords::{OneBasedPos, ZeroBasedPos};
use crate::effect::{Consequence, EffectPredictor, Impact, ProteinEffect};
use crate::equivalence::{
    ConfluenceRelation, EquivalenceChecker, EquivalenceLevel, EquivalenceResult,
};
use crate::error_handling::{
    ferro_to_mutalyzer, CorrectionWarning, ErrorConfig, ErrorMode, ErrorOverride, ErrorType,
};
use crate::hgvs::location::{AminoAcid, CdsPos, TxPos};
use crate::hgvs::variant::{CoordinateAxis, HgvsVariant};
use crate::mave::{is_mave_short_form, parse_mave_hgvs, MaveContext};
use crate::normalize::ShuffleDirection;
use crate::prepare::{check_references, prepare_references, PrepareConfig, ReferenceManifest};
use crate::python_helpers::{
    get_indel_length, get_num_variants, get_substitution_bases, get_variant_edit_type,
    get_variant_end, get_variant_offset, get_variant_reference, get_variant_start, is_frameshift,
    is_identity, variant_type_str,
};
use crate::reference::provider::ReferenceProvider;
use crate::reference::transcript::{GenomeBuild, Strand};
use crate::reference::{JsonProvider, MultiFastaProvider};
use crate::rsid::{format_rsid, parse_rsid as rust_parse_rsid, InMemoryRsIdLookup, RsIdResult};
use crate::spdi::{hgvs_to_spdi_simple, parse_spdi as rust_parse_spdi, spdi_to_hgvs, SpdiVariant};
use crate::vcf::{vcf_to_genomic_hgvs as rust_vcf_to_hgvs, VcfRecord};
use crate::{parse_hgvs, NormalizeConfig, Normalizer};

// ---------------------------------------------------------------------------
// The native-enum contract
// ---------------------------------------------------------------------------

/// Generate the `#[pymethods]` block for a native (`#[pyclass]`) enum: the
/// shared `enum.Enum` contract — by-value construction, `name`, `value` and
/// `__hash__` — plus whatever enum-specific methods that enum adds.
///
/// All nine exported enums owe Python the same four methods, and every copy was
/// identical bar the value→variant table. Writing them out nine times is what
/// let them drift in the first place: `Axis` alone carried `frozen, hash`, which
/// is how the missing `__hash__` on the other eight went unnoticed until #1245.
///
/// The enum-specific methods have to come through here too rather than living in
/// a second `impl`: pyo3's `multiple-pymethods` feature is off (it pulls in
/// `inventory` and is not supported on every platform), so a class gets exactly
/// one `#[pymethods]` block.
///
/// The value→variant table stays explicit at each call site rather than being
/// derived from the declaration. `PyErrorType` skips discriminant 5
/// (`PositionZero`, retired in #269), and an explicit table is what keeps that
/// gap deliberate and greppable — a catch-all mapping would silently absorb an
/// omitted variant. `test_error_type_rejects_the_retired_discriminant` pins it.
macro_rules! native_enum_pymethods {
    (
        $ty:ident as $py_name:literal,
        values { $($value:literal => $variant:ident),+ $(,)? }
        $(, methods { $($method:tt)* })?
        $(,)?
    ) => {
        #[pymethods]
        impl $ty {
            /// Look a member up by its integer value.
            ///
            /// Mirrors `EnumClass(value)` on an `enum.Enum`, including the `ValueError`
            /// for an unknown value and the *interned* member as the result — `Cls(v)`
            /// is the very object bound to the class attribute, so `is` compares the
            /// same way the standard library's enums do (#1245).
            #[new]
            fn py_new(py: pyo3::Python<'_>, value: i32) -> pyo3::PyResult<pyo3::Py<Self>> {
                use pyo3::IntoPyObject;
                let member = match value {
                    $($value => Ok(Self::$variant),)+
                    other => Err(pyo3::exceptions::PyValueError::new_err(format!(
                        "{other} is not a valid {}",
                        $py_name
                    ))),
                }?;
                Ok(member.into_pyobject(py)?.unbind())
            }

            /// The member's name, matching the attribute it is bound to.
            ///
            /// Mirrors `enum.Enum.name`. Derived from the `Debug` formatting of the
            /// variant, which for a fieldless enum is exactly the variant identifier —
            /// the same identifier pyo3 binds the member to. A future `rename_all` on
            /// the `#[pyclass]` would decouple the two (#1245).
            #[getter]
            fn name(&self) -> String {
                format!("{self:?}")
            }

            /// The member's integer value.
            ///
            /// Mirrors `enum.Enum.value`, and matches what `int()` and `==` against an
            /// int already yield via `eq_int`.
            #[getter]
            fn value(&self) -> i32 {
                *self as i32
            }

            /// Hash by integer value, matching :meth:`__eq__`.
            ///
            /// `eq_int` makes these members compare equal to plain ints, and Python
            /// requires equal objects to hash equally — otherwise a member and the
            /// int it equals land in different buckets and dict/set lookups disagree
            /// with `==`. pyo3's `hash` option would delegate to the Rust `Hash` derive,
            /// which hashes the variant, not its discriminant; this returns the
            /// discriminant so `hash(member) == hash(member.value)`.
            fn __hash__(&self) -> isize {
                *self as isize
            }

            $($($method)*)?
        }
    };
}

// ---------------------------------------------------------------------------
// Typed exception hierarchy
//
// Every ferro variant-processing failure surfaces as `ferro_hgvs.FerroError` or
// one of its subclasses (`ParseError`, `NormalizationError`, `ReferenceDataError`,
// `ProjectionError`) instead of a bare `ValueError`/`RuntimeError`. Each
// instance carries a structured `code` attribute (the `E####`/`W####` string,
// or `None`) and a `mutalyzer_codes` tuple of equivalent mutalyzer diagnostic
// codes, both lifted from the underlying `crate::error::FerroError`.
//
// The classes themselves are defined in `python/ferro_hgvs/__init__.py`, not
// here: each subclass multiply-inherits the built-in exception its call sites
// historically raised (`ParseError(FerroError, ValueError)`,
// `NormalizationError(FerroError, RuntimeError)`, and so on), so existing
// `except ValueError` / `except RuntimeError` callers keep working. PyO3's
// `create_exception!` only supports a single base and cannot express that, so
// the helpers below look the class up on the `ferro_hgvs` module and construct
// it, passing `(message, code, mutalyzer_codes)` to its `__init__`.
//
// Pure argument-validation failures (empty string, out-of-range index,
// unrecognized enum spelling) stay `ValueError` — they are programming errors,
// not variant-processing failures, and are intentionally outside the hierarchy.
// ---------------------------------------------------------------------------

/// Build a typed ferro exception of the named class (one of `FerroError`,
/// `ParseError`, `NormalizationError`, `ReferenceDataError`, `ProjectionError`),
/// carrying the structured `code` and `mutalyzer_codes`, wrapped as a `PyErr`.
///
/// The class is resolved on the already-imported `ferro_hgvs` module and
/// constructed via `__init__(message, code, mutalyzer_codes)`. The GIL is
/// acquired via [`Python::attach`] rather than threaded through every boundary
/// function: these helpers are only ever reached from a Python call that
/// already holds the GIL, so the attach is a cheap re-entrant no-op and keeps
/// the ~50 error sites to a single-line closure each. Building the typed class
/// should never fail at runtime (the `ferro_hgvs` module is always importable
/// when Python is calling in); if it somehow does, the original diagnostic is
/// preserved as a plain `RuntimeError` rather than being replaced by an opaque
/// `ImportError`/`AttributeError`.
fn ferro_exception(
    class: &str,
    message: String,
    code: Option<String>,
    mutalyzer_codes: &[&str],
) -> PyErr {
    Python::attach(|py| {
        let fallback = message.clone();
        match py
            .import("ferro_hgvs")
            .and_then(|module| module.getattr(class))
            .and_then(|cls| cls.call1((message, code, mutalyzer_codes)))
        {
            Ok(instance) => PyErr::from_value(instance),
            Err(_) => PyRuntimeError::new_err(fallback),
        }
    })
}

/// Map a [`crate::error::FerroError`] to a typed Python exception of the named
/// class, lifting the error's structured `code` and mutalyzer codes onto it.
fn ferro_typed(class: &str, message: String, err: &crate::error::FerroError) -> PyErr {
    ferro_exception(
        class,
        message,
        err.code().map(|c| c.as_str()),
        ferro_to_mutalyzer(err),
    )
}

/// Wrap the projector's raw projections for one input into the Python-facing
/// `PyVariantProjection` newtypes. Shared by both batch entry points.
fn wrap_projections(
    projections: Vec<crate::project::VariantProjection>,
    render_style: crate::hgvs::location::ProteinRenderStyle,
) -> Vec<PyVariantProjection> {
    projections
        .into_iter()
        .map(|inner| PyVariantProjection {
            inner,
            render_style,
        })
        .collect()
}

/// Turn a `(input_index, error)` pair into the batch's `ProjectionError`, whose
/// message pinpoints the failing entry via an `input[i]:` prefix.
fn projection_error_at(i: usize, e: &crate::error::FerroError) -> PyErr {
    ferro_typed(
        "ProjectionError",
        format!("Projection error at input[{i}]: {e}"),
        e,
    )
}

// ============================================================================
// Numeric coordinate entry points: boundary validation
// ============================================================================
//
// `CoordinateMapper`'s `c_to_g` / `g_to_c` / `c_to_p` / `c_to_n` / `n_to_c`
// take coordinates as raw integers rather than as a description, so nothing
// the parser checks is on their path — they build a `CdsPos` / `TxPos` from
// whatever Python passed. Everything a description would have been checked for
// has to be checked here instead, or ferro answers questions it has already
// refused to answer at its other entry point.
//
// These helpers are deliberately *pure*: they take and return plain values and
// never touch the interpreter, so the unit tests at the bottom of this file can
// exercise them without a Python runtime. Only `BoundaryRejection::into_pyerr`
// crosses into PyO3.

/// A refused argument at a numeric coordinate entry point.
///
/// Carries the library error the refusal corresponds to as well as the message,
/// so the Python exception reports the same `E####` code and mutalyzer
/// equivalents the rest of ferro reports for the same refusal — a caller
/// discriminating on `err.code` sees one vocabulary, not one per entry point.
struct BoundaryRejection {
    /// The `ferro_hgvs` exception class to raise (see `ferro_exception`).
    class: &'static str,
    /// The message, phrased for a caller who passed integers: it names the
    /// coordinate rather than an offset into a source string, because at these
    /// entry points there is no source string.
    message: String,
    /// The equivalent library error, read only for its code and mutalyzer map.
    error: crate::error::FerroError,
}

impl BoundaryRejection {
    fn into_pyerr(self) -> PyErr {
        ferro_typed(self.class, self.message, &self.error)
    }
}

/// Spell the coordinate a numeric entry point was handed, for a diagnostic.
fn render_boundary_position(axis: char, base: i64, utr3: bool) -> String {
    if utr3 {
        format!("{axis}.*{base}")
    } else {
        format!("{axis}.{base}")
    }
}

/// Whether `offset` is one of the parser's unknown-offset sentinels rather than
/// a measured intronic distance.
///
/// Mirrors [`CdsPos::has_unknown_offset`] but takes the bare `Option<i64>`, so
/// it can be applied to an argument before any position struct is built — which
/// is the whole point at these entry points.
fn is_unknown_offset(offset: Option<i64>) -> bool {
    use crate::hgvs::parser::position::{OFFSET_UNKNOWN_NEGATIVE, OFFSET_UNKNOWN_POSITIVE};
    matches!(
        offset,
        Some(OFFSET_UNKNOWN_POSITIVE) | Some(OFFSET_UNKNOWN_NEGATIVE)
    )
}

/// Refuse a base coordinate of zero.
///
/// `parse_hgvs` refuses `c.0` / `n.0` as `E1003 InvalidPosition` ("Position 0
/// is not valid in HGVS notation", `src/error_handling/preprocessor.rs`), on
/// the spec's authority: `background/numbering.md:31` states there is no
/// nucleotide `c.0`. That sits *inside* the definition of the numbering axis,
/// so it is a claim about what the axis contains rather than input hygiene —
/// and it therefore holds however the coordinate arrives, as an integer just as
/// much as as text. Every other implementation agrees: biocommons/hgvs raises
/// "BaseOffsetPosition base may not be 0" from the type itself, Mutalyzer
/// rejects it, and `mutalyzer-crossmapper`'s documentation opens with "There is
/// no zero (0) in any of the HGVS numbering systems".
///
/// Without this the numeric entry points answered `c.0` **identically to
/// `c.1`** — `CoordinateMapper::cds_to_tx` routes a zero base through its
/// `base < 1` arm, which adds nothing, landing on the CDS start.
///
/// No ruling record has been committed for `c.0` yet, so the authorities are
/// recorded here rather than in the ledger. Two sites inside ferro still
/// disagree with this and with each other (`src/convert/mapper.rs` reads `c.0`
/// as `c.1`, `src/normalize/mod.rs` reads it as `c.-1`); reconciling those is
/// separate work, and this refusal is correct whichever way it goes, because a
/// coordinate that does not exist cannot be converted to one that does.
fn reject_zero_base(axis: char, base: i64, utr3: bool) -> Result<(), BoundaryRejection> {
    if base != 0 {
        return Ok(());
    }
    let position = render_boundary_position(axis, base, utr3);
    let message = format!("Position 0 is not valid in HGVS notation ({position})");
    Err(BoundaryRejection {
        class: "ParseError",
        message: message.clone(),
        error: crate::error::FerroError::parse_with_diagnostic(
            0,
            message,
            crate::error::Diagnostic::new()
                .with_code(crate::error::ErrorCode::InvalidPosition)
                .with_hint("HGVS positions start at 1, not 0"),
        ),
    })
}

/// Refuse an unknown-offset sentinel where a measured distance is required.
///
/// `c.N+?` / `c.N-?` parse to `i64::MAX` / `i64::MIN`. Per the spec they denote
/// an unknown position 3'/5' of the base, unbounded in that direction, so no
/// coordinate can be derived from them at all — see
/// [`CdsPos::has_unknown_offset`] and issue #1087.
///
/// The `#1087` / PR `#1088` guard lives in `src/data/mapping.rs` and is not on
/// this path. This is the same refusal, at the entry point that reaches the
/// conversion without it — the wording and the `UnsupportedProjection` code are
/// deliberately kept identical to that guard's.
///
/// # What this guard does NOT do — read before widening it
///
/// It is keyed on sentinel **identity**, and that is all it can be keyed on: it
/// runs before the transcript is fetched, so it holds no intron to measure a
/// magnitude against. It is therefore **not** what protects
/// `Transcript::intronic_to_genomic` from an oversized offset, and an earlier
/// version of this comment claimed otherwise — describing the `i64::MIN`
/// negation overflow as if refusing the sentinel closed it. It did not:
/// `i64::MIN + 1` is one step away, is not a sentinel, and reproduced the whole
/// class (panic under `debug_assertions`, silent wrap in a `--release` wheel),
/// while `i64::MAX - 1` returned a coordinate-shaped number ~9.2e18 bases
/// outside its intron. That is #1765.
///
/// The magnitude class is closed where the magnitude can actually be judged —
/// in `intronic_to_genomic`, whose arithmetic is now total (`unsigned_abs` plus
/// checked add/sub) and whose result must land inside the intron the offset was
/// measured into, else it declines. Every caller gets that, not only this one.
///
/// So what survives here is the **diagnostic**: `+?` / `-?` deserve to be named
/// as unknown-offset markers rather than reported as an unmappable distance.
fn reject_sentinel_offset(
    axis: char,
    base: i64,
    utr3: bool,
    offset: Option<i64>,
) -> Result<(), BoundaryRejection> {
    use crate::hgvs::parser::position::OFFSET_UNKNOWN_NEGATIVE;
    if !is_unknown_offset(offset) {
        return Ok(());
    }
    let sign = if offset == Some(OFFSET_UNKNOWN_NEGATIVE) {
        '-'
    } else {
        '+'
    };
    let position = render_boundary_position(axis, base, utr3);
    Err(unsupported_boundary_projection(format!(
        "cannot resolve unknown intronic offset (`{sign}?`) at {position}"
    )))
}

/// Refuse to *return* an unknown-offset sentinel to Python.
///
/// The sibling of [`reject_sentinel_offset`], on the way out. An `i64` sentinel
/// crosses into Python as `9223372036854775807`, which a caller cannot tell
/// from a measured distance — there is no `None`, no marker, nothing. Stated
/// over the produced value rather than over the argument so it still holds if a
/// conversion ever yields a sentinel it was not handed.
fn reject_sentinel_result(
    axis: char,
    base: i64,
    offset: Option<i64>,
) -> Result<(), BoundaryRejection> {
    if !is_unknown_offset(offset) {
        return Ok(());
    }
    Err(unsupported_boundary_projection(format!(
        "conversion produced an unknown intronic offset at {axis}.{base}, which has no \
         representation as a distance"
    )))
}

/// Refuse a `downstream` flag the conversion behind this entry point discards.
///
/// `n.*N` names a position past the end of the transcript. `tx_to_cds` drops
/// the flag, so `downstream=True` and `downstream=False` returned the same
/// triple and a caller asking about `n.*195` was answered about `n.195` — with
/// no indication the question had been changed. Honouring the flag is a change
/// to the conversion and is tracked separately; until that lands the honest
/// answer at the boundary is a refusal, because a confidently wrong coordinate
/// is worse than an error. Lift this once `tx_to_cds` honours the flag.
fn reject_unhonoured_downstream(downstream: bool) -> Result<(), BoundaryRejection> {
    if !downstream {
        return Ok(());
    }
    Err(unsupported_boundary_projection(
        "the transcript-to-CDS conversion does not honour `downstream` (n.*N), so it cannot be \
         answered rather than silently answered as `downstream=False`"
            .to_string(),
    ))
}

/// Build the `UnsupportedProjection` rejection the three refusals above share.
fn unsupported_boundary_projection(reason: String) -> BoundaryRejection {
    BoundaryRejection {
        class: "ProjectionError",
        message: reason.clone(),
        error: crate::error::FerroError::UnsupportedProjection { reason },
    }
}

/// Convert a list of per-input projection lists into the Python return value —
/// a `list[list[VariantProjection]]`.
fn projections_to_pylist(
    py: Python<'_>,
    outer: Vec<Vec<PyVariantProjection>>,
) -> PyResult<Vec<Py<PyAny>>> {
    outer
        .into_iter()
        .map(|projections| Ok(projections.into_pyobject(py)?.into_any().unbind()))
        .collect()
}

/// Assemble the output for isolation mode (`return_exceptions == true`): never
/// raises. Each element is, per input and in order, either that input's
/// `list[VariantProjection]` or the `ProjectionError` instance describing its
/// failure, so one bad input can no longer discard results for the rest.
fn build_isolated_batch(
    py: Python<'_>,
    raw: Vec<Result<Vec<PyVariantProjection>, (usize, crate::error::FerroError)>>,
) -> PyResult<Vec<Py<PyAny>>> {
    let mut out = Vec::with_capacity(raw.len());
    for item in raw {
        match item {
            Ok(projections) => out.push(projections.into_pyobject(py)?.into_any().unbind()),
            Err((i, e)) => out.push(projection_error_at(i, &e).into_value(py).into_any()),
        }
    }
    Ok(out)
}

// `parse_direction_or_raise` was removed with the ten `direction=` keywords it
// validated. #1016 filed the shape it fixed — an unrecognized spelling silently
// defaulting to 3' — and the removal keeps that property rather than dropping
// it: an argument PyO3 does not know about is a `TypeError`, so
// `normalize(s, direction="5prime")` fails at the call instead of quietly
// 3'-shifting. Pinned by `tests/python/test_issue_1016_direction_validation.py`.

/// Resolve an optional `error_config=` keyword argument to the `ErrorConfig`
/// the normalizer should use.
///
/// `None` means "the caller did not ask for a mode", which resolves to lenient
/// — the same handling these entry points have always had, when it came from
/// `NormalizeConfig::default()`. Naming it here keeps the default visible now
/// that [`NormalizeConfig::for_entry_point`] requires the argument (#1197).
fn error_config_or_default(error_config: Option<&PyErrorConfig>) -> ErrorConfig {
    error_config.map_or_else(ErrorConfig::lenient, |ec| ec.inner.clone())
}

/// Validate the `protein_stop` argument at the Python boundary → `TerStyle`.
fn parse_protein_stop_or_raise(value: &str) -> PyResult<crate::hgvs::location::TerStyle> {
    match value {
        "ter" => Ok(crate::hgvs::location::TerStyle::Ter),
        "star" => Ok(crate::hgvs::location::TerStyle::Star),
        other => Err(PyValueError::new_err(format!(
            "unrecognized protein_stop {other:?}; expected \"ter\" or \"star\""
        ))),
    }
}

/// Validate the `amino_acid_code` argument at the Python boundary → `AaCode`.
fn parse_amino_acid_code_or_raise(value: &str) -> PyResult<crate::hgvs::location::AaCode> {
    match value {
        "three" => Ok(crate::hgvs::location::AaCode::Three),
        "one" => Ok(crate::hgvs::location::AaCode::One),
        other => Err(PyValueError::new_err(format!(
            "unrecognized amino_acid_code {other:?}; expected \"three\" or \"one\""
        ))),
    }
}

/// Build a `ProteinRenderStyle` from the two Python string args, validating both.
fn parse_render_style_or_raise(
    protein_stop: &str,
    amino_acid_code: &str,
) -> PyResult<crate::hgvs::location::ProteinRenderStyle> {
    Ok(crate::hgvs::location::ProteinRenderStyle {
        stop: parse_protein_stop_or_raise(protein_stop)?,
        aa_code: parse_amino_acid_code_or_raise(amino_acid_code)?,
    })
}

/// Reference provider used by the Python wrappers.
///
/// **Both variants are `Arc`, and that is load-bearing, not stylistic.** Every
/// reference-backed binding clones this to construct a fresh `Normalizer<P>`, so
/// whatever the variant holds is copied once per Python call.
///
/// `Mock` used to be a `Box`, chosen only to keep the enum small enough for
/// `clippy::large_enum_variant`. That satisfied the size constraint and missed
/// the cost one: `JsonProvider` derives `Clone`, and its `genomic_sequences` and
/// `proteins` maps own their `String`s, so the per-call clone deep-copied the
/// whole reference. Measured on a variant whose work is fixed — a 6-base
/// deletion on a 600-base transcript — while only the *unread* remainder of the
/// contig grew:
///
/// | contig bases | `normalize_variant` | `to_spdi` |
/// |-------------:|--------------------:|----------:|
/// |       10 000 |              1.2 µs |    1.0 µs |
/// |      100 000 |              6.8 µs |    6.1 µs |
/// |    1 000 000 |             21.8 µs |   17.5 µs |
/// |    4 000 000 |            443.2 µs |   74.0 µs |
///
/// ~9 GB/s, i.e. memcpy speed, for bases no call ever reads. A single human
/// chromosome in `genomic_sequences` would have cost tens of milliseconds and a
/// full re-allocation of itself on *every* call. `Arc` makes the clone two
/// refcount bumps, and it is still 8 bytes, so the original size constraint
/// holds.
#[derive(Clone)]
enum PyProvider {
    Mock(Arc<JsonProvider>),
    MultiFasta(Arc<MultiFastaProvider>),
}

impl ReferenceProvider for PyProvider {
    fn get_transcript(
        &self,
        id: &str,
    ) -> Result<Arc<crate::reference::transcript::Transcript>, crate::error::FerroError> {
        match self {
            PyProvider::Mock(p) => p.get_transcript(id),
            PyProvider::MultiFasta(p) => p.get_transcript(id),
        }
    }

    fn get_sequence(
        &self,
        id: &str,
        start: u64,
        end: u64,
    ) -> Result<String, crate::error::FerroError> {
        match self {
            PyProvider::Mock(p) => p.get_sequence(id, start, end),
            PyProvider::MultiFasta(p) => p.get_sequence(id, start, end),
        }
    }

    fn get_genomic_sequence(
        &self,
        contig: &str,
        start: u64,
        end: u64,
    ) -> Result<String, crate::error::FerroError> {
        match self {
            PyProvider::Mock(p) => p.get_genomic_sequence(contig, start, end),
            PyProvider::MultiFasta(p) => p.get_genomic_sequence(contig, start, end),
        }
    }

    fn get_genomic_sequence_exact(
        &self,
        accession: &str,
        start: u64,
        end: u64,
    ) -> Result<String, crate::error::FerroError> {
        match self {
            PyProvider::Mock(p) => p.get_genomic_sequence_exact(accession, start, end),
            PyProvider::MultiFasta(p) => p.get_genomic_sequence_exact(accession, start, end),
        }
    }

    fn has_genomic_data(&self) -> bool {
        match self {
            PyProvider::Mock(p) => p.has_genomic_data(),
            PyProvider::MultiFasta(p) => p.has_genomic_data(),
        }
    }

    fn get_protein_sequence(
        &self,
        accession: &str,
        start: u64,
        end: u64,
    ) -> Result<String, crate::error::FerroError> {
        match self {
            PyProvider::Mock(p) => p.get_protein_sequence(accession, start, end),
            PyProvider::MultiFasta(p) => p.get_protein_sequence(accession, start, end),
        }
    }

    fn has_protein_data(&self) -> bool {
        match self {
            PyProvider::Mock(p) => p.has_protein_data(),
            PyProvider::MultiFasta(p) => p.has_protein_data(),
        }
    }

    fn has_transcript_version_exact(&self, id: &str) -> bool {
        // Forward to the inner provider so the protein version-exact gate (#505)
        // is enforced on the Python path; otherwise this falls through to the
        // trait default `true` and the gate is inert for Python consumers.
        match self {
            PyProvider::Mock(p) => p.has_transcript_version_exact(id),
            PyProvider::MultiFasta(p) => p.has_transcript_version_exact(id),
        }
    }

    fn transcript_alignment_key_on_build(&self, id: &str, build: &str) -> Option<String> {
        match self {
            PyProvider::Mock(p) => p.transcript_alignment_key_on_build(id, build),
            PyProvider::MultiFasta(p) => p.transcript_alignment_key_on_build(id, build),
        }
    }

    fn transcript_build_is_established(&self, id: &str, build: &str) -> bool {
        match self {
            PyProvider::Mock(p) => p.transcript_build_is_established(id, build),
            PyProvider::MultiFasta(p) => p.transcript_build_is_established(id, build),
        }
    }

    fn has_deposited_transcript_sequence(&self, id: &str) -> bool {
        match self {
            PyProvider::Mock(p) => p.has_deposited_transcript_sequence(id),
            PyProvider::MultiFasta(p) => p.has_deposited_transcript_sequence(id),
        }
    }

    fn genomic_placement(
        &self,
        parent: &crate::hgvs::variant::Accession,
    ) -> Option<crate::reference::GenomicPlacement> {
        // Forward to the inner provider so NG_/LRG_ parent re-anchoring (#480)
        // works on the Python path; the trait default `None` would otherwise
        // silently disable it for Python consumers.
        match self {
            PyProvider::Mock(p) => p.genomic_placement(parent),
            PyProvider::MultiFasta(p) => p.genomic_placement(parent),
        }
    }

    fn genomic_placement_on_build(
        &self,
        parent: &crate::hgvs::variant::Accession,
        build: Option<&str>,
    ) -> Option<crate::reference::GenomicPlacement> {
        // Forward the build hint to the inner provider so per-build placement
        // selection survives the PyProvider wrapper, matching the Arc/Box impls.
        match self {
            PyProvider::Mock(p) => p.genomic_placement_on_build(parent, build),
            PyProvider::MultiFasta(p) => p.genomic_placement_on_build(parent, build),
        }
    }

    fn resolve_legacy_gene_selector(
        &self,
        selector: &str,
        ng_parent: Option<&crate::hgvs::variant::Accession>,
    ) -> Option<String> {
        // Forward to the inner provider so legacy gene-symbol selector
        // resolution (#500/#792) reaches the Python path; the trait default
        // `None` would otherwise leave `NG_(GENE):c.` selectors unresolved for
        // Python consumers even when the wrapped provider can resolve them.
        match self {
            PyProvider::Mock(p) => p.resolve_legacy_gene_selector(selector, ng_parent),
            PyProvider::MultiFasta(p) => p.resolve_legacy_gene_selector(selector, ng_parent),
        }
    }

    fn sole_hosted_transcript(
        &self,
        ng_parent: &crate::hgvs::variant::Accession,
    ) -> Option<String> {
        // Forward to the inner provider so bare-`NG_` selector synthesis (#923)
        // reaches the Python path; the trait default `None` would otherwise
        // disable it for Python consumers even when the wrapped provider hosts
        // an unambiguous transcript for the parent.
        match self {
            PyProvider::Mock(p) => p.sole_hosted_transcript(ng_parent),
            PyProvider::MultiFasta(p) => p.sole_hosted_transcript(ng_parent),
        }
    }

    fn get_sequence_length(&self, id: &str) -> Result<u64, crate::error::FerroError> {
        // Forward to the inner provider so the real transcript/contig length
        // reaches the Python path (#968). The trait default returns
        // `Err(ReferenceNotFound)` unconditionally, so without this every
        // length-dependent path on the Python side (mt/`qter` bounds checks,
        // poly-A tail extension in projection) silently degrades even when the
        // wrapped `MultiFasta` provider knows the length.
        match self {
            PyProvider::Mock(p) => p.get_sequence_length(id),
            PyProvider::MultiFasta(p) => p.get_sequence_length(id),
        }
    }

    fn infer_genome_build(
        &self,
        accession: &crate::hgvs::variant::Accession,
    ) -> Option<&'static str> {
        // Forward to the inner provider so its build inference reaches the Python
        // path (#968). The trait default infers from the accession alone; the
        // wrapped `MultiFasta` provider layers in assembly-report contig aliases,
        // which the default would otherwise bypass for Python consumers.
        match self {
            PyProvider::Mock(p) => p.infer_genome_build(accession),
            PyProvider::MultiFasta(p) => p.infer_genome_build(accession),
        }
    }

    fn get_transcript_for_accession(
        &self,
        accession: &crate::hgvs::variant::Accession,
    ) -> Result<Arc<crate::reference::transcript::Transcript>, crate::error::FerroError> {
        // Forward to the inner provider so build-aware transcript resolution
        // (#332) reaches the Python path (#968). The trait default self-dispatches
        // to the build-*unaware* `get_transcript`, so without this a Python
        // consumer resolving a transcript for an `NC_*.10/.11`- or `NG_`-contexted
        // variant would bypass the wrapped `MultiFasta` provider's parent-build
        // probe and get the primary-build (or wrong-build) transcript.
        match self {
            PyProvider::Mock(p) => p.get_transcript_for_accession(accession),
            PyProvider::MultiFasta(p) => p.get_transcript_for_accession(accession),
        }
    }

    fn get_transcript_for_variant(
        &self,
        variant: &crate::hgvs::variant::HgvsVariant,
    ) -> Result<Arc<crate::reference::transcript::Transcript>, crate::error::FerroError> {
        // Forward to the inner provider so the by-variant build-aware resolution
        // (#332) reaches the Python path (#968), matching `get_transcript_for_accession`.
        match self {
            PyProvider::Mock(p) => p.get_transcript_for_variant(variant),
            PyProvider::MultiFasta(p) => p.get_transcript_for_variant(variant),
        }
    }
}

impl PyProvider {
    /// Load from a JSON file (delegates to JsonProvider::from_json).
    fn from_json(path: &Path) -> PyResult<Self> {
        JsonProvider::from_json(path)
            .map(|p| PyProvider::Mock(Arc::new(p)))
            .map_err(|e| {
                ferro_typed(
                    "ReferenceDataError",
                    format!("Failed to load reference: {e}"),
                    &e,
                )
            })
    }

    /// Load from a manifest file (delegates to MultiFastaProvider::from_manifest).
    fn from_manifest(path: &Path) -> PyResult<Self> {
        MultiFastaProvider::from_manifest(path)
            .map(|p| PyProvider::MultiFasta(Arc::new(p)))
            .map_err(|e| {
                ferro_typed(
                    "ReferenceDataError",
                    format!("Failed to load manifest: {e}"),
                    &e,
                )
            })
    }

    /// Default: built-in test data.
    fn test_data() -> Self {
        PyProvider::Mock(Arc::new(JsonProvider::with_test_data()))
    }

    /// Build / extract a CdotMapper for this provider.
    fn cdot_mapper(&self) -> crate::data::cdot::CdotMapper {
        match self {
            PyProvider::Mock(p) => {
                crate::data::cdot::CdotMapper::from_transcripts(p.all_transcripts())
            }
            PyProvider::MultiFasta(p) => p
                .cdot_mapper()
                .cloned()
                .unwrap_or_else(crate::data::cdot::CdotMapper::new),
        }
    }
}

/// Parse an HGVS variant string
///
/// Args:
///     hgvs_string: The HGVS variant description to parse
///
/// Returns:
///     A PyHgvsVariant object representing the parsed variant
///
/// Raises:
///     ValueError: If the HGVS string cannot be parsed
#[pyfunction]
fn parse(hgvs_string: &str) -> PyResult<PyHgvsVariant> {
    match parse_hgvs(hgvs_string) {
        Ok(variant) => Ok(PyHgvsVariant { inner: variant }),
        Err(e) => Err(ferro_typed("ParseError", format!("Parse error: {e}"), &e)),
    }
}

/// Normalize an HGVS variant string
///
/// **WARNING**: This function uses built-in test data for reference sequences.
/// For production use, create a Normalizer instance with your reference data.
///
/// Args:
///     hgvs_string: The HGVS variant description to normalize
///
/// Returns:
///     The normalized HGVS string
///
/// Raises:
///     ValueError: If the HGVS string cannot be parsed
///     RuntimeError: If normalization fails
#[pyfunction]
#[pyo3(signature = (hgvs_string))]
fn normalize(py: Python<'_>, hgvs_string: &str) -> PyResult<String> {
    let variant = parse_hgvs(hgvs_string)
        .map_err(|e| ferro_typed("ParseError", format!("Parse error: {e}"), &e))?;

    // This convenience API takes no error-mode argument, so the lenient default
    // is a deliberate choice rather than a dropped parameter — `for_entry_point`
    // makes it explicit at the call site instead of inheriting it silently
    // (#1197). Callers wanting strict handling construct a `Normalizer`.
    let config =
        NormalizeConfig::for_entry_point(ShuffleDirection::ThreePrime, ErrorConfig::lenient());
    // Note: Uses built-in test data. For production use, create a Normalizer with reference_json.
    let provider = JsonProvider::with_test_data();
    // This free function always uses genome-less test data; surface the
    // reduced-capability signal once per process (#1012), pointing callers at a
    // full manifest-backed Normalizer.
    emit_reduced_capability_warning(
        py,
        provider.has_genomic_data(),
        ProviderKind::TestData,
        "normalize()",
        "Normalizer.from_manifest(...)",
    )?;
    let normalizer = Normalizer::with_config(provider, config);

    let normalized = normalizer.normalize(&variant).map_err(|e| {
        ferro_typed(
            "NormalizationError",
            format!("Normalization error: {e}"),
            &e,
        )
    })?;

    Ok(normalized.to_string())
}

/// Normalize an HGVS variant description, returning the warnings with it.
///
/// The warning-bearing sibling of :func:`normalize`, which returns only the
/// string and therefore cannot tell a caller that normalization *repaired*
/// something. Several repairs are lossy in a way the returned string does not
/// record — coalescing separately reported cis members
/// (``MEMBERS_COALESCED_FROM_REPORTED_FORM``), expanding a bracketed/range
/// ``ins`` payload to a literal (``INSERTED_SEQUENCE_EXPANDED``), correcting a
/// stated reference base (``REFSEQ_MISMATCH``) — so on :func:`normalize` they
/// are indistinguishable from a clean pass.
///
/// Same return type as :meth:`Normalizer.normalize_with_warnings`, which is the
/// equivalent on a caller-configured reference.
///
/// **WARNING**: As :func:`normalize`, this uses built-in test data for reference
/// sequences. For production use, create a Normalizer instance with your
/// reference data.
///
/// Args:
///     hgvs_string: The HGVS variant description to normalize
///
/// Returns:
///     NormalizeResultWithWarnings — `.result` is the normalized variant,
///     `.warnings` the (possibly empty) list of NormalizationWarning.
///
/// Raises:
///     ValueError: If the HGVS string cannot be parsed
///     RuntimeError: If normalization fails
#[pyfunction]
#[pyo3(signature = (hgvs_string))]
fn normalize_with_warnings(
    py: Python<'_>,
    hgvs_string: &str,
) -> PyResult<PyNormalizeResultWithWarnings> {
    let variant = parse_hgvs(hgvs_string)
        .map_err(|e| ferro_typed("ParseError", format!("Parse error: {e}"), &e))?;

    // Lenient by design, exactly as `normalize` above: this convenience API
    // takes no error-mode argument, and a lenient normalizer is precisely the
    // one that produces warnings rather than errors — which is what this
    // function exists to hand back.
    let config =
        NormalizeConfig::for_entry_point(ShuffleDirection::ThreePrime, ErrorConfig::lenient());
    let provider = JsonProvider::with_test_data();
    emit_reduced_capability_warning(
        py,
        provider.has_genomic_data(),
        ProviderKind::TestData,
        "normalize_with_warnings()",
        "Normalizer.from_manifest(...)",
    )?;
    let normalizer = Normalizer::with_config(provider, config);

    let result = py
        .detach(|| normalizer.normalize_with_diagnostics(&variant))
        .map_err(|e| {
            ferro_typed(
                "NormalizationError",
                format!("Normalization error: {e}"),
                &e,
            )
        })?;

    Ok(PyNormalizeResultWithWarnings {
        result: PyHgvsVariant {
            inner: result.result,
        },
        warnings: result
            .warnings
            .iter()
            .map(PyNormalizationWarning::from)
            .collect(),
    })
}

/// The coordinate axis (reference molecule / coordinate system) a variant's
/// positions are expressed in.
///
/// Returned by :attr:`HgvsVariant.axis`. Each member carries its single-letter
/// HGVS coordinate code (:meth:`code`) and a molecule-type grouping
/// (:meth:`is_dna` / :meth:`is_rna` / :meth:`is_protein`).
#[pyclass(name = "Axis", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyCoordinateAxis {
    Genomic = 0,
    Coding = 1,
    NonCoding = 2,
    Rna = 3,
    Protein = 4,
    Mitochondrial = 5,
    Circular = 6,
}

impl From<CoordinateAxis> for PyCoordinateAxis {
    fn from(axis: CoordinateAxis) -> Self {
        match axis {
            CoordinateAxis::Genomic => PyCoordinateAxis::Genomic,
            CoordinateAxis::Coding => PyCoordinateAxis::Coding,
            CoordinateAxis::NonCoding => PyCoordinateAxis::NonCoding,
            CoordinateAxis::Rna => PyCoordinateAxis::Rna,
            CoordinateAxis::Protein => PyCoordinateAxis::Protein,
            CoordinateAxis::Mitochondrial => PyCoordinateAxis::Mitochondrial,
            CoordinateAxis::Circular => PyCoordinateAxis::Circular,
        }
    }
}

impl From<PyCoordinateAxis> for CoordinateAxis {
    fn from(axis: PyCoordinateAxis) -> Self {
        match axis {
            PyCoordinateAxis::Genomic => CoordinateAxis::Genomic,
            PyCoordinateAxis::Coding => CoordinateAxis::Coding,
            PyCoordinateAxis::NonCoding => CoordinateAxis::NonCoding,
            PyCoordinateAxis::Rna => CoordinateAxis::Rna,
            PyCoordinateAxis::Protein => CoordinateAxis::Protein,
            PyCoordinateAxis::Mitochondrial => CoordinateAxis::Mitochondrial,
            PyCoordinateAxis::Circular => CoordinateAxis::Circular,
        }
    }
}

native_enum_pymethods! {
    PyCoordinateAxis as "Axis",
    values {
        0 => Genomic,
        1 => Coding,
        2 => NonCoding,
        3 => Rna,
        4 => Protein,
        5 => Mitochondrial,
        6 => Circular,
    },
    methods {
        /// The single-letter HGVS coordinate code (``g``/``c``/``n``/``r``/``p``/``m``/``o``).
        fn code(&self) -> &'static str {
            CoordinateAxis::from(*self).code()
        }

        /// Whether this axis addresses a DNA molecule (``g``/``c``/``n``/``m``/``o``).
        ///
        /// Treats mitochondrial and circular DNA as DNA, unlike the deprecated
        /// ``is_genomic()`` predicate (which is ``g.``-only).
        fn is_dna(&self) -> bool {
            CoordinateAxis::from(*self).is_dna()
        }

        /// Whether this axis addresses an RNA molecule (``r.``).
        fn is_rna(&self) -> bool {
            CoordinateAxis::from(*self).is_rna()
        }

        /// Whether this axis addresses a protein (``p.``).
        fn is_protein(&self) -> bool {
            CoordinateAxis::from(*self).is_protein()
        }

        fn __str__(&self) -> &'static str {
            CoordinateAxis::from(*self).code()
        }
    }
}

/// Emit a `DeprecationWarning` for a deprecated axis boolean predicate,
/// steering callers to the `axis` property.
fn warn_axis_predicate_deprecated(py: Python<'_>, name: &str) -> PyResult<()> {
    let message = std::ffi::CString::new(format!(
        "HgvsVariant.{name}() is deprecated; use the `axis` property instead \
         (e.g. `variant.axis`), which resolves an allele's shared coordinate axis."
    ))
    .map_err(|e| PyRuntimeError::new_err(format!("invalid warning message: {e}")))?;
    PyErr::warn(py, &py.get_type::<PyDeprecationWarning>(), &message, 1)
}

/// Python wrapper for HgvsVariant
#[pyclass(name = "HgvsVariant", from_py_object)]
#[derive(Clone)]
pub struct PyHgvsVariant {
    pub(crate) inner: HgvsVariant,
}

#[pymethods]
impl PyHgvsVariant {
    /// Get the string representation of the variant
    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    /// Get the repr of the variant
    fn __repr__(&self) -> String {
        format!("HgvsVariant('{}')", self.inner)
    }

    /// Equality comparison
    fn __eq__(&self, other: &Self) -> bool {
        self.inner.to_string() == other.inner.to_string()
    }

    /// Hash for use in sets and dict keys
    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        self.inner.to_string().hash(&mut hasher);
        hasher.finish()
    }

    /// Get the variant type as a string
    #[getter]
    fn variant_type(&self) -> &'static str {
        variant_type_str(&self.inner)
    }

    /// Get the reference (accession) of the variant
    #[getter]
    fn reference(&self) -> PyResult<String> {
        // Argument-shaped failure (this variant kind exposes no accession), not a
        // variant-processing error: `get_variant_reference` returns a static `&str`
        // with no `FerroError`/code to lift, so this stays a plain `ValueError`
        // outside the typed hierarchy.
        get_variant_reference(&self.inner).map_err(PyValueError::new_err)
    }

    /// Get the edit type as a string
    #[getter]
    fn edit_type(&self) -> &'static str {
        get_variant_edit_type(&self.inner)
    }

    /// Get the 1-based start position of the variant.
    ///
    /// For genomic (g.), coding (c.), non-coding (n.), RNA (r.), mitochondrial (m.),
    /// and circular (o.) variants, returns the base position (without intronic
    /// offset). For single-element alleles, delegates to the sub-variant.
    /// Returns None for protein variants, RNA fusions, null/unknown alleles, and
    /// alleles with multiple sub-variants (whose start is ambiguous).
    ///
    /// 5' UTR (`c.-5A>G`) and 3' UTR (`c.*5A>G`) positions are returned as raw
    /// base values and are indistinguishable from CDS positions at the same
    /// numeric value. Use the variant string or `to_dict()` representation when
    /// the UTR distinction matters.
    #[getter]
    fn start(&self) -> Option<i64> {
        get_variant_start(&self.inner)
    }

    /// Get the 1-based end position (inclusive) of the variant.
    ///
    /// For point variants, end equals start. For single-element alleles,
    /// delegates to the sub-variant. Returns None for protein variants, RNA
    /// fusions, null/unknown alleles, and alleles with multiple sub-variants.
    #[getter]
    fn end(&self) -> Option<i64> {
        get_variant_end(&self.inner)
    }

    /// Get the intronic offset of the start position.
    ///
    /// Meaningful for coding (c.), non-coding (n.), and RNA (r.) variants with
    /// intronic positions. For `c.93+1G>T`, returns 1. For exonic positions,
    /// returns None. Always returns None for variant types without intronic
    /// offsets (genomic, mitochondrial, circular, protein, fusion, allele).
    #[getter]
    fn offset(&self) -> Option<i64> {
        get_variant_offset(&self.inner)
    }

    /// Get the substitution reference and alternative bases.
    ///
    /// Returns a tuple (ref_base, alt_base) for substitution edits,
    /// e.g., ('A', 'G') for A>G. Returns None for non-substitution edits.
    #[getter]
    fn substitution_bases(&self) -> Option<(char, char)> {
        get_substitution_bases(&self.inner)
    }

    /// Get the number of sub-variants.
    ///
    /// Returns 1 for simple variants, N for alleles with N sub-variants.
    #[getter]
    fn num_variants(&self) -> usize {
        get_num_variants(&self.inner)
    }

    /// Get sub-variants as a list.
    ///
    /// For alleles, returns the constituent variants. For simple variants,
    /// returns a single-element list containing self.
    fn variants(&self) -> Vec<PyHgvsVariant> {
        match &self.inner {
            HgvsVariant::Allele(a) => a
                .variants
                .iter()
                .map(|v| PyHgvsVariant { inner: v.clone() })
                .collect(),
            _ => vec![self.clone()],
        }
    }

    /// Get the net indel length (bases gained or lost).
    ///
    /// - Substitution/inversion/identity: 0
    /// - Deletion: negative (e.g., -3 for a 3bp deletion)
    /// - Insertion: positive (length of inserted sequence)
    /// - Delins: inserted_length - deleted_span
    /// - Duplication: positive (span of duplicated region)
    ///
    /// Returns None if the length cannot be determined (e.g., uncertain
    /// inserted sequence, protein variants, or a `c.`/`n.`/`r.` range whose
    /// span needs the transcript's structure, such as `c.100+1_101-1` or
    /// `c.4398_*2`). There is no position 0, so `c.-1_1` spans 2 bases, and
    /// intronic offsets count: `c.100+5_100+7` spans 3. Deterministic net
    /// lengths outside the signed 64-bit range also return None.
    #[getter]
    fn indel_length(&self) -> Option<i64> {
        get_indel_length(&self.inner)
    }

    /// Check if this variant is an identity (no-change) variant.
    ///
    /// Returns true for variants with the `=` edit type.
    fn is_identity(&self) -> bool {
        is_identity(&self.inner)
    }

    /// Check if this variant causes a frameshift.
    ///
    /// Returns true if `indel_length` is known, non-zero and not a multiple
    /// of 3. Returns false for substitutions, inversions, identity edits, and
    /// when `indel_length` is None, including a `c.`/`n.`/`r.` range whose
    /// span needs the transcript's structure (`c.100+1_101-1`, `c.4398_*2`).
    fn is_frameshift(&self) -> bool {
        is_frameshift(&self.inner)
    }

    /// The coordinate axis (reference molecule / coordinate system) of this
    /// variant, or ``None`` if it has no single well-defined one.
    ///
    /// Returns an :class:`Axis` enum member. For a leaf variant this is its
    /// coordinate kind; for an allele (``ACC:c.[…]``) it is the axis shared by
    /// every member — so, unlike the deprecated ``is_*`` predicates, this works
    /// consistently whether or not the edit is wrapped in an allele.
    ///
    /// Returns ``None`` when there is no single axis: an empty or mixed-axis
    /// allele, a bare ``[0]``/``[?]`` marker, or an RNA-fusion ``::`` construct
    /// joining two different transcripts. A genome ring (``ACC:g.[seg1::seg2]``)
    /// is a single genomic accession, so it resolves to ``Axis.Genomic``.
    #[getter]
    fn axis(&self) -> Option<PyCoordinateAxis> {
        self.inner.coordinate_axis().map(PyCoordinateAxis::from)
    }

    /// Check if this is a genomic variant (g. prefix).
    ///
    /// .. deprecated::
    ///     Use the :attr:`axis` property instead, e.g.
    ///     ``variant.axis == Axis.Genomic``. Unlike this predicate, ``axis``
    ///     resolves the shared axis of an allele (``g.[…]``) rather than
    ///     returning ``False`` for every allele parent.
    fn is_genomic(&self, py: Python<'_>) -> PyResult<bool> {
        warn_axis_predicate_deprecated(py, "is_genomic")?;
        Ok(self.inner.coordinate_axis() == Some(CoordinateAxis::Genomic))
    }

    /// Check if this is a coding variant (c. prefix).
    ///
    /// .. deprecated::
    ///     Use the :attr:`axis` property instead, e.g.
    ///     ``variant.axis == Axis.Coding``.
    fn is_coding(&self, py: Python<'_>) -> PyResult<bool> {
        warn_axis_predicate_deprecated(py, "is_coding")?;
        Ok(self.inner.coordinate_axis() == Some(CoordinateAxis::Coding))
    }

    /// Check if this is a non-coding variant (n. prefix).
    ///
    /// .. deprecated::
    ///     Use the :attr:`axis` property instead, e.g.
    ///     ``variant.axis == Axis.NonCoding``.
    fn is_noncoding(&self, py: Python<'_>) -> PyResult<bool> {
        warn_axis_predicate_deprecated(py, "is_noncoding")?;
        Ok(self.inner.coordinate_axis() == Some(CoordinateAxis::NonCoding))
    }

    /// Check if this is a protein variant (p. prefix).
    ///
    /// .. deprecated::
    ///     Use the :attr:`axis` property instead, e.g.
    ///     ``variant.axis == Axis.Protein``.
    fn is_protein(&self, py: Python<'_>) -> PyResult<bool> {
        warn_axis_predicate_deprecated(py, "is_protein")?;
        Ok(self.inner.coordinate_axis() == Some(CoordinateAxis::Protein))
    }

    /// Check if this is an RNA variant (r. prefix).
    ///
    /// .. deprecated::
    ///     Use the :attr:`axis` property instead, e.g.
    ///     ``variant.axis == Axis.Rna``.
    fn is_rna(&self, py: Python<'_>) -> PyResult<bool> {
        warn_axis_predicate_deprecated(py, "is_rna")?;
        Ok(self.inner.coordinate_axis() == Some(CoordinateAxis::Rna))
    }

    /// Check if this is a mitochondrial variant (m. prefix).
    ///
    /// .. deprecated::
    ///     Use the :attr:`axis` property instead, e.g.
    ///     ``variant.axis == Axis.Mitochondrial``.
    fn is_mitochondrial(&self, py: Python<'_>) -> PyResult<bool> {
        warn_axis_predicate_deprecated(py, "is_mitochondrial")?;
        Ok(self.inner.coordinate_axis() == Some(CoordinateAxis::Mitochondrial))
    }

    /// Check if this is a substitution
    fn is_substitution(&self) -> bool {
        get_variant_edit_type(&self.inner) == "substitution"
    }

    /// Check if this is a deletion
    fn is_deletion(&self) -> bool {
        get_variant_edit_type(&self.inner) == "deletion"
    }

    /// Check if this is an insertion
    fn is_insertion(&self) -> bool {
        get_variant_edit_type(&self.inner) == "insertion"
    }

    /// Check if this is a duplication
    fn is_duplication(&self) -> bool {
        get_variant_edit_type(&self.inner) == "duplication"
    }

    /// Check if this is a deletion-insertion (delins)
    fn is_delins(&self) -> bool {
        get_variant_edit_type(&self.inner) == "delins"
    }

    /// Normalize this variant
    ///
    /// **WARNING**: This method uses built-in test data for reference sequences.
    /// For production use, create a Normalizer instance with your reference data.
    ///
    /// Args:
    ///
    /// Returns:
    ///     A new PyHgvsVariant representing the normalized variant
    #[pyo3(signature = ())]
    fn normalize(&self, py: Python<'_>) -> PyResult<PyHgvsVariant> {
        // No error-mode argument on this convenience method either; the lenient
        // default is stated rather than inherited (#1197).
        let config =
            NormalizeConfig::for_entry_point(ShuffleDirection::ThreePrime, ErrorConfig::lenient());
        // Note: Uses built-in test data. For production use, create a Normalizer with reference_json.
        let provider = JsonProvider::with_test_data();
        // Genome-less test data; surface the reduced-capability signal once per
        // process (#1012), pointing callers at a full manifest-backed Normalizer.
        emit_reduced_capability_warning(
            py,
            provider.has_genomic_data(),
            ProviderKind::TestData,
            "HgvsVariant.normalize()",
            "Normalizer.from_manifest(...)",
        )?;
        let normalizer = Normalizer::with_config(provider, config);

        let normalized = normalizer.normalize(&self.inner).map_err(|e| {
            ferro_typed(
                "NormalizationError",
                format!("Normalization error: {e}"),
                &e,
            )
        })?;

        Ok(PyHgvsVariant { inner: normalized })
    }

    /// Convert to a dictionary representation
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("string", self.inner.to_string())?;
        dict.set_item("variant_type", self.variant_type())?;
        if let Ok(ref_str) = self.reference() {
            dict.set_item("reference", ref_str)?;
        }
        dict.set_item("edit_type", self.edit_type())?;

        // Positional data
        if let Some(start) = get_variant_start(&self.inner) {
            dict.set_item("start", start)?;
        }
        if let Some(end) = get_variant_end(&self.inner) {
            dict.set_item("end", end)?;
        }
        if let Some(offset) = get_variant_offset(&self.inner) {
            dict.set_item("offset", offset)?;
        }

        // Edit details
        if let Some((ref_base, alt_base)) = get_substitution_bases(&self.inner) {
            dict.set_item("ref_base", ref_base)?;
            dict.set_item("alt_base", alt_base)?;
        }
        if let Some(indel_len) = get_indel_length(&self.inner) {
            dict.set_item("indel_length", indel_len)?;
        }

        // Allele info
        dict.set_item("num_variants", get_num_variants(&self.inner))?;

        Ok(dict)
    }

    /// Convert to JSON string
    fn to_json(&self) -> PyResult<String> {
        // Serialization infrastructure failure, not a variant-processing error:
        // there is no `FerroError`/code to lift, so this stays a plain
        // `RuntimeError` and is intentionally outside the typed hierarchy.
        serde_json::to_string(&self.inner)
            .map_err(|e| PyRuntimeError::new_err(format!("JSON serialization failed: {}", e)))
    }
}

/// Which reference backend a capability-surfacing pyclass was built from.
///
/// Surfaced to Python via `reference_summary()["provider_kind"]` so callers can
/// tell a limited build (`test_data` / `json`) apart from a full manifest-backed
/// build. Shared by every reference-backed surface: `Normalizer`,
/// `VariantProjector`, `EquivalenceChecker`, `BatchProcessor`, and
/// `CoordinateMapper`.
#[derive(Clone, Copy)]
enum ProviderKind {
    /// Built-in test data (constructed with no arguments).
    TestData,
    /// A `reference_json` file (`reference_json=...`). Labeled `"json"` because
    /// such a file may carry genomic-only data as well as transcripts;
    /// `has_genomic_data` remains the source of truth for capability.
    TranscriptsJson,
    /// A `ferro prepare` manifest (`from_manifest(...)`).
    Manifest,
}

impl ProviderKind {
    fn as_str(self) -> &'static str {
        match self {
            ProviderKind::TestData => "test_data",
            ProviderKind::TranscriptsJson => "json",
            ProviderKind::Manifest => "manifest",
        }
    }
}

/// Set once the reduced-capability `UserWarning` has been emitted for each
/// distinct message *variant*, so each variant fires at most once per process
/// regardless of how many limited reference-backed surfaces are constructed
/// (#1012 item 1). Keyed by variant — a throwaway test-data / `reference_json`
/// surface warning first must NOT suppress a genome-less *manifest* (a real
/// production misconfiguration) later in the same process, or vice versa: the
/// two carry different guidance and are independently actionable.
static REDUCED_CAPABILITY_WARNED_GENERIC: AtomicBool = AtomicBool::new(false);
static REDUCED_CAPABILITY_WARNED_MANIFEST: AtomicBool = AtomicBool::new(false);

/// Emit the shared one-time reduced-capability `UserWarning` used by every
/// Python entry point that can silently fall back to a genome-less reference
/// (#1012). Mirrors [`PyNormalizer::warn_if_reduced_capability`] but is reused
/// by the sibling surfaces (`VariantProjector`, `EquivalenceChecker`,
/// `BatchProcessor`, `CoordinateMapper`) and the free `normalize` functions.
///
/// `subject` names the surface in the message (e.g. `"VariantProjector"`);
/// `manifest_ctor` is the fully-qualified constructor to point callers at for
/// full capability (e.g. `"VariantProjector.from_manifest(...)"`). Each message
/// variant fires at most once per process, keyed by the per-variant flags
/// ([`REDUCED_CAPABILITY_WARNED_GENERIC`] / [`REDUCED_CAPABILITY_WARNED_MANIFEST`]),
/// so a limited test-data surface cannot mask a later genome-less manifest.
fn emit_reduced_capability_warning(
    py: Python<'_>,
    has_genomic_data: bool,
    kind: ProviderKind,
    subject: &str,
    manifest_ctor: &str,
) -> PyResult<()> {
    if has_genomic_data {
        return Ok(());
    }
    // Each message variant warns at most once — keyed on the same partition as
    // the message below (manifest vs test-data/reference_json), so a limited
    // test-data / reference_json surface does not consume the manifest variant's
    // one-shot slot (and vice versa).
    let warned_flag = match kind {
        ProviderKind::Manifest => &REDUCED_CAPABILITY_WARNED_MANIFEST,
        ProviderKind::TestData | ProviderKind::TranscriptsJson => {
            &REDUCED_CAPABILITY_WARNED_GENERIC
        }
    };
    if warned_flag.swap(true, Ordering::Relaxed) {
        return Ok(());
    }
    // Tailor the guidance to how the reference was built. Pointing a
    // `from_manifest(...)` caller back at `from_manifest(...)` is nonsense, so a
    // genome-less manifest gets a manifest-specific message; the test-data and
    // reference_json paths point at `from_manifest`.
    let message = match kind {
        ProviderKind::Manifest => format!(
            "{subject} manifest reference provides no genomic data: \
             genome-dependent operations will be limited. Ensure the prepared \
             reference includes a genome FASTA."
        ),
        ProviderKind::TestData | ProviderKind::TranscriptsJson => format!(
            "{subject} reference lacks genomic data: genome-dependent operations \
             will be limited (built-in test data and transcript-only reference_json \
             files carry no genome). Use {manifest_ctor} for full reference capability."
        ),
    };
    // If emitting the warning fails — most importantly when the process runs
    // under `warnings.simplefilter("error")`, so the warning is raised as an
    // exception — reset the once-per-process flag. Otherwise `swap(true, …)` above
    // would leave the flag set for a warning that never actually surfaced, and the
    // configured warning policy could be silently bypassed on a later attempt.
    // A NUL byte in the internally-built warning text is an internal invariant
    // violation, not a variant-processing error, so it stays a plain `RuntimeError`
    // outside the typed hierarchy.
    let emit = || -> PyResult<()> {
        let message = std::ffi::CString::new(message)
            .map_err(|e| PyRuntimeError::new_err(format!("invalid warning message: {e}")))?;
        PyErr::warn(py, &py.get_type::<PyUserWarning>(), &message, 1)
    };
    let result = emit();
    if result.is_err() {
        warned_flag.store(false, Ordering::Relaxed);
    }
    result
}

/// HGVS variant normalizer using a reference provider
/// A variant applied to its reference: the same window before and after (#1159).
#[pyclass(name = "AppliedVariant")]
pub struct PyAppliedVariant {
    inner: crate::spdi::AppliedVariant,
}

#[pymethods]
impl PyAppliedVariant {
    /// The accession every member acts on.
    #[getter]
    fn accession(&self) -> &str {
        &self.inner.accession
    }

    /// 0-based start of the window both sequences cover.
    #[getter]
    fn start(&self) -> u64 {
        self.inner.start
    }

    /// The reference bases over the window.
    #[getter]
    fn reference(&self) -> &str {
        &self.inner.reference
    }

    /// The same window after every member has been applied.
    #[getter]
    fn resulting(&self) -> &str {
        &self.inner.resulting
    }

    fn __repr__(&self) -> String {
        format!(
            "AppliedVariant(accession={:?}, start={}, reference={:?}, resulting={:?})",
            self.inner.accession, self.inner.start, self.inner.reference, self.inner.resulting
        )
    }
}

/// A reference/alternate pair over one window — the input `from_sequences`
/// takes and the output `to_sequences` produces.
#[pyclass(name = "SequencePair")]
pub struct PySequencePair {
    inner: crate::SequencePair,
}

#[pymethods]
impl PySequencePair {
    /// Build a pair from bases you already hold — a window out of a BAM, a VCF
    /// row, an aligner's output.
    ///
    /// `position` is 1-based and names the first base of `reference`.
    ///
    /// `window_is_final` is False on a pair built this way, which is the only
    /// honest answer: caller-supplied bases carry no evidence about whether
    /// their 3' edge is where the sequence stops or where the read did.
    ///
    /// Args:
    ///     accession: The sequence the window is on.
    ///     position: 1-based position of the window's first base.
    ///     reference: The reference bases over the window.
    ///     alternate: The observed bases over the same window.
    ///
    /// Raises:
    ///     NormalizationError: for a zero position, an empty reference, or a
    ///         symbol outside the IUPAC-IUBMB nucleotide set (`general.md:48`),
    ///         which `U` is excluded from here because this surface's axis is
    ///         DNA — exactly what `from_sequences` refuses, so a pair that
    ///         constructs is a pair that derives. The ambiguity codes (`Y`,
    ///         `R`, `S`, …) are admitted; real ClinVar rows carry them.
    ///         `X` and `-` are not, being alignment-only.
    #[new]
    #[pyo3(signature = (accession, position, reference, alternate))]
    #[pyo3(text_signature = "(accession, position, reference, alternate)")]
    fn new(
        accession: String,
        position: u64,
        reference: String,
        alternate: String,
    ) -> PyResult<Self> {
        crate::SequencePair::new(accession, position, reference, alternate)
            .map(|inner| Self { inner })
            .map_err(|e| ferro_typed("NormalizationError", format!("{e}"), &e))
    }

    /// Narrow this window to `[start, end]`, trimming matching bases only.
    ///
    /// The reference-free half of re-anchoring: use it to hold a derivation
    /// inside a region it must not leave. `None` leaves that edge where it is;
    /// both bounds are 1-based inclusive.
    ///
    /// It can only narrow — widening needs bases this object does not hold, so
    /// that is `Normalizer.reanchor`. And narrowing is not free: a bound that
    /// cuts an ambiguous run pulls the placement back to the bound, which is the
    /// point when the bound is a requirement and a footgun when it is
    /// arbitrary. The derivation reports it as `placement_bounded_by_window`.
    ///
    /// A narrowing that removes nothing is always accepted, which
    /// `Normalizer.reanchor` depends on: it narrows to the intersection before
    /// it widens, so a request that contains this window narrows by a no-op.
    ///
    /// Raises:
    ///     NormalizationError: for a bound that would widen the window, cut into
    ///         a base the two sequences disagree on, empty the reference, or put
    ///         start past end. Refuses rather than clamping in every case.
    #[pyo3(signature = (start=None, end=None))]
    #[pyo3(text_signature = "(start=None, end=None)")]
    fn trim_to(&self, start: Option<u64>, end: Option<u64>) -> PyResult<Self> {
        self.inner
            .trim_to(start, end)
            .map(|inner| Self { inner })
            .map_err(|e| ferro_typed("NormalizationError", format!("{e}"), &e))
    }

    /// Derive an HGVS description from this window.
    ///
    /// `from_sequences` over the four values this pair already carries, so a
    /// caller holding a pair — especially one just returned by `trim_to` or
    /// `reanchor` — does not re-spread them and cannot accidentally pair a
    /// pre-trim position with post-trim bases.
    ///
    /// Args:
    ///     max_grid_cells: As the free `from_sequences`.
    ///
    /// Returns:
    ///     DerivedDescription
    ///
    /// Raises:
    ///     ValueError: for a max_grid_cells of 0.
    ///     NormalizationError: as the free `from_sequences`.
    #[pyo3(signature = (*, max_grid_cells=None))]
    #[pyo3(text_signature = "(*, max_grid_cells=None)")]
    fn derive(
        &self,
        py: Python<'_>,
        max_grid_cells: Option<usize>,
    ) -> PyResult<PyDerivedDescription> {
        let options = from_sequences_options(max_grid_cells, ShuffleDirection::ThreePrime)?;
        let inner = self.inner.clone();
        // Detached for the reason given on the free `from_sequences`: the grid
        // is caller-tunable and unbounded by design.
        py.detach(|| inner.derive(&options))
            .map(|inner| PyDerivedDescription { inner })
            .map_err(|e| ferro_typed("NormalizationError", format!("{e}"), &e))
    }

    /// 1-based position of the last base of `reference`.
    #[getter]
    fn end(&self) -> u64 {
        self.inner.end()
    }

    /// The accession the window is on.
    #[getter]
    fn accession(&self) -> &str {
        &self.inner.accession
    }

    /// **1-based** position of the window's first base.
    ///
    /// Note this differs from `AppliedVariant.start`, which is 0-based. HGVS and
    /// VCF are both 1-based and this pair is what you hand `from_sequences`, so
    /// it is 1-based too.
    #[getter]
    fn position(&self) -> u64 {
        self.inner.position
    }

    /// The reference bases over the window.
    #[getter]
    fn reference(&self) -> &str {
        &self.inner.reference
    }

    /// The same window after the variant has been applied.
    #[getter]
    fn alternate(&self) -> &str {
        &self.inner.alternate
    }

    /// Whether the window is as wide 3' as it can usefully be — it ends where
    /// the pad asked, **or** where the sequence itself ends.
    ///
    /// So `True` is the ordinary answer, including for a variant near a sequence
    /// end where the pad was clipped: there was nothing further to read, so the
    /// roll is settled either way. `False` means the provider stopped short of
    /// both and the window may have cut an ambiguous run in half.
    ///
    /// Not "the full pad was served", despite what a pad-shaped name would
    /// suggest, and 3'-only — the 5' flank is prepended separately and is not
    /// reflected here.
    #[getter]
    fn window_is_final(&self) -> bool {
        self.inner.window_is_final
    }

    fn __repr__(&self) -> String {
        format!(
            "SequencePair(accession={:?}, position={}, reference={:?}, alternate={:?}, \
             window_is_final={})",
            self.inner.accession,
            self.inner.position,
            self.inner.reference,
            self.inner.alternate,
            if self.inner.window_is_final {
                "True"
            } else {
                "False"
            },
        )
    }

    /// Equality over all five fields, matching the Rust type's derived
    /// `PartialEq`.
    ///
    /// A `#[pyclass]` does not forward a derived `PartialEq`, so without this
    /// two pairs holding the same window compared unequal — by identity, which
    /// is the default and is never the answer a caller wants from a value
    /// object. It is one an assertion silently passes over (`assert a != b`),
    /// so it is pinned by a test rather than left to the `__repr__`.
    fn __eq__(&self, other: &Self) -> bool {
        self.inner == other.inner
    }

    /// Hash consistent with `__eq__`, making pairs usable as dict keys and set
    /// members.
    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        self.inner.accession.hash(&mut hasher);
        self.inner.position.hash(&mut hasher);
        self.inner.reference.hash(&mut hasher);
        self.inner.alternate.hash(&mut hasher);
        self.inner.window_is_final.hash(&mut hasher);
        hasher.finish()
    }
}

/// A derived description, plus the one caveat a window-local derivation owes
/// its caller.
#[pyclass(name = "DerivedDescription")]
pub struct PyDerivedDescription {
    inner: crate::DerivedDescription,
}

#[pymethods]
impl PyDerivedDescription {
    /// The description.
    #[getter]
    fn variant(&self) -> PyHgvsVariant {
        PyHgvsVariant {
            inner: self.inner.variant.clone(),
        }
    }

    /// Whether any member rests on an edge of the supplied window.
    ///
    /// **A "could move" flag, not an "is wrong" flag**, and conservative in that
    /// direction deliberately: the placement may lie against the edge of the
    /// bases supplied, so a wider window — or a `Normalizer.normalize` pass,
    /// which holds the reference — could move it.
    ///
    /// It is **not** "exactly and only when the answer is read-dependent". That
    /// wording was here and is measurably false: over a 4-base run a window
    /// flush with the tract is flagged and still gives the same answer a
    /// whole-sequence derivation gives. Telling the two apart needs the
    /// reference, which this derivation does not read, so it reports the
    /// uncertainty instead of resolving it. A flagged answer is never *wrong* —
    /// it denotes the same bases and carries the same canonical SPDI.
    #[getter]
    fn placement_bounded_by_window(&self) -> bool {
        self.inner.placement_bounded_by_window()
    }

    /// Whether a member rests on the window's **5' edge**.
    ///
    /// `placement_bounded_by_window` is `bounded_at_start or bounded_at_end`;
    /// this says whether the 5' side specifically is the one on an edge. A
    /// caller widening a window one side at a time reads it to decide whether
    /// widening 5' could move the answer — and, together with the window already
    /// starting at base 1, to recognise a placement pinned to the sequence start
    /// that no widening can move.
    #[getter]
    fn bounded_at_start(&self) -> bool {
        self.inner.bounded_at_start
    }

    /// Whether a member rests on the window's **3' edge**.
    ///
    /// The 3' counterpart of `bounded_at_start`; see it. A placement on the 3'
    /// edge of a window that already ends at the sequence's last base is settled
    /// by the sequence, not the window.
    #[getter]
    fn bounded_at_end(&self) -> bool {
        self.inner.bounded_at_end
    }

    fn __repr__(&self) -> String {
        format!(
            "DerivedDescription(variant={:?}, placement_bounded_by_window={}, \
             bounded_at_start={}, bounded_at_end={})",
            self.inner.variant.to_string(),
            if self.inner.placement_bounded_by_window() {
                "True"
            } else {
                "False"
            },
            if self.inner.bounded_at_start {
                "True"
            } else {
                "False"
            },
            if self.inner.bounded_at_end {
                "True"
            } else {
                "False"
            },
        )
    }
}

/// Resolve the keyword arguments the two `from_sequences` entry points share.
///
/// Takes a resolved [`ShuffleDirection`] rather than the keyword string so that
/// **both** callers can reach it: the free functions parse a string, while
/// `Normalizer::from_sequences` takes the direction off its own config. Shaped
/// around the first caller, the second forked it — and with it the refusal
/// message, which two Python tests pin by text.
///
/// `max_grid_cells=None` means "the default", which is what an unset keyword
/// should mean; `0` is rejected rather than silently admitting no grid at all,
/// since every non-trivial pair needs at least one cell and a caller writing it
/// has made a mistake this would otherwise hide behind an unrelated refusal.
fn from_sequences_options(
    max_grid_cells: Option<usize>,
    direction: ShuffleDirection,
) -> PyResult<crate::FromSequencesOptions> {
    let mut options = crate::FromSequencesOptions::default().with_direction(direction);
    if let Some(cells) = max_grid_cells {
        if cells == 0 {
            return Err(PyValueError::new_err(
                "max_grid_cells must be positive; 0 admits no alignment grid at all",
            ));
        }
        options = options.with_max_grid_cells(cells);
    }
    Ok(options)
}

/// Derive an HGVS description from a reference/alternate sequence pair.
///
/// The caller supplies the bases; this supplies the description. It reads **no
/// reference sequence**, so its output is a pure function of its arguments —
/// the same bases give the same description on any machine, against any
/// reference build, with no hidden input.
///
/// **Case is not a refusal.** Both sequences are upper-cased before anything
/// reads them, so a soft-masked (lower-case) window derives exactly what its
/// upper-case twin derives, and a masked reference against an upper-case
/// alternate is ordinary input rather than a mismatch.
///
/// This delivers the two normalization rules that are always achievable —
/// **conformant** and **deterministic** — and deliberately not the two that
/// need the reference, **recommended form** and **confluent**. So an output may
/// be 3'-shiftable further than a window-local function could shift it, which
/// is not a defect. Run `Normalizer.normalize` afterwards if you want it, or
/// `Normalizer.from_sequences(..., recommended_form=True)` to do both in one call.
///
/// Args:
///     accession: The sequence the window is on. A transcript or protein
///         accession is refused — a `g.` description on an `NM_` denotes
///         nothing.
///     position: **1-based** position of the window's first base.
///     reference: The reference bases over the window. Taken on trust and not
///         verified — verifying it would need the reference and would make the
///         provider a hidden input, costing exactly the determinism this
///         function exists to provide. Pass bases that are not the reference
///         and you get a faithful description of the pair you passed.
///     alternate: The observed bases over the same window.
///     max_grid_cells: Largest alignment grid, in cells, the partitioner will
///         build. Defaults to (4096 + 1) ** 2, about 310 MB at roughly 18
///         bytes a cell. Exceeding it raises rather than answering with a
///         weaker rule.
///
/// Returns:
///     HgvsVariant
///
/// Raises:
///     ValueError: for a `max_grid_cells` of 0, checked at the binding
///         before any derivation.
///     NormalizationError: for everything the derivation itself refuses — a
///         zero position, an empty reference, a non-nucleotide symbol, a
///         transcript or protein accession, a grid over budget, or an inserted
///         payload resting against the window's 5' edge with no anchor inside
///         it. A subclass of `FerroError` and `RuntimeError`.
///
/// The two classes are **not** one hierarchy, and no single class catches
/// both: the binding's `ValueError`s are raised by `PyValueError::new_err` and
/// are deliberately outside `FerroError`, which is the repository-wide split
/// between an argument-shape mistake and a variant-processing failure. To
/// handle everything this function can raise in one clause, catch
/// `(ValueError, ferro_hgvs.FerroError)` — or simply `Exception`. This doc said
/// `ferro_hgvs.FerroError` alone covered both; it does not, and
/// `test_the_two_refusal_classes_are_the_established_split` asserts it does
/// not.
///
/// Example:
///     >>> import ferro_hgvs
///     >>> str(ferro_hgvs.from_sequences("NC_000001.11", 1000, "AGCG", "AG"))
///     'NC_000001.11:g.1002_1003del'
#[pyfunction]
#[pyo3(signature = (accession, position, reference, alternate, *, max_grid_cells=None))]
#[pyo3(text_signature = "(accession, position, reference, alternate, *, max_grid_cells=None)")]
fn from_sequences(
    py: Python<'_>,
    accession: &str,
    position: u64,
    reference: &str,
    alternate: &str,
    max_grid_cells: Option<usize>,
) -> PyResult<PyHgvsVariant> {
    let options = from_sequences_options(max_grid_cells, ShuffleDirection::ThreePrime)?;
    // Detached even though no provider is touched: the work behind this call is
    // unbounded by design — the default budget admits a 4097x4097 grid, ~310 MB
    // and 16.8 M cells, and the docs invite raising it — so holding the GIL
    // would block every other Python thread for its duration. The sibling
    // `Normalizer::from_sequences` already detaches around the same derivation.
    // The `&str` arguments borrow Python-owned memory, so they are owned first.
    let (accession, reference, alternate) = (
        accession.to_string(),
        reference.to_string(),
        alternate.to_string(),
    );
    py.detach(|| crate::from_sequences(&accession, position, &reference, &alternate, &options))
        .map(|inner| PyHgvsVariant { inner })
        .map_err(|e| ferro_typed("NormalizationError", format!("{e}"), &e))
}

/// `from_sequences`, reporting also whether the derivation reached a window
/// edge.
///
/// Returns:
///     DerivedDescription with `variant`, `placement_bounded_by_window`, and the
///     two per-side flags it is the OR of — `bounded_at_start` and
///     `bounded_at_end`.
#[pyfunction]
#[pyo3(signature = (accession, position, reference, alternate, *, max_grid_cells=None))]
#[pyo3(text_signature = "(accession, position, reference, alternate, *, max_grid_cells=None)")]
fn from_sequences_detailed(
    py: Python<'_>,
    accession: &str,
    position: u64,
    reference: &str,
    alternate: &str,
    max_grid_cells: Option<usize>,
) -> PyResult<PyDerivedDescription> {
    let options = from_sequences_options(max_grid_cells, ShuffleDirection::ThreePrime)?;
    // Detached for the reason given on `from_sequences` above.
    let (accession, reference, alternate) = (
        accession.to_string(),
        reference.to_string(),
        alternate.to_string(),
    );
    py.detach(|| {
        crate::from_sequences_detailed(&accession, position, &reference, &alternate, &options)
    })
    .map(|inner| PyDerivedDescription { inner })
    .map_err(|e| ferro_typed("NormalizationError", format!("{e}"), &e))
}

#[pyclass(name = "Normalizer")]
pub struct PyNormalizer {
    provider: PyProvider,
    config: NormalizeConfig,
    kind: ProviderKind,
}

/// Every method below that reaches the provider runs its work inside
/// `py.detach`, so the GIL is released across the reference read (#1455).
///
/// The reads are not incidental: for a FASTA- or mmap-backed provider they are
/// file I/O, and `canonical_spdi` issues several as its window doubles through
/// a repeat tract. Held, the GIL serialises every other Python thread in the
/// process for that whole time. Measured as the share of its solo rate a
/// competing Python thread keeps while the call runs, all six entry points sat
/// at 0.13-0.30 before this change — at or below a Rust call known to hold the
/// GIL — and 1.21-1.49 after (`tests/python/test_issue_1455_gil_release.py`).
///
/// The shape is the same one `VariantProjector` already used: clone the owned
/// inputs — a `&PyHgvsVariant` borrows Python-owned memory and so cannot cross
/// into the closure — detach, and convert the result or the mapped error
/// afterwards, since `ferro_typed` builds a Python exception and needs the GIL
/// back. **Anything added here that touches the provider wants the same
/// treatment**; the test above is parametrized over the entry points, so a new
/// one has to be added to it.
#[pymethods]
impl PyNormalizer {
    /// Create a new normalizer
    ///
    /// Args:
    ///     reference_json: Path to a transcripts.json file for reference data.
    ///         If not provided, uses built-in test data (limited coverage,
    ///         **not suitable for production use**).
    ///     error_config: Optional ErrorConfig controlling reference-mismatch
    ///         handling (e.g. `ErrorConfig.strict()` to reject wrong-reference
    ///         variants). Defaults to lenient (warn and continue; a
    ///         wrong-reference substitution is preserved unchanged, not
    ///         auto-corrected).
    #[new]
    #[pyo3(signature = (reference_json=None, error_config=None))]
    fn new(
        py: Python<'_>,
        reference_json: Option<&str>,
        error_config: Option<&PyErrorConfig>,
    ) -> PyResult<Self> {
        // 3' is the only direction ferro shifts; there is no `direction=`
        // keyword to validate any more (`normalization-rules.md` rule 6).
        let config = NormalizeConfig::for_entry_point(
            ShuffleDirection::ThreePrime,
            error_config_or_default(error_config),
        );

        let (provider, kind) = match reference_json {
            Some(path) => (
                PyProvider::from_json(Path::new(path))?,
                ProviderKind::TranscriptsJson,
            ),
            None => (PyProvider::test_data(), ProviderKind::TestData),
        };

        let normalizer = Self {
            provider,
            config,
            kind,
        };
        normalizer.warn_if_reduced_capability(py)?;
        Ok(normalizer)
    }

    /// Create a normalizer from a reference manifest written by `ferro prepare`.
    ///
    /// Args:
    ///     manifest_path: Path to a manifest.json file (typically inside a
    ///         directory produced by `ferro prepare`).
    ///     error_config: Optional ErrorConfig controlling reference-mismatch
    ///         handling (e.g. `ErrorConfig.strict()` to reject wrong-reference
    ///         variants). Defaults to lenient (warn and continue; a
    ///         wrong-reference substitution is preserved unchanged, not
    ///         auto-corrected).
    ///
    /// Returns:
    ///     A Normalizer backed by a MultiFastaProvider.
    #[staticmethod]
    #[pyo3(signature = (manifest_path, error_config=None))]
    fn from_manifest(
        py: Python<'_>,
        manifest_path: &str,
        error_config: Option<&PyErrorConfig>,
    ) -> PyResult<Self> {
        let config = NormalizeConfig::for_entry_point(
            ShuffleDirection::ThreePrime,
            error_config_or_default(error_config),
        );
        let provider = PyProvider::from_manifest(Path::new(manifest_path))?;
        let normalizer = Self {
            provider,
            config,
            kind: ProviderKind::Manifest,
        };
        normalizer.warn_if_reduced_capability(py)?;
        Ok(normalizer)
    }

    /// Return `True` if the backing reference provides genomic sequence data.
    ///
    /// A build with no genomic data (`Normalizer()` test data or
    /// `Normalizer(reference_json=...)`) cannot perform genome-dependent
    /// normalization; use `Normalizer.from_manifest(...)` for full capability.
    fn has_genomic_data(&self) -> bool {
        self.provider.has_genomic_data()
    }

    /// Return `True` if the backing reference provides protein sequence data.
    fn has_protein_data(&self) -> bool {
        self.provider.has_protein_data()
    }

    /// Summarize the reference backend's capabilities as a dict.
    ///
    /// Keys:
    ///     provider_kind: One of "test_data", "json", or "manifest".
    ///     has_genomic_data: Whether genomic sequences are available.
    ///     has_protein_data: Whether protein sequences are available.
    fn reference_summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("provider_kind", self.kind.as_str())?;
        dict.set_item("has_genomic_data", self.provider.has_genomic_data())?;
        dict.set_item("has_protein_data", self.provider.has_protein_data())?;
        Ok(dict)
    }

    /// Parse an HGVS string
    fn parse(&self, hgvs_string: &str) -> PyResult<PyHgvsVariant> {
        parse(hgvs_string)
    }

    /// Convert a variant to SPDI, resolving edits that need the reference (#1159).
    ///
    /// The module-level `hgvs_to_spdi` does no reference lookup. It converts a
    /// `del` or `delins` that omits its bases to SPDI's length form
    /// (`NC_000001.11:100:2:`, the count without the bases, #2307), and raises
    /// `ProjectionError` on `inv` and `dup`, whose triples need the bases
    /// themselves, and on an unspelled `r.` deletion on a coding transcript,
    /// whose position needs the CDS start. This uses the reference this
    /// Normalizer already holds, resolves all of them and always writes the
    /// deleted bases.
    ///
    /// This preserves how the variant was written, so it is a transliteration and
    /// **not** an encoding-invariant key: a spanning `delins` and its decomposed
    /// allele give different answers, and a multi-member allele is not one triple
    /// at all and is refused. Use `canonical_spdi` for a key.
    ///
    /// Args:
    ///     variant: The variant to convert.
    ///
    /// Returns:
    ///     SpdiVariant
    fn to_spdi(&self, py: Python<'_>, variant: &PyHgvsVariant) -> PyResult<PySpdiVariant> {
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        let inner_variant = variant.inner.clone();
        py.detach(|| normalizer.to_spdi(&inner_variant))
            .map(|inner| PySpdiVariant { inner })
            .map_err(|e| ferro_typed("ProjectionError", format!("{e}"), &e))
    }

    /// An encoding-invariant SPDI key, derived from the bases the variant results
    /// in rather than from how it was written (#1159).
    ///
    /// Two descriptions on one accession that denote the same edit give the **same**
    /// key, whatever their spelling, member count or member order:
    ///
    ///     n.canonical_spdi(p("TEMPLATE:g.8_14delinsGATTA")) ==
    ///     n.canonical_spdi(p("TEMPLATE:g.[8A>G;9G>A;11C>T;13_14del]"))
    ///
    /// which is what makes it usable as a match key between two pipelines that
    /// spell variants differently. Normalized HGVS strings cannot serve for that,
    /// because normalization is not encoding-invariant for complex indels (#1157).
    ///
    /// The key is blunt-trimmed to the block that actually changed, which is
    /// deterministic and independent of how wide a span the input named. It is not
    /// claimed to be "maximally shifted" in the SPDI specification's sense —
    /// equality is the contract, not byte-compatibility with another
    /// implementation's canonical form.
    ///
    /// Args:
    ///     variant: The variant to key.
    ///
    /// Returns:
    ///     SpdiVariant
    ///
    /// Raises:
    ///     ProjectionError: if the variant has no single well-defined resulting
    ///         sequence — a trans/mosaic/chimeric or null allele, members on
    ///         different accessions, members that overlap, an edit SPDI cannot
    ///         represent, or a span wider than 100 000 bases.
    fn canonical_spdi(&self, py: Python<'_>, variant: &PyHgvsVariant) -> PyResult<PySpdiVariant> {
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        let inner_variant = variant.inner.clone();
        py.detach(|| normalizer.canonical_spdi(&inner_variant))
            .map(|inner| PySpdiVariant { inner })
            .map_err(|e| ferro_typed("ProjectionError", format!("{e}"), &e))
    }

    /// Apply a variant to the reference and return the window before and after
    /// (#1159).
    ///
    /// The ground truth for equivalence, and the more general primitive of the
    /// two: two descriptions denote the same edit exactly when they produce the
    /// same `resulting` bases. `canonical_spdi` is this reduced to a compact key.
    ///
    /// Args:
    ///     variant: The variant to apply.
    ///
    /// Returns:
    ///     AppliedVariant with `accession`, `start` (0-based), `reference` and
    ///     `resulting`.
    ///
    /// Raises:
    ///     ProjectionError: as `canonical_spdi`.
    fn apply_to_reference(
        &self,
        py: Python<'_>,
        variant: &PyHgvsVariant,
    ) -> PyResult<PyAppliedVariant> {
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        let inner_variant = variant.inner.clone();
        py.detach(|| normalizer.apply_to_reference(&inner_variant))
            .map(|inner| PyAppliedVariant { inner })
            .map_err(|e| ferro_typed("ProjectionError", format!("{e}"), &e))
    }

    /// Apply a variant to the reference and return the padded window as a
    /// reference/alternate pair — the inverse of `from_sequences`.
    ///
    /// This is what turns any HGVS description into `from_sequences` input, so a
    /// caller that already has descriptions needs no new plumbing to reach the
    /// derivation. It differs from `apply_to_reference` in three ways that all
    /// matter to that use: the position is **1-based**, both sides are padded,
    /// and it reports whether the window's 3' edge is settled
    /// (`window_is_final`).
    ///
    /// **That flag is not "the full pad was served"** — see its own doc. A
    /// window clipped by the *sequence end* served less than the full pad and
    /// is still settled, because there is nothing further to read. This
    /// paragraph said "reports whether the full pad was served" while the
    /// getter 500 lines below said it is not that, which is the literal reading
    /// a Python test asserted and failed, and is what renamed the field off
    /// `full_pad_served`.
    ///
    /// The pad is not decoration. `dup` typing reads the reference bases
    /// immediately 5' of an insertion point, so a member flush with the window's
    /// 5' edge comes back as an `ins` instead of a `dup` — measured over the cis
    /// confluence corpus, ten classes reached both spellings purely from how
    /// much flank their spans left them.
    ///
    /// Args:
    ///     variant: The variant to express as sequences.
    ///     pad: Flank in bases, on each side. Defaults to 128, matching the room
    ///         the normalizer's own derivation gives its 3' placement.
    ///
    /// Returns:
    ///     SequencePair with `accession`, `position` (1-based), `reference`,
    ///     `alternate` and `window_is_final`.
    ///
    /// Raises:
    ///     ProjectionError: as `apply_to_reference` — a variant with no single
    ///         well-defined resulting sequence, or a span the provider cannot
    ///         serve.
    #[pyo3(signature = (variant, pad=128))]
    #[pyo3(text_signature = "(variant, pad=128)")]
    fn to_sequences(
        &self,
        py: Python<'_>,
        variant: &PyHgvsVariant,
        pad: u64,
    ) -> PyResult<PySequencePair> {
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        let inner_variant = variant.inner.clone();
        py.detach(|| normalizer.to_sequences(&inner_variant, pad))
            .map(|inner| PySequencePair { inner })
            .map_err(|e| ferro_typed("ProjectionError", format!("{e}"), &e))
    }

    /// Move a window to `[start, end]`, padding from the reference or trimming,
    /// whichever each side needs.
    ///
    /// The reference-holding half of re-anchoring; `SequencePair.trim_to` is the
    /// pure half and can only narrow. `None` leaves that edge where it is; both
    /// bounds are 1-based inclusive.
    ///
    /// Use it to hold a derivation inside a region it must not leave — a target
    /// region, an amplicon, a tiling window — from whatever raw window each
    /// caller happens to have, **provided every such window overlaps the
    /// region**.
    ///
    /// **It moves a window's edges; it does not relocate the window.** Each edge
    /// may go outwards (padded from the reference) or inwards (trimmed), in any
    /// combination — but the requested window must overlap the pair's own, and
    /// the overlap must still hold the bases the two sequences disagree on. The
    /// changed bases exist only in the pair, so there is nothing to carry to a
    /// region the pair does not cover.
    ///
    /// The bases come back **upper-cased**, as from `to_sequences`: the flank is
    /// read from the provider and the rest is the caller's, so a soft-masked
    /// region would otherwise return a mixed-case pair no caller wrote.
    /// `SequencePair.trim_to`, which fetches nothing, leaves case alone.
    ///
    /// **Not the tool for making heterogeneous inputs agree in general.** That
    /// is already available and better: `Normalizer.from_sequences(...,
    /// recommended_form=True)`, or a round trip through `to_sequences`. Both reach the
    /// reference-anchored placement, which shifts as far as the sequence allows
    /// rather than as far as a chosen window allows. Anchoring to a window that
    /// cuts an ambiguous run makes every caller using that window agree with
    /// each other and disagree with the reference.
    ///
    /// Args:
    ///     pair: The window to move.
    ///     start: New 1-based first position, or None to leave it.
    ///     end: New 1-based last position, or None to leave it.
    ///
    /// Raises:
    ///     NormalizationError: for every refusal — a bound outside the sequence
    ///         (a start of 0, or an end past the last base; refused rather than
    ///         clamped back to the contig, because a caller who asked for bases
    ///         that do not exist has a bug upstream a clamp would hide), a
    ///         requested window disjoint from the pair's own, and anything
    ///         `SequencePair.trim_to` refuses on the narrowing side.
    ///
    /// This method raises **one** class. It is not `ReferenceDataError`, which
    /// this doc named until 2026-08-12 for the out-of-sequence bound: every
    /// error here is mapped through one `ferro_typed("NormalizationError", …)`,
    /// and `ferro_exception` resolves a class *name* rather than dispatching on
    /// the `FerroError` variant, so no input could ever produce the documented
    /// class. `ReferenceDataError` is this binding's class for failures loading
    /// reference data (`Normalizer(...)`, `from_manifest`, `prepare`, `check`),
    /// not for a per-call lookup — the sibling `normalize_variant` likewise
    /// raises `NormalizationError` for an unknown accession. Documenting the
    /// class that is raised keeps that convention; raising the documented one
    /// would make these the only per-call sites in the file that vary their
    /// class by error variant.
    #[pyo3(signature = (pair, start=None, end=None))]
    #[pyo3(text_signature = "(pair, start=None, end=None)")]
    fn reanchor(
        &self,
        py: Python<'_>,
        pair: &PySequencePair,
        start: Option<u64>,
        end: Option<u64>,
    ) -> PyResult<PySequencePair> {
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        let inner = pair.inner.clone();
        py.detach(|| normalizer.reanchor(&inner, start, end))
            .map(|inner| PySequencePair { inner })
            .map_err(|e| ferro_typed("NormalizationError", format!("{e}"), &e))
    }

    /// `from_sequences`, against this normalizer's reference.
    ///
    /// The free `ferro_hgvs.from_sequences` is a pure function of its arguments
    /// and so cannot range-check `position` — doing that needs the reference,
    /// which would make the provider a hidden input. This one holds a provider,
    /// so it does check, and refuses an interval running past the end of the
    /// sequence. It also offers `normalize`, which the free function cannot.
    ///
    /// Args:
    ///     accession: The sequence the window is on.
    ///     position: **1-based** position of the window's first base.
    ///     reference: The reference bases over the window.
    ///     alternate: The observed bases over the same window.
    ///     max_grid_cells: As the free function.
    ///     recommended_form: Route the derived description through `normalize`
    ///         to reach ferro's recommended, reference-anchored form before
    ///         returning it. Defaults to False, but prefer True unless you have
    ///         a reason not to: in an internal sweep of many synthetic shapes
    ///         `normalize` moved a meaningful share of derived descriptions
    ///         (repeat notation, reference-anchored
    ///         member re-derivation, and inversions spread across several
    ///         members). All three are the recommended-form and confluence rules
    ///         this design assigns to `normalize`, so False still yields a
    ///         conformant, deterministic description.
    ///
    /// Returns:
    ///     HgvsVariant
    ///
    /// Raises:
    ///     ValueError: for a `max_grid_cells` of 0. Checked at the binding,
    ///         before any derivation, and outside the `FerroError` hierarchy —
    ///         see the free function.
    ///     NormalizationError: everything else, including the two refusals this
    ///         method adds over the free function: an unknown accession, and an
    ///         interval running past the end of the sequence. Plus any refusal
    ///         from `normalize` when `recommended_form=True`.
    ///
    /// Those last two were documented as `ReferenceDataError` until 2026-08-12
    /// and never raised it — see `reanchor` for why this file maps a per-call
    /// failure to the method's own class rather than dispatching on the
    /// `FerroError` variant.
    #[pyo3(signature = (accession, position, reference, alternate, *, max_grid_cells=None, recommended_form=false))]
    #[pyo3(
        text_signature = "(accession, position, reference, alternate, *, max_grid_cells=None, recommended_form=False)"
    )]
    // `wrong_self_convention`: the name is the point. It matches
    // `ferro_hgvs.from_sequences`, the free function it is the reference-holding
    // sibling of, and the repository's `from` convention for a constructor-like
    // entry point. Renaming it to satisfy the lint would break the one
    // correspondence a caller navigates by.
    //
    // `too_many_arguments`: four are the variant, two are options and one is the
    // GIL token. The established handling in this file — three other bindings
    // carry the same allow — since the argument list is fixed by the Python
    // surface rather than chosen here.
    #[allow(clippy::wrong_self_convention, clippy::too_many_arguments)]
    fn from_sequences(
        &self,
        py: Python<'_>,
        accession: &str,
        position: u64,
        reference: &str,
        alternate: &str,
        max_grid_cells: Option<usize>,
        recommended_form: bool,
    ) -> PyResult<PyHgvsVariant> {
        let options = from_sequences_options(max_grid_cells, self.config.shuffle_direction)?;
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        // Owned before detaching: `&str` borrows Python-owned memory and cannot
        // cross into the closure. The same shape `VariantProjector` uses.
        let (accession, reference, alternate) = (
            accession.to_string(),
            reference.to_string(),
            alternate.to_string(),
        );
        py.detach(|| {
            normalizer.from_sequences(
                &accession,
                position,
                &reference,
                &alternate,
                &options,
                recommended_form,
            )
        })
        .map(|inner| PyHgvsVariant { inner })
        .map_err(|e| ferro_typed("NormalizationError", format!("{e}"), &e))
    }

    /// Re-derive a description from the bases it denotes: the "one canonical
    /// description per variant" round trip, as a single call.
    ///
    /// Prefer this over `normalize` when the input's spelling should carry no
    /// weight — it expresses the variant as its denoted bases and re-derives a
    /// description from those alone, so two spellings of one variant reach one
    /// result (confluence). `normalize` shifts and re-spells the *given*
    /// description across every axis; `rederive` re-derives from the sequence
    /// and so is genomic-only (`g.`, and `m.` on the two rCRS accessions).
    ///
    /// Args:
    ///     description: The HGVS description to re-derive. Its axis must be one
    ///         `from_sequences` emits — genomic `g.` (and `m.` on the two rCRS
    ///         mitochondrial accessions); any other is refused.
    ///     max_grid_cells: As `from_sequences`.
    ///     recommended_form: Route the re-derived description through `normalize`
    ///         before returning it. Defaults to False, which yields the
    ///         alignment-derived form (conformant + deterministic) rather than
    ///         ferro's recommended form. Set True for the recommended,
    ///         reference-anchored form.
    ///
    /// Returns:
    ///     The canonical HGVS description, as a string.
    ///
    /// Raises:
    ///     ParseError: `description` does not parse.
    ///     ValueError: for a `max_grid_cells` of 0, as `from_sequences`.
    ///     NormalizationError: everything else — a variant with no single
    ///         resulting sequence, a non-genomic axis, a grid over
    ///         `max_grid_cells`, or a placement still resting on the edge of the
    ///         widest window the loop reads (a repeat tract whose shift depends
    ///         on how much reference is read). Plus any refusal from `normalize`
    ///         when `recommended_form=True`. A refusal that a wider window would answer
    ///         — the pure insertion anchoring 5' of the window — is retried by
    ///         the loop rather than raised.
    #[pyo3(signature = (description, *, max_grid_cells=None, recommended_form=false))]
    #[pyo3(text_signature = "(description, *, max_grid_cells=None, recommended_form=False)")]
    fn rederive(
        &self,
        py: Python<'_>,
        description: &str,
        max_grid_cells: Option<usize>,
        recommended_form: bool,
    ) -> PyResult<String> {
        // Parsed before detaching, as in `normalize`: it touches no reference,
        // so it keeps the `ParseError` mapping a plain `?` rather than threading
        // a two-variant error enum through the closure.
        let variant = parse_hgvs(description)
            .map_err(|e| ferro_typed("ParseError", format!("Parse error: {e}"), &e))?;
        let options = from_sequences_options(max_grid_cells, self.config.shuffle_direction)?;
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        py.detach(|| normalizer.rederive(&variant, &options, recommended_form))
            .map(|inner| inner.to_string())
            .map_err(|e| ferro_typed("NormalizationError", format!("{e}"), &e))
    }

    /// Normalize an HGVS variant
    fn normalize_variant(
        &self,
        py: Python<'_>,
        variant: &PyHgvsVariant,
    ) -> PyResult<PyHgvsVariant> {
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        let inner_variant = variant.inner.clone();

        let normalized = py
            .detach(|| normalizer.normalize(&inner_variant))
            .map_err(|e| {
                ferro_typed(
                    "NormalizationError",
                    format!("Normalization error: {e}"),
                    &e,
                )
            })?;

        Ok(PyHgvsVariant { inner: normalized })
    }

    /// Parse and normalize an HGVS string
    fn normalize(&self, py: Python<'_>, hgvs_string: &str) -> PyResult<String> {
        // Parsed before detaching: it touches no reference, so it is not what
        // #1455 is about, and keeping it here leaves the `ParseError` mapping a
        // plain `?` instead of a two-variant error enum threaded through the
        // closure.
        let variant = parse_hgvs(hgvs_string)
            .map_err(|e| ferro_typed("ParseError", format!("Parse error: {e}"), &e))?;

        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());

        let normalized = py.detach(|| normalizer.normalize(&variant)).map_err(|e| {
            ferro_typed(
                "NormalizationError",
                format!("Normalization error: {e}"),
                &e,
            )
        })?;

        Ok(normalized.to_string())
    }

    /// Parse and normalize an HGVS string, surfacing any warnings.
    ///
    /// Closes #395 item 5: previously `NormalizationWarning` was Rust-only;
    /// Python callers had no access to RefSeqMismatch, OverlapConflict,
    /// PositionPastEnd, AxisClampApplied, or the other warning codes the
    /// normalizer emits.
    ///
    /// Strict-mode rejections still raise `RuntimeError` (matching the
    /// existing `normalize` method). Lenient/silent return a result
    /// with the warnings vec, which may be empty.
    fn normalize_with_warnings(
        &self,
        py: Python<'_>,
        hgvs_string: &str,
    ) -> PyResult<PyNormalizeResultWithWarnings> {
        // Parsed before detaching, as in `normalize`.
        let variant = parse_hgvs(hgvs_string)
            .map_err(|e| ferro_typed("ParseError", format!("Parse error: {e}"), &e))?;
        let normalizer = Normalizer::with_config(self.provider.clone(), self.config.clone());
        let result = py
            .detach(|| normalizer.normalize_with_diagnostics(&variant))
            .map_err(|e| {
                ferro_typed(
                    "NormalizationError",
                    format!("Normalization error: {e}"),
                    &e,
                )
            })?;
        Ok(PyNormalizeResultWithWarnings {
            result: PyHgvsVariant {
                inner: result.result,
            },
            warnings: result
                .warnings
                .iter()
                .map(PyNormalizationWarning::from)
                .collect(),
        })
    }
}

impl PyNormalizer {
    /// Emit a one-time `UserWarning` when the backing provider has no genomic
    /// data, so users silently landing on a reduced-capability build get a
    /// runtime signal (#1012 item 1). Fires at most once per process; the
    /// `JsonProvider` test-data and `transcripts.json` paths both lack genomic
    /// data, so both trigger it.
    fn warn_if_reduced_capability(&self, py: Python<'_>) -> PyResult<()> {
        emit_reduced_capability_warning(
            py,
            self.provider.has_genomic_data(),
            self.kind,
            "Normalizer",
            "Normalizer.from_manifest(...)",
        )
    }
}

/// Warning emitted by the normalizer.
///
/// Mirrors `crate::normalize::NormalizationWarning` but flattened for
/// Python: only the code, message, and a `String` representation of the
/// variant-specific fields are surfaced. Callers can pattern-match on
/// `code` for downstream branching (matches the convention used by the
/// W4004/W5001/W5002/etc. SVA codes).
#[pyclass(name = "NormalizationWarning", from_py_object)]
#[derive(Clone)]
pub struct PyNormalizationWarning {
    /// SVA code, e.g. `"REFSEQ_MISMATCH"` / `"OVERLAP_CONFLICTING_EDITS"` /
    /// `"POSITION_PAST_END"` / `"AXIS_CLAMP_APPLIED"` /
    /// `"CROSS_AXIS_VARIANT_NOT_SHUFFLED"` /
    /// `"CANONICAL_SPLIT_SKIPPED"`.
    #[pyo3(get)]
    pub code: String,
    /// Human-readable message.
    #[pyo3(get)]
    pub message: String,
}

impl From<&crate::normalize::NormalizationWarning> for PyNormalizationWarning {
    fn from(w: &crate::normalize::NormalizationWarning) -> Self {
        Self {
            code: w.code().to_string(),
            message: w.message().to_string(),
        }
    }
}

#[pymethods]
impl PyNormalizationWarning {
    fn __repr__(&self) -> String {
        format!("NormalizationWarning({}: {})", self.code, self.message)
    }
}

/// Result of `Normalizer.normalize_with_warnings`: the normalized
/// variant plus the warnings emitted during normalization.
#[pyclass(name = "NormalizeResultWithWarnings")]
pub struct PyNormalizeResultWithWarnings {
    /// The normalized variant.
    #[pyo3(get)]
    pub result: PyHgvsVariant,
    /// Warnings emitted during normalization (may be empty).
    #[pyo3(get)]
    pub warnings: Vec<PyNormalizationWarning>,
}

#[pymethods]
impl PyNormalizeResultWithWarnings {
    /// Returns true if any warnings were emitted.
    fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }

    fn __repr__(&self) -> String {
        format!(
            "NormalizeResultWithWarnings({} warning{})",
            self.warnings.len(),
            if self.warnings.len() == 1 { "" } else { "s" },
        )
    }
}

/// A diagnostic attached to a `MutalyzerResult`: ferro's warning `code` plus a
/// human-readable `message`.
///
/// Distinct from `NormalizationWarning`, whose codes are the stable SVA set:
/// besides the normalization diagnostics, a `MutalyzerResult` carries one
/// `<axis>_axis_declined` entry per axis that could not be derived, explaining
/// why that axis is `None`, and a `normalized_declined` entry when the
/// normalized form could not be computed.
#[pyclass(name = "MutalyzerWarning", from_py_object)]
#[derive(Clone)]
pub struct PyMutalyzerWarning {
    /// ferro's warning code: an SVA code such as `"REFSEQ_MISMATCH"`,
    /// `"<axis>_axis_declined"` (e.g. `"genomic_axis_declined"`), or
    /// `"normalized_declined"`.
    #[pyo3(get)]
    pub code: String,
    /// Human-readable message.
    #[pyo3(get)]
    pub message: String,
}

#[pymethods]
impl PyMutalyzerWarning {
    fn __repr__(&self) -> String {
        format!("MutalyzerWarning({}: {})", self.code, self.message)
    }
}

/// A Mutalyzer-style, multi-axis view of a variant, computed by ferro.
///
/// Returned by `VariantProjector.mutalyzer`. Bundles the input's normalized
/// form and its g./c./n./r./p. axes into one object, in a shape familiar to
/// Mutalyzer users. Each axis attribute is the rendered HGVS string, or `None`
/// when that axis is not derivable from the input and reference.
///
/// Interface-compatible, not output-compatible: the values are ferro's own
/// spec-grounded normalization and projection, so they can differ from what
/// Mutalyzer would emit — that is expected, not a bug.
#[pyclass(name = "MutalyzerResult")]
pub struct PyMutalyzerResult {
    inner: crate::project::MutalyzerResult,
}

#[pymethods]
impl PyMutalyzerResult {
    /// The input description, echoed verbatim.
    #[getter]
    fn input(&self) -> String {
        self.inner.input.clone()
    }

    /// The input normalized on its own coordinate axis, or `None`.
    #[getter]
    fn normalized(&self) -> Option<String> {
        self.inner.normalized.clone()
    }

    /// The genomic (`g.`) description, or `None`.
    #[getter]
    fn genomic(&self) -> Option<String> {
        self.inner.genomic.clone()
    }

    /// The coding (`c.`) description, or `None`.
    #[getter]
    fn coding(&self) -> Option<String> {
        self.inner.coding.clone()
    }

    /// The non-coding transcript (`n.`) description, or `None`.
    #[getter]
    fn noncoding(&self) -> Option<String> {
        self.inner.noncoding.clone()
    }

    /// The predicted RNA consequence (`r.`), or `None`.
    #[getter]
    fn rna(&self) -> Option<String> {
        self.inner.rna.clone()
    }

    /// The predicted protein consequence (`p.`), or `None`.
    #[getter]
    fn protein(&self) -> Option<String> {
        self.inner.protein.clone()
    }

    /// The gene symbol, or `None`.
    #[getter]
    fn gene_symbol(&self) -> Option<String> {
        self.inner.gene_symbol.clone()
    }

    /// The transcript the axes were resolved against.
    #[getter]
    fn transcript_id(&self) -> String {
        self.inner.transcript_id.clone()
    }

    /// Diagnostics for this result, each carrying ferro's warning `code` and a
    /// human-readable `message`: the normalization diagnostics, then one
    /// `<axis>_axis_declined` entry per axis that could not be derived, and a
    /// `normalized_declined` entry when the normalized form could not be
    /// computed. Empty when the input normalized cleanly and every axis was
    /// derived.
    #[getter]
    fn warnings(&self) -> Vec<PyMutalyzerWarning> {
        self.inner
            .warnings
            .iter()
            .map(|w| PyMutalyzerWarning {
                code: w.code.clone(),
                message: w.message.clone(),
            })
            .collect()
    }

    /// True if any warnings were emitted for this result.
    fn has_warnings(&self) -> bool {
        !self.inner.warnings.is_empty()
    }

    /// A plain, aligned, Mutalyzer-familiar text block. Absent axes show as `-`.
    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        format!(
            "MutalyzerResult(input={:?}, normalized={:?}, genomic={:?}, coding={:?}, protein={:?}, transcript={:?})",
            self.inner.input,
            self.inner.normalized,
            self.inner.genomic,
            self.inner.coding,
            self.inner.protein,
            self.inner.transcript_id
        )
    }
}

// ============================================================================
// VariantProjector
// ============================================================================

#[pyclass(name = "VariantProjection")]
pub struct PyVariantProjection {
    inner: crate::project::VariantProjection,
    /// Render style copied from the producing projector (#1050); used by
    /// `p_name` and as the fallback for `p_name_styled`.
    render_style: crate::hgvs::location::ProteinRenderStyle,
}

#[pymethods]
impl PyVariantProjection {
    /// The normalized g. variant as an HGVS string (None when no genomic
    /// representation is available — e.g. a bare-`NM_` coding input with no
    /// genome alignment; see #498).
    #[getter]
    fn g_name(&self) -> Option<String> {
        self.inner.genomic.as_ref().map(|v| v.to_string())
    }

    /// The c./n. variant as an HGVS string (None when projection skipped).
    #[getter]
    fn c_name(&self) -> Option<String> {
        self.inner.coding.as_ref().map(|v| v.to_string())
    }

    /// The n. (transcript-relative) variant as an HGVS string. Populated for
    /// both coding transcripts (derived genome-free from the c. form) and
    /// non-coding transcripts; None when no transcript coordinate is available
    /// (e.g. an empty allele).
    #[getter]
    fn n_name(&self) -> Option<String> {
        self.inner.noncoding.as_ref().map(|v| v.to_string())
    }

    /// The p. variant as an HGVS string (None for intronic, UTR, non-coding, or
    /// non-substitution edits). Rendered in the projector's configured style
    /// (#1050; default `Ter` / three-letter).
    #[getter]
    fn p_name(&self) -> Option<String> {
        self.inner
            .protein
            .as_ref()
            .map(|v| v.to_styled_string(self.render_style))
    }

    /// The p. variant rendered with an explicit style, overriding the
    /// projector's default per call (#1050). `None` arguments fall back to the
    /// stored style, so callers can override just one axis. Returns `None` in
    /// exactly the cases `p_name` does.
    #[pyo3(signature = (protein_stop=None, amino_acid_code=None))]
    fn p_name_styled(
        &self,
        protein_stop: Option<&str>,
        amino_acid_code: Option<&str>,
    ) -> PyResult<Option<String>> {
        let stop = match protein_stop {
            Some(s) => parse_protein_stop_or_raise(s)?,
            None => self.render_style.stop,
        };
        let aa_code = match amino_acid_code {
            Some(s) => parse_amino_acid_code_or_raise(s)?,
            None => self.render_style.aa_code,
        };
        let style = crate::hgvs::location::ProteinRenderStyle { stop, aa_code };
        Ok(self
            .inner
            .protein
            .as_ref()
            .map(|v| v.to_styled_string(style)))
    }

    /// The predicted r. variant as an HGVS string, or `None`.
    #[getter]
    fn r_name(&self) -> Option<String> {
        self.inner.rna.as_ref().map(|v| v.to_string())
    }

    /// Warnings emitted while normalizing the input for this projection (e.g. an
    /// auto-corrected reference-sequence mismatch). Empty when the input
    /// normalized cleanly. Mirrors `Normalizer.normalize_with_warnings`, making
    /// the same diagnostics reachable off a projection (#1018).
    #[getter]
    fn warnings(&self) -> Vec<PyNormalizationWarning> {
        self.inner
            .normalization_warnings
            .iter()
            .map(PyNormalizationWarning::from)
            .collect()
    }

    /// True if any normalization warnings were emitted for this projection.
    fn has_warnings(&self) -> bool {
        !self.inner.normalization_warnings.is_empty()
    }

    #[getter]
    fn transcript_id(&self) -> String {
        self.inner.transcript_id.clone()
    }

    #[getter]
    fn gene_symbol(&self) -> Option<String> {
        self.inner.gene_symbol.clone()
    }

    /// True if the variant is a frameshift.
    ///
    /// For a single variant with a predicted protein this is whether that
    /// protein is a frameshift form (`p.(...fs...)`). Without one it is whether
    /// the net nucleotide length is known, non-zero and not a multiple of 3,
    /// read from the `c.`/`n.` form, or from the variant's `g.` form whenever
    /// the `c.` length is unknown (`c.9_10+3del` -> `g.1008_1012del`, 5 bases),
    /// even when no `g.` axis is exposed. That count does not model splicing
    /// or the CDS reading frame. Direct `n.`/`r.` projections on non-coding
    /// transcripts, poly-A fallback projections and whole-arm terminus
    /// projections always return false without evaluating the length. For an
    /// allele the flag comes from the combined consequence or net CDS-frame
    /// length where one is known, else the OR of the members' flags.
    #[getter]
    fn is_frameshift(&self) -> bool {
        self.inner.is_frameshift
    }

    #[getter]
    fn is_intronic(&self) -> bool {
        self.inner.is_intronic
    }

    #[getter]
    fn is_utr(&self) -> bool {
        self.inner.is_utr
    }

    fn __repr__(&self) -> String {
        format!(
            "VariantProjection(g={:?}, c={:?}, n={:?}, p={:?}, r={:?}, transcript={:?})",
            self.g_name(),
            self.c_name(),
            self.n_name(),
            self.p_name(),
            self.r_name(),
            self.transcript_id()
        )
    }

    /// Value equality over the full projection contents (all projected axes,
    /// flags, and normalization warnings), so projections compare by value
    /// rather than identity.
    ///
    /// The canonical key is the inner value's `Debug` rendering: it is complete
    /// and deterministic within a build, and avoids deriving `Eq`/`Hash` on the
    /// whole `VariantProjection` — which would cascade onto types that do not
    /// currently need them (`NormalizationWarning`). The same `Debug`-key
    /// approach is used for `ProteinEffect`, whose `AminoAcidChange` field is
    /// likewise not `Eq`.
    ///
    /// `render_style` is deliberately excluded from the key (#1050): it is a
    /// rendering preference for `p_name`/`p_name_styled`, not part of the
    /// variant's identity, so two projections that differ only in render style
    /// compare equal and hash the same.
    fn __eq__(&self, other: &Self) -> bool {
        format!("{:?}", self.inner) == format!("{:?}", other.inner)
    }

    /// Hash consistent with `__eq__`, making projections usable as dict keys and
    /// set members.
    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        format!("{:?}", self.inner).hash(&mut hasher);
        hasher.finish()
    }
}

#[pyclass(name = "VariantProjector")]
pub struct PyVariantProjector {
    inner: crate::project::VariantProjector<PyProvider>,
    /// How the backing reference was built (#1012). Captured at construction
    /// because the provider is moved into `inner`.
    kind: ProviderKind,
    /// Whether the backing reference carries genomic sequence data. Captured at
    /// construction so `reference_summary()` need not reach into `inner`.
    has_genomic_data: bool,
    /// Whether the backing reference carries protein sequence data.
    has_protein_data: bool,
    /// Default protein render style applied to `p_name` on projections this
    /// projector produces (#1050).
    render_style: crate::hgvs::location::ProteinRenderStyle,
}

#[pymethods]
impl PyVariantProjector {
    /// Create a variant projector.
    ///
    /// Args:
    ///     reference_json: Path to a transcripts.json file. If None, uses
    ///         built-in test data (limited; not for production).
    ///         ("3prime" or "5prime").
    ///     assembly: Optional genome-build override ("GRCh37"/"GRCh38", or the
    ///         aliases "hg19"/"hg38") for build-agnostic inputs. A bare NG_/LRG_
    ///         input carries no build; this fills one in. An input whose
    ///         accession already encodes a build (NC_*.10/.11) keeps it.
    ///     protein_stop: Stop-codon spelling for rendered p. names — "ter"
    ///         (default) or "star" (`*`).
    ///     amino_acid_code: Amino-acid code width for rendered p. names —
    ///         "three" (default) or "one".
    ///     error_config: Optional ErrorConfig controlling reference-mismatch
    ///         handling (e.g. `ErrorConfig.strict()` to reject wrong-reference
    ///         variants). Defaults to lenient (warn and continue; a
    ///         wrong-reference substitution is preserved unchanged, not
    ///         auto-corrected).
    #[new]
    #[pyo3(signature = (reference_json=None, assembly=None, protein_stop="ter", amino_acid_code="three", error_config=None))]
    fn new(
        py: Python<'_>,
        reference_json: Option<&str>,
        assembly: Option<&str>,
        protein_stop: &str,
        amino_acid_code: &str,
        error_config: Option<&PyErrorConfig>,
    ) -> PyResult<Self> {
        // Validate boundary args BEFORE loading any reference (a bad path must
        // not mask an invalid assembly/protein_stop/amino_acid_code ValueError).
        let (config, assembly_build) = parse_projector_boundary_args(assembly, error_config)?;
        let render_style = parse_render_style_or_raise(protein_stop, amino_acid_code)?;
        let (provider, kind) = match reference_json {
            Some(path) => (
                PyProvider::from_json(Path::new(path))?,
                ProviderKind::TranscriptsJson,
            ),
            None => (PyProvider::test_data(), ProviderKind::TestData),
        };
        Self::from_provider(py, provider, config, assembly_build, kind, render_style)
    }

    /// Create a projector from a ferro-prepare manifest (preferred for
    /// production — uses MultiFastaProvider with cdot data).
    ///
    /// Args:
    ///     manifest_path: Path to a ferro-prepare manifest.json.
    ///         ("3prime" or "5prime").
    ///     assembly: Optional genome-build override ("GRCh37"/"GRCh38", or the
    ///         aliases "hg19"/"hg38") for build-agnostic inputs.
    ///     protein_stop: Stop-codon spelling for rendered p. names — "ter"
    ///         (default) or "star" (`*`).
    ///     amino_acid_code: Amino-acid code width for rendered p. names —
    ///         "three" (default) or "one".
    ///     error_config: Optional ErrorConfig controlling reference-mismatch
    ///         handling (e.g. `ErrorConfig.strict()` to reject wrong-reference
    ///         variants). Defaults to lenient (warn and continue; a
    ///         wrong-reference substitution is preserved unchanged, not
    ///         auto-corrected).
    #[staticmethod]
    #[pyo3(signature = (manifest_path, assembly=None, protein_stop="ter", amino_acid_code="three", error_config=None))]
    fn from_manifest(
        py: Python<'_>,
        manifest_path: &str,
        assembly: Option<&str>,
        protein_stop: &str,
        amino_acid_code: &str,
        error_config: Option<&PyErrorConfig>,
    ) -> PyResult<Self> {
        // Validate boundary args before loading the manifest (see `new`).
        let (config, assembly_build) = parse_projector_boundary_args(assembly, error_config)?;
        let render_style = parse_render_style_or_raise(protein_stop, amino_acid_code)?;
        let provider = PyProvider::from_manifest(Path::new(manifest_path))?;
        Self::from_provider(
            py,
            provider,
            config,
            assembly_build,
            ProviderKind::Manifest,
            render_style,
        )
    }

    /// Return `True` if the backing reference provides genomic sequence data.
    ///
    /// A projector without genomic data (built-in test data or a transcript-only
    /// `reference_json`) cannot `project_to_genomic`; use
    /// `VariantProjector.from_manifest(...)` for full capability.
    fn has_genomic_data(&self) -> bool {
        self.has_genomic_data
    }

    /// Return `True` if the backing reference provides protein sequence data.
    fn has_protein_data(&self) -> bool {
        self.has_protein_data
    }

    /// Summarize the reference backend's capabilities as a dict.
    ///
    /// Keys:
    ///     provider_kind: One of "test_data", "json", or "manifest".
    ///     has_genomic_data: Whether genomic sequences are available.
    ///     has_protein_data: Whether protein sequences are available.
    fn reference_summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("provider_kind", self.kind.as_str())?;
        dict.set_item("has_genomic_data", self.has_genomic_data)?;
        dict.set_item("has_protein_data", self.has_protein_data)?;
        Ok(dict)
    }

    /// Project a g. HGVS string onto a target transcript.
    fn project(
        &self,
        py: Python<'_>,
        hgvs_string: &str,
        transcript: &str,
    ) -> PyResult<PyVariantProjection> {
        let hgvs_string = hgvs_string.to_string();
        let transcript = transcript.to_string();
        let result = py.detach(|| self.inner.project(&hgvs_string, &transcript));
        result
            .map(|inner| PyVariantProjection {
                inner,
                render_style: self.render_style,
            })
            .map_err(|e| ferro_typed("ProjectionError", format!("Projection error: {e}"), &e))
    }

    /// Produce a Mutalyzer-style, multi-axis view of a variant.
    ///
    /// Bundles the input's normalized form and its g./c./n./r./p. axes into one
    /// `MutalyzerResult`, in a shape familiar to Mutalyzer users. Unlike
    /// `project` (which selects an axis via the caller), this returns every
    /// derivable axis at once.
    ///
    /// Interface-compatible, not output-compatible: the values are ferro's own
    /// spec-grounded normalization and projection and can differ from
    /// Mutalyzer's — that is expected.
    ///
    /// Args:
    ///     hgvs_string: The variant description to view.
    ///     transcript: The transcript to resolve the axes against.
    fn mutalyzer(
        &self,
        py: Python<'_>,
        hgvs_string: &str,
        transcript: &str,
    ) -> PyResult<PyMutalyzerResult> {
        let hgvs_string = hgvs_string.to_string();
        let transcript = transcript.to_string();
        // Render the p. axis in this projector's configured style (#1050), so a
        // projector built with `protein_stop`/`amino_acid_code` gets the styled
        // protein here too — not the default Ter/three-letter form.
        let render_style = self.render_style;
        let result = py.detach(|| {
            self.inner
                .mutalyzer(&hgvs_string, &transcript, render_style)
        });
        result
            .map(|inner| PyMutalyzerResult { inner })
            .map_err(|e| ferro_typed("ProjectionError", format!("Projection error: {e}"), &e))
    }

    /// Parse, normalize, and project a g. HGVS string onto ALL overlapping
    /// transcripts.
    ///
    /// Returns projections in clinical priority order (MANE Select first).
    /// Individual transcript failures are skipped unless every retained candidate
    /// refuses an unsafe raw PAR-Y identity; that case raises ProjectionError.
    /// Mixed failures of different kinds remain suppressed, even without a success.
    ///
    /// Args:
    ///     hgvs_string: A g. HGVS variant string.
    ///
    /// Returns:
    ///     List of VariantProjection objects, one per overlapping transcript.
    ///     Empty list when no transcripts overlap the variant.
    ///
    /// Raises:
    ///     ProjectionError: If parsing, normalization or enumeration fails, or every
    ///         retained candidate refuses an unsafe raw PAR-Y identity.
    fn project_all(&self, py: Python<'_>, hgvs_string: &str) -> PyResult<Vec<PyVariantProjection>> {
        let hgvs_string = hgvs_string.to_string();
        let result = py.detach(|| self.inner.project_all(&hgvs_string));
        result
            .map(|projections| {
                projections
                    .into_iter()
                    .map(|inner| PyVariantProjection {
                        inner,
                        render_style: self.render_style,
                    })
                    .collect()
            })
            .map_err(|e| ferro_typed("ProjectionError", format!("Projection error: {e}"), &e))
    }

    /// Normalize and project an already-parsed g. variant onto a transcript.
    ///
    /// Equivalent to `project(str(variant), transcript)` but skips the
    /// re-parse — useful when a Python caller has already produced an
    /// `HgvsVariant` via `ferro_hgvs.parse(...)` or as the result of an
    /// earlier projection / conversion step.
    ///
    /// Args:
    ///     variant: An HgvsVariant (g.). Will be normalized before projection.
    ///     transcript: Transcript accession (e.g., "NM_000088.3").
    ///
    /// Returns:
    ///     VariantProjection with g./c./p. representations and flags.
    ///
    /// Raises:
    ///     RuntimeError: If normalization or projection fails.
    fn project_variant(
        &self,
        py: Python<'_>,
        variant: &PyHgvsVariant,
        transcript: &str,
    ) -> PyResult<PyVariantProjection> {
        let inner_variant = variant.inner.clone();
        let transcript = transcript.to_string();
        let result = py.detach(|| self.inner.project_variant(&inner_variant, &transcript));
        result
            .map(|inner| PyVariantProjection {
                inner,
                render_style: self.render_style,
            })
            .map_err(|e| ferro_typed("ProjectionError", format!("Projection error: {e}"), &e))
    }

    /// Normalize and project an already-parsed g. variant onto ALL
    /// overlapping transcripts.
    ///
    /// Equivalent to `project_all(str(variant))` but skips the re-parse, with the
    /// same error handling, including all-retained-candidates PAR-Y identity refusal.
    ///
    /// Args:
    ///     variant: An HgvsVariant (g.). Will be normalized before projection.
    ///
    /// Returns:
    ///     List of VariantProjection objects in clinical priority order.
    ///     Empty list when no transcripts overlap the variant.
    ///
    /// Raises:
    ///     RuntimeError: If normalization or projection fails.
    fn project_variant_all(
        &self,
        py: Python<'_>,
        variant: &PyHgvsVariant,
    ) -> PyResult<Vec<PyVariantProjection>> {
        let inner_variant = variant.inner.clone();
        let result = py.detach(|| self.inner.project_variant_all(&inner_variant));
        result
            .map(|projections| {
                projections
                    .into_iter()
                    .map(|inner| PyVariantProjection {
                        inner,
                        render_style: self.render_style,
                    })
                    .collect()
            })
            .map_err(|e| ferro_typed("ProjectionError", format!("Projection error: {e}"), &e))
    }

    /// Project an already-normalized g. variant onto a single transcript,
    /// skipping the normalization step.
    ///
    /// This is more efficient than `project` when the caller has pre-normalized
    /// the variant and wants to project it against many transcripts.
    ///
    /// **Warning**: passing a non-normalized variant will produce coordinates
    /// that may not match other tools' canonical form.
    ///
    /// Args:
    ///     variant: An already-normalized HgvsVariant.
    ///     transcript: Transcript accession (e.g., "NM_000088.3").
    ///
    /// Returns:
    ///     VariantProjection with g./c./p. representations and flags.
    ///
    /// Raises:
    ///     RuntimeError: If projection fails.
    fn project_normalized(
        &self,
        py: Python<'_>,
        variant: &PyHgvsVariant,
        transcript: &str,
    ) -> PyResult<PyVariantProjection> {
        let inner_variant = variant.inner.clone();
        let transcript = transcript.to_string();
        let result = py.detach(|| self.inner.project_normalized(&inner_variant, &transcript));
        result
            .map(|inner| PyVariantProjection {
                inner,
                render_style: self.render_style,
            })
            .map_err(|e| ferro_typed("ProjectionError", format!("Projection error: {e}"), &e))
    }

    /// Project an already-normalized g. variant onto ALL overlapping
    /// transcripts, skipping re-normalization.
    ///
    /// Callers that pre-normalize once and then fan-out should use this method
    /// to avoid repeated normalization overhead. Error handling matches project_all,
    /// including all-retained-candidates PAR-Y identity refusal.
    ///
    /// Args:
    ///     variant: An already-normalized HgvsVariant.
    ///
    /// Returns:
    ///     List of VariantProjection objects in clinical priority order.
    ///     Empty list when no transcripts overlap the variant.
    ///
    /// Raises:
    ///     RuntimeError: If projection fails.
    fn project_normalized_all(
        &self,
        py: Python<'_>,
        variant: &PyHgvsVariant,
    ) -> PyResult<Vec<PyVariantProjection>> {
        let inner_variant = variant.inner.clone();
        let result = py.detach(|| self.inner.project_normalized_all(&inner_variant));
        result
            .map(|projections| {
                projections
                    .into_iter()
                    .map(|inner| PyVariantProjection {
                        inner,
                        render_style: self.render_style,
                    })
                    .collect()
            })
            .map_err(|e| ferro_typed("ProjectionError", format!("Projection error: {e}"), &e))
    }

    /// Project a transcript-coordinate variant (c./n./r.) onto its parent
    /// genomic reference and return a `Genome`-kind HgvsVariant.
    ///
    /// The output `g.` variant carries the parent NG/NC `Accession` stored in
    /// the input's `Accession.genomic_context` (e.g.
    /// `NG_007485.1(NM_000077.4):c.161_162insATC` projects onto
    /// `NG_007485.1:g.28294_28295insATC`).
    ///
    /// By default (`normalize=True`) the result is the projector-normalized
    /// genomic form — what most callers want; a `Genome` input is canonicalized
    /// too. That is the spec-canonical, 3'-shifted form (e.g. a non-3'-most
    /// `g.1003del` in a poly-A run → `g.1007del`); 3' is the only direction
    /// ferro shifts. Pass `normalize=False` to get the raw pivot,
    /// which intentionally does not normalize its input (#785): a non-canonical
    /// input then yields a non-canonical genomic output, and a `Genome` input
    /// passes through unchanged (idempotent). (#867)
    ///
    /// Limitations:
    ///   - `Allele` inputs are rejected pending #328.
    ///   - Plus-strand `Base::U` in r. inputs is forwarded verbatim into the
    ///     g. output; callers should pre-translate U→T.
    ///   - Intronic offsets on non-coding transcripts are rejected pending
    ///     #332.
    ///
    /// Args:
    ///     variant: A c./n./r./g. HgvsVariant. Transcript-coord variants must
    ///         have a `genomic_context` (NG/NC parent reference) on their
    ///         `Accession`.
    ///     normalize: When True (default), return the projector-normalized
    ///         genomic form (spec-canonical 3'-shifted for the default
    ///         3'-shifted); when False, return the raw un-normalized
    ///         pivot.
    ///
    /// Returns:
    ///     The Genome-kind HgvsVariant for the requested projection.
    ///
    /// Raises:
    ///     RuntimeError: If the input lacks a parent reference, carries an
    ///         unknown (`?`) position, or is otherwise unsupported (`p.`/`m.`/
    ///         `o.`/Allele/fusion/null/unknown-allele).
    #[pyo3(signature = (variant, normalize=true))]
    fn project_to_genomic(
        &self,
        py: Python<'_>,
        variant: &PyHgvsVariant,
        normalize: bool,
    ) -> PyResult<PyHgvsVariant> {
        // Release the GIL for the Rust projection work so it doesn't block other
        // Python threads (mirrors `project_normalized_all`/`project_many`).
        let inner_variant = variant.inner.clone();
        let result = py.detach(|| {
            if normalize {
                self.inner.project_to_genomic_normalized(&inner_variant)
            } else {
                self.inner.project_to_genomic(&inner_variant)
            }
        });
        result
            .map(|inner| PyHgvsVariant { inner })
            .map_err(|e| ferro_typed("ProjectionError", format!("Projection error: {e}"), &e))
    }

    /// Batched parse + normalize + project_all over a list of g. HGVS strings.
    ///
    /// Equivalent to `[self.project_all(s) for s in hgvs_strings]`, but takes a
    /// single Python→Rust call, releases the GIL for the entire batch, and
    /// reuses the projector's internal transcript / ref-protein caches across
    /// all inputs. Fast path for high-throughput fan-out workloads.
    ///
    /// Args:
    ///     hgvs_strings: List of g. HGVS variant strings.
    ///     return_exceptions: When ``False`` (default) the first failing input
    ///         aborts the batch by raising ``ProjectionError``. When ``True``
    ///         nothing is raised: each output element is either that input's
    ///         list of projections or the ``ProjectionError`` for its failure,
    ///         so one bad input does not discard the rest.
    ///
    /// Returns:
    ///     List of result lists — one inner list per input, in the same order.
    ///     Each inner list contains the projections for that variant in
    ///     clinical priority order. With ``return_exceptions=True`` an element
    ///     may instead be the ``ProjectionError`` for that input.
    ///
    /// Raises:
    ///     ProjectionError: On the first parse / projection error, unless
    ///         ``return_exceptions=True`` (then failures are returned in place).
    #[pyo3(signature = (hgvs_strings, return_exceptions=false))]
    fn project_many(
        &self,
        py: Python<'_>,
        hgvs_strings: Vec<String>,
        return_exceptions: bool,
    ) -> PyResult<Vec<Py<PyAny>>> {
        // Project one input, wrapping its results and carrying the index on
        // error so the `input[i]:` prefix can pinpoint the failing entry.
        let project = |(i, s): (usize, &String)| {
            self.inner
                .project_all(s)
                .map(|p| wrap_projections(p, self.render_style))
                .map_err(|e| (i, e))
        };
        if return_exceptions {
            // Isolation mode: compute EVERY input (no short-circuit) so each
            // failure can be surfaced in place.
            let raw = py.detach(|| hgvs_strings.iter().enumerate().map(project).collect());
            build_isolated_batch(py, raw)
        } else {
            // Fail-fast default: collect into a `Result`, which short-circuits
            // at the first failing input — later inputs are never projected.
            let outer: Result<Vec<_>, _> =
                py.detach(|| hgvs_strings.iter().enumerate().map(project).collect());
            projections_to_pylist(py, outer.map_err(|(i, e)| projection_error_at(i, &e))?)
        }
    }

    /// Batched `project_normalized_all` over a list of already-normalized g.
    /// variants. Same batching semantics as `project_many` but skips
    /// renormalization on each input.
    ///
    /// Args:
    ///     variants: List of HgvsVariant objects (must already be normalized).
    ///     return_exceptions: When ``False`` (default) the first failing input
    ///         aborts the batch by raising ``ProjectionError``. When ``True``
    ///         nothing is raised: each output element is either that input's
    ///         list of projections or the ``ProjectionError`` for its failure.
    ///
    /// Returns:
    ///     List of result lists, one per input. With ``return_exceptions=True``
    ///     an element may instead be the ``ProjectionError`` for that input.
    ///
    /// Raises:
    ///     ProjectionError: On the first projection error, unless
    ///         ``return_exceptions=True`` (then failures are returned in place).
    #[pyo3(signature = (variants, return_exceptions=false))]
    fn project_normalized_many(
        &self,
        py: Python<'_>,
        variants: Vec<PyHgvsVariant>,
        return_exceptions: bool,
    ) -> PyResult<Vec<Py<PyAny>>> {
        let inner_variants: Vec<HgvsVariant> = variants.into_iter().map(|v| v.inner).collect();
        // Project one already-normalized input, carrying the index on error.
        let project = |(i, v): (usize, &HgvsVariant)| {
            self.inner
                .project_normalized_all(v)
                .map(|p| wrap_projections(p, self.render_style))
                .map_err(|e| (i, e))
        };
        if return_exceptions {
            // Isolation mode: compute EVERY input so failures surface in place.
            let raw = py.detach(|| inner_variants.iter().enumerate().map(project).collect());
            build_isolated_batch(py, raw)
        } else {
            // Fail-fast default: short-circuit at the first failing input.
            let outer: Result<Vec<_>, _> =
                py.detach(|| inner_variants.iter().enumerate().map(project).collect());
            projections_to_pylist(py, outer.map_err(|(i, e)| projection_error_at(i, &e))?)
        }
    }
}

/// Parse the projector's boundary args (`assembly`) into their validated forms.
/// Split out so callers validate them BEFORE loading a reference — a
/// bad/missing reference path must not mask (or be masked by) an invalid
/// assembly `ValueError`. The assembly name is normalized to a canonical
/// "GRCh37"/"GRCh38" at the boundary so the core only sees that (#715).
///
/// It used to take a `direction` too. That keyword is gone; the projector's
/// normalizer is always 3'.
fn parse_projector_boundary_args(
    assembly: Option<&str>,
    error_config: Option<&PyErrorConfig>,
) -> PyResult<(NormalizeConfig, Option<&'static str>)> {
    let config = NormalizeConfig::for_entry_point(
        ShuffleDirection::ThreePrime,
        error_config_or_default(error_config),
    );
    let assembly_build = match assembly {
        Some(name) => Some(
            crate::liftover::aliases::normalize_assembly_name(name).ok_or_else(|| {
                PyValueError::new_err(format!(
                    "unrecognized assembly {name:?}; expected GRCh37 or GRCh38 \
                     (aliases hg19/hg38 accepted)"
                ))
            })?,
        ),
        None => None,
    };
    Ok((config, assembly_build))
}

impl PyVariantProjector {
    fn from_provider(
        py: Python<'_>,
        provider: PyProvider,
        config: NormalizeConfig,
        assembly_build: Option<&'static str>,
        kind: ProviderKind,
        render_style: crate::hgvs::location::ProteinRenderStyle,
    ) -> PyResult<Self> {
        // Capture capability before the provider is moved into the projector.
        let has_genomic_data = provider.has_genomic_data();
        let has_protein_data = provider.has_protein_data();
        let cdot = provider.cdot_mapper();
        let projector = crate::data::projection::Projector::new(cdot);
        let projector = Self {
            inner: crate::project::VariantProjector::new(projector, provider)
                .with_normalize_config(config)
                .with_assembly(assembly_build),
            kind,
            has_genomic_data,
            has_protein_data,
            render_style,
        };
        // project_to_genomic needs a genome a transcripts-only reference lacks,
        // so surface the reduced-capability signal once per process (#1012).
        emit_reduced_capability_warning(
            py,
            has_genomic_data,
            kind,
            "VariantProjector",
            "VariantProjector.from_manifest(...)",
        )?;
        Ok(projector)
    }
}

// ============================================================================
// SPDI Module
// ============================================================================

/// Parse an SPDI variant string.
///
/// The deletion field may be the deleted bases or, when it is all digits, the
/// number of deleted bases (`NC_000001.11:100:2:`); see
/// `SpdiVariant.deletion_length`. A deletion field mixing digits with anything
/// else, or a digit in the insertion field, is refused.
///
/// Args:
///     spdi_string: The SPDI variant description to parse (e.g., "NC_000001.11:12344:A:G")
///
/// Returns:
///     A SpdiVariant object representing the parsed variant
///
/// Raises:
///     ParseError: If the SPDI string cannot be parsed (a subclass of ValueError).
#[pyfunction]
fn parse_spdi(spdi_string: &str) -> PyResult<PySpdiVariant> {
    match rust_parse_spdi(spdi_string) {
        Ok(spdi) => Ok(PySpdiVariant { inner: spdi }),
        // `rust_parse_spdi` yields a `SpdiParseError`, not a `FerroError`, so there
        // is no structured code to lift onto the exception.
        Err(e) => Err(ferro_exception(
            "ParseError",
            format!("Parse error: {e}"),
            None,
            &[],
        )),
    }
}

/// Convert an HGVS variant to SPDI format, without reference data.
///
/// A deletion or delins that does not spell its deleted bases converts to
/// SPDI's length form: `NC_000001.11:g.101_102del` becomes
/// `NC_000001.11:100:2:`. A stated length that disagrees with the interval
/// (`g.101_103del5`) is refused. `inv` and `dup` without their bases need the
/// reference, as does such a deletion on a coding transcript's `r.` axis,
/// whose positions count from the CDS start; use `Normalizer.to_spdi`.
///
/// Args:
///     variant: An HgvsVariant object
///
/// Returns:
///     A SpdiVariant object
///
/// Raises:
///     ProjectionError: If the conversion fails (a subclass of ValueError and
///         RuntimeError).
#[pyfunction]
fn hgvs_to_spdi(variant: &PyHgvsVariant) -> PyResult<PySpdiVariant> {
    match hgvs_to_spdi_simple(&variant.inner) {
        Ok(spdi) => Ok(PySpdiVariant { inner: spdi }),
        // `hgvs_to_spdi_simple` yields a `ConversionError`, not a `FerroError`.
        Err(e) => Err(ferro_exception(
            "ProjectionError",
            format!("Conversion error: {e}"),
            None,
            &[],
        )),
    }
}

/// Convert an SPDI variant to HGVS format
///
/// Args:
///     spdi: A PySpdiVariant object
///
/// Returns:
///     An HgvsVariant object
///
/// Raises:
///     ValueError: If the conversion fails
#[pyfunction]
fn spdi_to_hgvs_variant(spdi: &PySpdiVariant) -> PyResult<PyHgvsVariant> {
    match spdi_to_hgvs(&spdi.inner) {
        Ok(variant) => Ok(PyHgvsVariant { inner: variant }),
        // `spdi_to_hgvs` yields a `ConversionError`, not a `FerroError`.
        Err(e) => Err(ferro_exception(
            "ProjectionError",
            format!("Conversion error: {e}"),
            None,
            &[],
        )),
    }
}

/// Python wrapper for SpdiVariant
#[pyclass(name = "SpdiVariant", from_py_object)]
#[derive(Clone)]
pub struct PySpdiVariant {
    inner: SpdiVariant,
}

#[pymethods]
impl PySpdiVariant {
    /// Create a new SPDI variant
    ///
    /// Args:
    ///     sequence: Reference sequence identifier (e.g., "NC_000001.11")
    ///     position: 0-based interbase position
    ///     deletion: Deleted sequence (can be empty for insertions). Must be
    ///         empty when `deletion_length` is given.
    ///     insertion: Inserted sequence (can be empty for deletions)
    ///     deletion_length: The number of deleted bases, for SPDI's length form
    ///         (`NC_000001.11:100:2:`), which does not carry the bases. A length
    ///         of 0 equals the empty sequence-form deletion.
    ///
    /// Raises:
    ///     ValueError: If both `deletion` and `deletion_length` are given, or
    ///         `deletion` or `insertion` contains a digit (write a length with
    ///         `deletion_length`), so the value always prints as text
    ///         `parse_spdi` reads back to it.
    ///     OverflowError: If `position` or `deletion_length` is negative or
    ///         does not fit in 64 bits.
    #[new]
    #[pyo3(signature = (sequence, position, deletion, insertion, *, deletion_length = None))]
    fn new(
        sequence: &str,
        position: u64,
        deletion: &str,
        insertion: &str,
        deletion_length: Option<u64>,
    ) -> PyResult<Self> {
        // The parser's own rule, so `parse_spdi(str(v)) == v` for every value
        // built here: an all-digit `deletion` would print as a length, and any
        // other digit does not parse at all.
        crate::spdi::check_base_fields(deletion, insertion)
            .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
        let inner = match deletion_length {
            None => SpdiVariant::new(sequence, position, deletion, insertion),
            Some(_) if !deletion.is_empty() => {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "SpdiVariant takes the deleted bases or `deletion_length`, not both; \
                     pass deletion=\"\" with deletion_length",
                ));
            }
            Some(length) => {
                SpdiVariant::with_deletion_length(sequence, position, length, insertion)
            }
        };
        Ok(Self { inner })
    }

    /// Get the string representation of the variant
    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    /// Get the repr of the variant
    fn __repr__(&self) -> String {
        format!("SpdiVariant('{}')", self.inner)
    }

    /// Equality comparison
    fn __eq__(&self, other: &Self) -> bool {
        self.inner == other.inner
    }

    /// Hash for use in sets and dict keys
    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        self.inner.hash(&mut hasher);
        hasher.finish()
    }

    /// Reference sequence identifier
    #[getter]
    fn sequence(&self) -> &str {
        &self.inner.sequence
    }

    /// 0-based interbase position
    #[getter]
    fn position(&self) -> u64 {
        self.inner.position
    }

    /// Deleted sequence. Empty for the length form, which does not carry the
    /// bases; see `deletion_length`.
    #[getter]
    fn deletion(&self) -> &str {
        &self.inner.deletion
    }

    /// The deletion written as a length (`NC_000001.11:100:2:`), or None for
    /// the sequence form.
    #[getter]
    fn deletion_length(&self) -> Option<u64> {
        self.inner.deletion_length
    }

    /// The number of reference bases this variant replaces, whichever form
    /// the deletion is written in.
    fn deleted_len(&self) -> u64 {
        self.inner.deleted_len()
    }

    /// Inserted sequence
    #[getter]
    fn insertion(&self) -> &str {
        &self.inner.insertion
    }

    /// Check if this is a substitution (SNV or MNV)
    fn is_substitution(&self) -> bool {
        self.inner.is_substitution()
    }

    /// Check if this is a single nucleotide variant
    fn is_snv(&self) -> bool {
        self.inner.is_substitution() && self.inner.deletion.len() == 1
    }

    /// Check if this is a pure deletion
    fn is_deletion(&self) -> bool {
        self.inner.is_deletion()
    }

    /// Check if this is a pure insertion
    fn is_insertion(&self) -> bool {
        self.inner.is_insertion()
    }

    /// Check if this is a deletion-insertion (delins)
    fn is_delins(&self) -> bool {
        self.inner.is_delins()
    }

    /// Check if this represents an identity (no change)
    fn is_identity(&self) -> bool {
        self.inner.is_identity()
    }

    /// Get the variant type as a string
    fn variant_type(&self) -> &'static str {
        self.inner.variant_type()
    }

    /// Convert 0-based SPDI position to 1-based HGVS position
    ///
    /// Raises:
    ///     OverflowError: If the position is 2**64 - 1, whose 1-based position
    ///         does not fit in 64 bits.
    fn to_one_based_position(&self) -> PyResult<u64> {
        self.inner.position.checked_add(1).ok_or_else(|| {
            pyo3::exceptions::PyOverflowError::new_err(
                "SPDI position 2**64 - 1 has no 1-based position in 64 bits",
            )
        })
    }

    /// Convert to a dictionary representation.
    ///
    /// Keys: `sequence`, `position`, `deletion`, `deletion_length` (None for
    /// the sequence form), `insertion` and `variant_type`.
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("sequence", &self.inner.sequence)?;
        dict.set_item("position", self.inner.position)?;
        dict.set_item("deletion", &self.inner.deletion)?;
        dict.set_item("deletion_length", self.inner.deletion_length)?;
        dict.set_item("insertion", &self.inner.insertion)?;
        dict.set_item("variant_type", self.inner.variant_type())?;
        Ok(dict)
    }
}

// ============================================================================
// Coordinates Module
// ============================================================================

/// Python wrapper for ZeroBasedPos
#[pyclass(name = "ZeroBasedPos", from_py_object)]
#[derive(Clone)]
pub struct PyZeroBasedPos {
    inner: ZeroBasedPos,
}

#[pymethods]
impl PyZeroBasedPos {
    /// Create a new 0-based position
    #[new]
    fn new(pos: u64) -> Self {
        Self {
            inner: ZeroBasedPos::new(pos),
        }
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        format!("ZeroBasedPos({})", self.inner.value())
    }

    fn __eq__(&self, other: &Self) -> bool {
        self.inner == other.inner
    }

    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        self.inner.hash(&mut hasher);
        hasher.finish()
    }

    fn __lt__(&self, other: &Self) -> bool {
        self.inner < other.inner
    }

    fn __le__(&self, other: &Self) -> bool {
        self.inner <= other.inner
    }

    fn __gt__(&self, other: &Self) -> bool {
        self.inner > other.inner
    }

    fn __ge__(&self, other: &Self) -> bool {
        self.inner >= other.inner
    }

    /// Get the raw value
    #[getter]
    fn value(&self) -> u64 {
        self.inner.value()
    }

    /// Convert to 1-based position
    fn to_one_based(&self) -> PyOneBasedPos {
        PyOneBasedPos {
            inner: self.inner.to_one_based(),
        }
    }

    /// Use as array index (returns int)
    fn as_index(&self) -> usize {
        self.inner.as_index()
    }
}

/// Python wrapper for OneBasedPos
#[pyclass(name = "OneBasedPos", from_py_object)]
#[derive(Clone)]
pub struct PyOneBasedPos {
    inner: OneBasedPos,
}

#[pymethods]
impl PyOneBasedPos {
    /// Create a new 1-based position
    ///
    /// Raises:
    ///     ValueError: If pos is 0 (invalid for 1-based coordinates)
    #[new]
    fn new(pos: u64) -> PyResult<Self> {
        if pos == 0 {
            return Err(PyValueError::new_err("1-based position cannot be 0"));
        }
        Ok(Self {
            inner: OneBasedPos::new(pos),
        })
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        format!("OneBasedPos({})", self.inner.value())
    }

    fn __eq__(&self, other: &Self) -> bool {
        self.inner == other.inner
    }

    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        self.inner.hash(&mut hasher);
        hasher.finish()
    }

    fn __lt__(&self, other: &Self) -> bool {
        self.inner < other.inner
    }

    fn __le__(&self, other: &Self) -> bool {
        self.inner <= other.inner
    }

    fn __gt__(&self, other: &Self) -> bool {
        self.inner > other.inner
    }

    fn __ge__(&self, other: &Self) -> bool {
        self.inner >= other.inner
    }

    /// Get the raw value
    #[getter]
    fn value(&self) -> u64 {
        self.inner.value()
    }

    /// Convert to 0-based position
    fn to_zero_based(&self) -> PyZeroBasedPos {
        PyZeroBasedPos {
            inner: self.inner.to_zero_based(),
        }
    }
}

/// Convert a 1-based HGVS position to a 0-based array index
///
/// Raises `ValueError` if `pos` is 0, which is not a valid 1-based position.
///
/// The Rust helper asserts on 0 (#1282). Calling it directly here would surface
/// that as a `pyo3_runtime.PanicException`, which is not a catchable error in
/// any reasonable Python sense, so the check is repeated on this side to raise
/// the exception a caller would actually write `except` for. Before #1282 this
/// returned a wrapped, astronomically large index instead.
#[pyfunction]
fn hgvs_pos_to_index(pos: u64) -> PyResult<usize> {
    crate::coords::hgvs_pos_to_index_checked(pos).ok_or_else(|| {
        PyValueError::new_err("1-based HGVS position cannot be 0: no position 0 exists")
    })
}

/// Convert a 0-based array index to a 1-based HGVS position
#[pyfunction]
fn index_to_hgvs_pos(idx: usize) -> u64 {
    crate::coords::index_to_hgvs_pos(idx)
}

// ============================================================================
// Equivalence Module
// ============================================================================

/// Equivalence level between two variants
#[pyclass(name = "EquivalenceLevel", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyEquivalenceLevel {
    /// Exactly identical (same string representation)
    Identical = 0,
    /// Equivalent after normalization
    NormalizedMatch = 1,
    /// Same variant but different accession versions
    AccessionVersionDifference = 2,
    /// Not equivalent - represent different changes
    NotEquivalent = 3,
    /// Equivalent by resulting reference sequence on the description's own axis
    /// (different normalized strings, same edited sequence). True, and
    /// insufficient for identity — see `CrossAxisSequenceMatch`.
    SequenceMatch = 4,
    /// Equivalent by resulting sequence on **every determined axis**: the rung
    /// that establishes variant identity, and the one a confluence gate
    /// requires.
    CrossAxisSequenceMatch = 5,
    /// Neither equivalent nor distinguishable: at least one side has no
    /// computable denotation. `is_equivalent()` is false, and so is
    /// `is_decided()`.
    Indeterminate = 6,
}

impl From<EquivalenceLevel> for PyEquivalenceLevel {
    fn from(level: EquivalenceLevel) -> Self {
        match level {
            EquivalenceLevel::Identical => PyEquivalenceLevel::Identical,
            EquivalenceLevel::NormalizedMatch => PyEquivalenceLevel::NormalizedMatch,
            EquivalenceLevel::SequenceMatch => PyEquivalenceLevel::SequenceMatch,
            EquivalenceLevel::AccessionVersionDifference => {
                PyEquivalenceLevel::AccessionVersionDifference
            }
            EquivalenceLevel::NotEquivalent => PyEquivalenceLevel::NotEquivalent,
            EquivalenceLevel::CrossAxisSequenceMatch => PyEquivalenceLevel::CrossAxisSequenceMatch,
            EquivalenceLevel::Indeterminate => PyEquivalenceLevel::Indeterminate,
            // No wildcard arm on purpose. `EquivalenceLevel` is
            // `#[non_exhaustive]`, but that only binds *other* crates — inside
            // this one the match is exhaustive, so adding a rung is a compile
            // error here rather than a level that silently maps to a wrong one.
        }
    }
}

impl PyEquivalenceLevel {
    /// The Rust rung this mirrors, so the ordering and predicates are defined in
    /// exactly one place.
    fn native(self) -> EquivalenceLevel {
        match self {
            PyEquivalenceLevel::Identical => EquivalenceLevel::Identical,
            PyEquivalenceLevel::NormalizedMatch => EquivalenceLevel::NormalizedMatch,
            PyEquivalenceLevel::SequenceMatch => EquivalenceLevel::SequenceMatch,
            PyEquivalenceLevel::CrossAxisSequenceMatch => EquivalenceLevel::CrossAxisSequenceMatch,
            PyEquivalenceLevel::AccessionVersionDifference => {
                EquivalenceLevel::AccessionVersionDifference
            }
            PyEquivalenceLevel::NotEquivalent => EquivalenceLevel::NotEquivalent,
            PyEquivalenceLevel::Indeterminate => EquivalenceLevel::Indeterminate,
        }
    }
}

native_enum_pymethods! {
    PyEquivalenceLevel as "EquivalenceLevel",
    values {
        0 => Identical,
        1 => NormalizedMatch,
        2 => AccessionVersionDifference,
        3 => NotEquivalent,
        4 => SequenceMatch,
        5 => CrossAxisSequenceMatch,
        6 => Indeterminate,
    },
    methods {
        fn __str__(&self) -> &'static str {
            match self {
                PyEquivalenceLevel::Identical => "Identical",
                PyEquivalenceLevel::NormalizedMatch => "NormalizedMatch",
                PyEquivalenceLevel::SequenceMatch => "SequenceMatch",
                PyEquivalenceLevel::CrossAxisSequenceMatch => "CrossAxisSequenceMatch",
                PyEquivalenceLevel::AccessionVersionDifference => "AccessionVersionDifference",
                PyEquivalenceLevel::NotEquivalent => "NotEquivalent",
                PyEquivalenceLevel::Indeterminate => "Indeterminate",
            }
        }

        /// Returns true if the variants are considered equivalent.
        ///
        /// False for `Indeterminate` too: undecidable is not a positive verdict.
        /// Use `is_decided()` to tell "no" from "cannot tell".
        fn is_equivalent(&self) -> bool {
            self.native().is_equivalent()
        }

        /// Returns true unless the checker could not decide — false only for
        /// `Indeterminate`.
        fn is_decided(&self) -> bool {
            self.native().is_decided()
        }

        /// Whether this verdict is at least as strong as `floor` on the
        /// denotational order Identical > CrossAxisSequenceMatch > SequenceMatch.
        ///
        /// `NormalizedMatch` and `AccessionVersionDifference` are off that order
        /// and answer false in both directions; gating on `NormalizedMatch`
        /// would reintroduce the circularity the ladder exists to remove.
        fn is_at_least(&self, floor: PyEquivalenceLevel) -> bool {
            self.native().is_at_least(floor.native())
        }

        /// Get a human-readable description
        fn description(&self) -> &'static str {
            match self {
                PyEquivalenceLevel::Identical => "Identical representation",
                PyEquivalenceLevel::NormalizedMatch => "Equivalent after normalization",
                PyEquivalenceLevel::SequenceMatch => "Equivalent by resulting sequence",
                PyEquivalenceLevel::CrossAxisSequenceMatch => {
                    "Equivalent by resulting sequence on every determined axis"
                }
                PyEquivalenceLevel::AccessionVersionDifference => {
                    "Same variant, different accession versions"
                }
                PyEquivalenceLevel::NotEquivalent => "Not equivalent",
                PyEquivalenceLevel::Indeterminate => "Undecidable: no computable denotation",
            }
        }
    }
}

/// Result of an equivalence check
#[pyclass(name = "EquivalenceResult", from_py_object)]
#[derive(Clone)]
pub struct PyEquivalenceResult {
    /// The determined equivalence level
    #[pyo3(get)]
    pub level: PyEquivalenceLevel,
    /// The normalized form of the first variant (if normalization was performed)
    #[pyo3(get)]
    pub normalized_first: Option<String>,
    /// The normalized form of the second variant (if normalization was performed)
    #[pyo3(get)]
    pub normalized_second: Option<String>,
    /// Additional notes about the comparison
    #[pyo3(get)]
    pub notes: Vec<String>,
}

#[pymethods]
impl PyEquivalenceResult {
    fn __repr__(&self) -> String {
        format!(
            "EquivalenceResult(level={}, is_equivalent={})",
            self.level.__str__(),
            self.is_equivalent()
        )
    }

    /// Returns true if the variants are considered equivalent
    fn is_equivalent(&self) -> bool {
        self.level.is_equivalent()
    }
}

impl From<EquivalenceResult> for PyEquivalenceResult {
    fn from(result: EquivalenceResult) -> Self {
        Self {
            level: result.level.into(),
            normalized_first: result.normalized_first,
            normalized_second: result.normalized_second,
            notes: result.notes,
        }
    }
}

/// Equivalence checker for comparing HGVS variants
#[pyclass(name = "EquivalenceChecker")]
pub struct PyEquivalenceChecker {
    checker: EquivalenceChecker<PyProvider>,
    /// How the backing reference was built (#1012). Captured at construction
    /// because the provider is moved into `checker`.
    kind: ProviderKind,
    /// Whether the backing reference carries genomic sequence data.
    has_genomic_data: bool,
    /// Whether the backing reference carries protein sequence data.
    has_protein_data: bool,
}

#[pymethods]
impl PyEquivalenceChecker {
    /// Create a new equivalence checker
    ///
    /// Args:
    ///     reference_json: Optional path to a transcripts.json file for reference data.
    ///         If not provided, uses built-in test data.
    #[new]
    #[pyo3(signature = (reference_json=None))]
    fn new(py: Python<'_>, reference_json: Option<&str>) -> PyResult<Self> {
        let (provider, kind) = match reference_json {
            Some(path) => (
                PyProvider::from_json(Path::new(path))?,
                ProviderKind::TranscriptsJson,
            ),
            None => (PyProvider::test_data(), ProviderKind::TestData),
        };
        Self::from_provider(py, provider, kind)
    }

    /// Create an equivalence checker from a reference manifest.
    ///
    /// Args:
    ///     manifest_path: Path to a manifest.json file produced by `ferro prepare`.
    ///
    /// Returns:
    ///     An EquivalenceChecker backed by a MultiFastaProvider.
    #[staticmethod]
    fn from_manifest(py: Python<'_>, manifest_path: &str) -> PyResult<Self> {
        let provider = PyProvider::from_manifest(Path::new(manifest_path))?;
        Self::from_provider(py, provider, ProviderKind::Manifest)
    }

    /// Return `True` if the backing reference provides genomic sequence data.
    ///
    /// A checker without genomic data (built-in test data or a transcript-only
    /// `reference_json`) has limited genome-dependent capability; use
    /// `EquivalenceChecker.from_manifest(...)` for full capability.
    fn has_genomic_data(&self) -> bool {
        self.has_genomic_data
    }

    /// Return `True` if the backing reference provides protein sequence data.
    fn has_protein_data(&self) -> bool {
        self.has_protein_data
    }

    /// Summarize the reference backend's capabilities as a dict.
    ///
    /// Keys:
    ///     provider_kind: One of "test_data", "json", or "manifest".
    ///     has_genomic_data: Whether genomic sequences are available.
    ///     has_protein_data: Whether protein sequences are available.
    fn reference_summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("provider_kind", self.kind.as_str())?;
        dict.set_item("has_genomic_data", self.has_genomic_data)?;
        dict.set_item("has_protein_data", self.has_protein_data)?;
        Ok(dict)
    }

    /// Check if two variants are equivalent
    ///
    /// Args:
    ///     v1: First variant
    ///     v2: Second variant
    ///
    /// Returns:
    ///     EquivalenceResult with details about the comparison
    fn check(
        &self,
        py: Python<'_>,
        v1: &PyHgvsVariant,
        v2: &PyHgvsVariant,
    ) -> PyResult<PyEquivalenceResult> {
        // Detached for the same reason as `Normalizer`'s reference-backed
        // methods (#1455): settling a verdict normalizes both descriptions
        // against the reference, and the strongest tier applies them to it, so
        // one call reads up to two windows of `MAX_APPLY_WINDOW` bases.
        let (first, second) = (v1.inner.clone(), v2.inner.clone());
        py.detach(|| self.checker.check(&first, &second))
            .map(|r| r.into())
            .map_err(|e| {
                ferro_typed(
                    "EquivalenceError",
                    format!("Equivalence check failed: {e}"),
                    &e,
                )
            })
    }

    /// Check if multiple variants are all equivalent to each other
    ///
    /// Args:
    ///     variants: List of variants to compare
    ///
    /// Returns:
    ///     True if all variants are equivalent
    fn all_equivalent(
        &self,
        py: Python<'_>,
        variants: Vec<PyRef<PyHgvsVariant>>,
    ) -> PyResult<bool> {
        let rust_variants: Vec<HgvsVariant> = variants.iter().map(|v| v.inner.clone()).collect();
        // Already cloning every member, so the detach is free (#1455) — and this
        // is the heaviest entry point of the three, being `check` over a list.
        py.detach(|| self.checker.all_equivalent(&rust_variants))
            .map_err(|e| {
                ferro_typed(
                    "EquivalenceError",
                    format!("Equivalence check failed: {e}"),
                    &e,
                )
            })
    }

    /// Run the opt-in confluence self-check over a corpus of variants (#1892).
    ///
    /// Groups the inputs into equivalence classes under `relation` and reports
    /// every class whose members normalize to more than one distinct output — a
    /// non-confluence witness. This is a diagnostic; it reports, and never emits
    /// a pass/fail release verdict.
    ///
    /// Args:
    ///     variants: The variants to check.
    ///     relation: The equivalence relation to group by. ``"cross_axis"``
    ///         (default) is apply-equality on every determined axis — the
    ///         relation that establishes variant identity. ``"spdi"`` groups by
    ///         same denoted bases on the description's own axis; it is weaker and
    ///         insufficient for identity, offered for counting distinct edits.
    ///
    /// Returns:
    ///     A dict with keys ``relation`` (str), ``is_confluent`` (bool),
    ///     ``is_complete`` (bool), ``classes_checked`` (int),
    ///     ``undecided_pairs`` (int), ``violations`` (list of
    ///     ``{"inputs": [...], "outputs": [...]}``), and ``skipped`` (list of
    ///     ``{"input": str, "kind": str, "reason": str, "decline_class": str |
    ///     None, "decline_site": str | None}``).
    ///
    ///     ``decline_class`` and ``decline_site`` are the skip's refusal as
    ///     machine-readable names rather than prose — compare these instead of
    ///     searching ``reason`` for a keyword, whose wording is not API. Both
    ///     are ``None`` where there is no such refusal to report. See
    ///     `TripleDecline` for the two classes and the six sites.
    ///
    ///     ``is_confluent`` is an observation about this corpus under this
    ///     relation, not a release gate, and it is only a statement about the
    ///     *whole* corpus when ``is_complete`` is true — that is, when nothing
    ///     was skipped and no comparison came back undecidable. A skip's
    ///     ``kind`` is ``"unplaceable"`` (never placed in a class) or
    ///     ``"normalization_declined"`` (placed, then contributed no output), so
    ///     coverage is ``classes_checked`` plus the ``"unplaceable"`` skips and
    ///     never ``classes_checked + len(skipped)``.
    ///
    ///     ``undecided_pairs`` is always 0 for ``"spdi"``, which compares keys
    ///     rather than pairs.
    ///
    /// Raises:
    ///     ValueError: If ``relation`` is not ``"cross_axis"`` or ``"spdi"``.
    #[pyo3(signature = (variants, relation="cross_axis"))]
    fn check_confluence<'py>(
        &self,
        py: Python<'py>,
        variants: Vec<PyRef<PyHgvsVariant>>,
        relation: &str,
    ) -> PyResult<Bound<'py, PyDict>> {
        // Both directions of the name mapping live on `ConfluenceRelation`, so
        // a relation added to the enum cannot be half-wired here.
        let chosen = ConfluenceRelation::from_name(relation).ok_or_else(|| {
            PyValueError::new_err(format!(
                "unknown relation {relation:?}: expected \"cross_axis\" or \"spdi\""
            ))
        })?;
        let rust_variants: Vec<HgvsVariant> = variants.iter().map(|v| v.inner.clone()).collect();
        // Detached like the sibling entry points (#1455): grouping and
        // normalizing a whole corpus reads reference windows.
        let report = py.detach(|| self.checker.check_confluence(&rust_variants, chosen));

        let dict = PyDict::new(py);
        dict.set_item("relation", report.relation().as_str())?;
        dict.set_item("is_confluent", report.is_confluent())?;
        dict.set_item("is_complete", report.is_complete())?;
        dict.set_item("classes_checked", report.classes_checked())?;
        dict.set_item("undecided_pairs", report.undecided_pairs())?;

        let violations = PyList::empty(py);
        for group in report.violations() {
            let entry = PyDict::new(py);
            entry.set_item("inputs", group.inputs.clone())?;
            entry.set_item("outputs", group.outputs.clone())?;
            violations.append(entry)?;
        }
        dict.set_item("violations", violations)?;

        let skipped = PyList::empty(py);
        for skip in report.skipped() {
            let entry = PyDict::new(py);
            entry.set_item("input", &skip.input)?;
            entry.set_item("kind", skip.kind.as_str())?;
            entry.set_item("reason", &skip.reason)?;
            // The typed refusal, as two stable names. `reason` renders these for
            // a human; these are what a caller compares, so a partly-provisioned
            // reference is told apart from an unrepresentable description without
            // sniffing the sentence for a keyword.
            entry.set_item(
                "decline_class",
                skip.decline.as_ref().map(|d| d.class_str()),
            )?;
            entry.set_item(
                "decline_site",
                skip.decline.as_ref().map(|d| d.site().as_str()),
            )?;
            skipped.append(entry)?;
        }
        dict.set_item("skipped", skipped)?;

        Ok(dict)
    }
}

impl PyEquivalenceChecker {
    /// Build a checker from a provider, capturing capability before the provider
    /// is moved into the inner checker, and emit the one-time reduced-capability
    /// warning (#1012).
    fn from_provider(py: Python<'_>, provider: PyProvider, kind: ProviderKind) -> PyResult<Self> {
        let has_genomic_data = provider.has_genomic_data();
        let has_protein_data = provider.has_protein_data();
        let checker = Self {
            checker: EquivalenceChecker::new(provider),
            kind,
            has_genomic_data,
            has_protein_data,
        };
        emit_reduced_capability_warning(
            py,
            has_genomic_data,
            kind,
            "EquivalenceChecker",
            "EquivalenceChecker.from_manifest(...)",
        )?;
        Ok(checker)
    }
}

// ============================================================================
// Effect Prediction Module
// ============================================================================

/// Sequence Ontology consequence term
#[pyclass(name = "Consequence", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyConsequence {
    TranscriptAblation = 0,
    SpliceAcceptorVariant = 1,
    SpliceDonorVariant = 2,
    StopGained = 3,
    FrameshiftVariant = 4,
    StopLost = 5,
    StartLost = 6,
    MissenseVariant = 7,
    InframeInsertion = 8,
    InframeDeletion = 9,
    ProteinAlteringVariant = 10,
    SpliceRegionVariant = 11,
    SynonymousVariant = 12,
    StartRetainedVariant = 13,
    StopRetainedVariant = 14,
    FivePrimeUtrVariant = 15,
    ThreePrimeUtrVariant = 16,
    IntronVariant = 17,
    CodingSequenceVariant = 18,
}

impl From<Consequence> for PyConsequence {
    fn from(c: Consequence) -> Self {
        match c {
            Consequence::TranscriptAblation => PyConsequence::TranscriptAblation,
            Consequence::SpliceAcceptorVariant => PyConsequence::SpliceAcceptorVariant,
            Consequence::SpliceDonorVariant => PyConsequence::SpliceDonorVariant,
            Consequence::StopGained => PyConsequence::StopGained,
            Consequence::FrameshiftVariant => PyConsequence::FrameshiftVariant,
            Consequence::StopLost => PyConsequence::StopLost,
            Consequence::StartLost => PyConsequence::StartLost,
            Consequence::MissenseVariant => PyConsequence::MissenseVariant,
            Consequence::InframeInsertion => PyConsequence::InframeInsertion,
            Consequence::InframeDeletion => PyConsequence::InframeDeletion,
            Consequence::ProteinAlteringVariant => PyConsequence::ProteinAlteringVariant,
            Consequence::SpliceRegionVariant => PyConsequence::SpliceRegionVariant,
            Consequence::SynonymousVariant => PyConsequence::SynonymousVariant,
            Consequence::StartRetainedVariant => PyConsequence::StartRetainedVariant,
            Consequence::StopRetainedVariant => PyConsequence::StopRetainedVariant,
            Consequence::FivePrimeUtrVariant => PyConsequence::FivePrimeUtrVariant,
            Consequence::ThreePrimeUtrVariant => PyConsequence::ThreePrimeUtrVariant,
            Consequence::IntronVariant => PyConsequence::IntronVariant,
            Consequence::CodingSequenceVariant => PyConsequence::CodingSequenceVariant,
        }
    }
}

impl From<PyConsequence> for Consequence {
    fn from(c: PyConsequence) -> Self {
        match c {
            PyConsequence::TranscriptAblation => Consequence::TranscriptAblation,
            PyConsequence::SpliceAcceptorVariant => Consequence::SpliceAcceptorVariant,
            PyConsequence::SpliceDonorVariant => Consequence::SpliceDonorVariant,
            PyConsequence::StopGained => Consequence::StopGained,
            PyConsequence::FrameshiftVariant => Consequence::FrameshiftVariant,
            PyConsequence::StopLost => Consequence::StopLost,
            PyConsequence::StartLost => Consequence::StartLost,
            PyConsequence::MissenseVariant => Consequence::MissenseVariant,
            PyConsequence::InframeInsertion => Consequence::InframeInsertion,
            PyConsequence::InframeDeletion => Consequence::InframeDeletion,
            PyConsequence::ProteinAlteringVariant => Consequence::ProteinAlteringVariant,
            PyConsequence::SpliceRegionVariant => Consequence::SpliceRegionVariant,
            PyConsequence::SynonymousVariant => Consequence::SynonymousVariant,
            PyConsequence::StartRetainedVariant => Consequence::StartRetainedVariant,
            PyConsequence::StopRetainedVariant => Consequence::StopRetainedVariant,
            PyConsequence::FivePrimeUtrVariant => Consequence::FivePrimeUtrVariant,
            PyConsequence::ThreePrimeUtrVariant => Consequence::ThreePrimeUtrVariant,
            PyConsequence::IntronVariant => Consequence::IntronVariant,
            PyConsequence::CodingSequenceVariant => Consequence::CodingSequenceVariant,
        }
    }
}

native_enum_pymethods! {
    PyConsequence as "Consequence",
    values {
        0 => TranscriptAblation,
        1 => SpliceAcceptorVariant,
        2 => SpliceDonorVariant,
        3 => StopGained,
        4 => FrameshiftVariant,
        5 => StopLost,
        6 => StartLost,
        7 => MissenseVariant,
        8 => InframeInsertion,
        9 => InframeDeletion,
        10 => ProteinAlteringVariant,
        11 => SpliceRegionVariant,
        12 => SynonymousVariant,
        13 => StartRetainedVariant,
        14 => StopRetainedVariant,
        15 => FivePrimeUtrVariant,
        16 => ThreePrimeUtrVariant,
        17 => IntronVariant,
        18 => CodingSequenceVariant,
    },
    methods {
        fn __str__(&self) -> &'static str {
            Consequence::from(*self).so_term()
        }

        /// Get the Sequence Ontology term
        fn so_term(&self) -> &'static str {
            Consequence::from(*self).so_term()
        }

        /// Get the Sequence Ontology ID
        fn so_id(&self) -> &'static str {
            Consequence::from(*self).so_id()
        }

        /// Get the impact level
        fn impact(&self) -> PyImpact {
            Consequence::from(*self).impact().into()
        }

        /// Get a human-readable description
        fn description(&self) -> &'static str {
            Consequence::from(*self).description()
        }
    }
}

/// Variant impact level (VEP-style)
#[pyclass(name = "Impact", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyImpact {
    Modifier = 0,
    Low = 1,
    Moderate = 2,
    High = 3,
}

impl From<Impact> for PyImpact {
    fn from(i: Impact) -> Self {
        match i {
            Impact::Modifier => PyImpact::Modifier,
            Impact::Low => PyImpact::Low,
            Impact::Moderate => PyImpact::Moderate,
            Impact::High => PyImpact::High,
        }
    }
}

native_enum_pymethods! {
    PyImpact as "Impact",
    values {
        0 => Modifier,
        1 => Low,
        2 => Moderate,
        3 => High,
    },
    methods {
        fn __str__(&self) -> &'static str {
            match self {
                PyImpact::High => "HIGH",
                PyImpact::Moderate => "MODERATE",
                PyImpact::Low => "LOW",
                PyImpact::Modifier => "MODIFIER",
            }
        }
    }
}

/// Protein effect prediction result
#[pyclass(name = "ProteinEffect", from_py_object)]
#[derive(Clone)]
pub struct PyProteinEffect {
    inner: ProteinEffect,
}

#[pymethods]
impl PyProteinEffect {
    /// Get all applicable consequences
    #[getter]
    fn consequences(&self) -> Vec<PyConsequence> {
        self.inner
            .consequences
            .iter()
            .map(|c| (*c).into())
            .collect()
    }

    /// Get the highest impact level
    #[getter]
    fn impact(&self) -> PyImpact {
        self.inner.impact.into()
    }

    /// Check if this is a high-impact variant
    fn is_high_impact(&self) -> bool {
        self.inner.is_high_impact()
    }

    /// Check if this is a protein-altering variant
    fn is_protein_altering(&self) -> bool {
        self.inner.is_protein_altering()
    }

    fn __repr__(&self) -> String {
        format!(
            "ProteinEffect(impact={}, consequences={:?})",
            self.inner.impact,
            self.inner
                .consequences
                .iter()
                .map(|c| c.so_term())
                .collect::<Vec<_>>()
        )
    }

    /// Value equality over the full effect (consequences, impact, amino-acid
    /// change, and intronic offset), so effects compare by value.
    ///
    /// Uses the inner value's `Debug` rendering as the canonical key (see
    /// `VariantProjection.__eq__`): the `AminoAcidChange` field is not `Eq`, so
    /// a `Debug`-key avoids cascading `Eq`/`Hash` derives while staying
    /// deterministic within a build.
    fn __eq__(&self, other: &Self) -> bool {
        format!("{:?}", self.inner) == format!("{:?}", other.inner)
    }

    /// Hash consistent with `__eq__`, making effects usable as dict keys and set
    /// members.
    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        format!("{:?}", self.inner).hash(&mut hasher);
        hasher.finish()
    }
}

/// Protein effect predictor
#[pyclass(name = "EffectPredictor")]
pub struct PyEffectPredictor {
    inner: EffectPredictor,
}

#[pymethods]
impl PyEffectPredictor {
    /// Create a new effect predictor
    #[new]
    fn new() -> Self {
        Self {
            inner: EffectPredictor::new(),
        }
    }

    /// Classify an amino acid change
    ///
    /// Args:
    ///     ref_aa: Reference amino acid (3-letter code, e.g., "Val")
    ///     alt_aa: Alternate amino acid (3-letter code, e.g., "Glu")
    ///     position: Position in protein (1-based)
    ///
    /// Returns:
    ///     ProteinEffect with consequences and impact
    fn classify_amino_acid_change(
        &self,
        ref_aa: &str,
        alt_aa: &str,
        position: u64,
    ) -> PyResult<PyProteinEffect> {
        let ref_aa = parse_amino_acid(ref_aa)?;
        let alt_aa = parse_amino_acid(alt_aa)?;
        Ok(PyProteinEffect {
            inner: self
                .inner
                .classify_amino_acid_change(&ref_aa, &alt_aa, position),
        })
    }

    /// Classify an indel by frame effect
    ///
    /// Args:
    ///     ref_len: Length of reference sequence
    ///     alt_len: Length of alternate sequence
    ///
    /// Returns:
    ///     ProteinEffect with consequences and impact
    fn classify_indel(&self, ref_len: usize, alt_len: usize) -> PyProteinEffect {
        PyProteinEffect {
            inner: self.inner.classify_indel(ref_len, alt_len),
        }
    }

    /// Classify a splice site variant by distance from splice site
    ///
    /// Args:
    ///     offset: Distance from splice site (negative for acceptor, positive for donor)
    ///
    /// Returns:
    ///     ProteinEffect with consequences and impact, or None when the offset
    ///     is unknown (`+?` / `-?`, carried as the sentinels 2**63-1 and
    ///     -2**63). Such a description states no distance, so there is nothing
    ///     to classify — see #1841. This returned ProteinEffect where it now
    ///     returns None, so a caller that reads `.consequences` unconditionally
    ///     must check for None first.
    fn classify_splice_variant(&self, offset: i64) -> Option<PyProteinEffect> {
        self.inner
            .classify_splice_variant(offset)
            .map(|inner| PyProteinEffect { inner })
    }

    /// Classify a UTR variant
    ///
    /// Args:
    ///     is_5_prime: True for 5' UTR, False for 3' UTR
    ///
    /// Returns:
    ///     ProteinEffect with consequences and impact
    fn classify_utr_variant(&self, is_5_prime: bool) -> PyProteinEffect {
        PyProteinEffect {
            inner: self.inner.classify_utr_variant(is_5_prime),
        }
    }
}

/// Helper function to parse amino acid from 3-letter code
fn parse_amino_acid(code: &str) -> PyResult<AminoAcid> {
    match code.to_uppercase().as_str() {
        "ALA" | "A" => Ok(AminoAcid::Ala),
        "ARG" | "R" => Ok(AminoAcid::Arg),
        "ASN" | "N" => Ok(AminoAcid::Asn),
        "ASP" | "D" => Ok(AminoAcid::Asp),
        "CYS" | "C" => Ok(AminoAcid::Cys),
        "GLN" | "Q" => Ok(AminoAcid::Gln),
        "GLU" | "E" => Ok(AminoAcid::Glu),
        "GLY" | "G" => Ok(AminoAcid::Gly),
        "HIS" | "H" => Ok(AminoAcid::His),
        "ILE" | "I" => Ok(AminoAcid::Ile),
        "LEU" | "L" => Ok(AminoAcid::Leu),
        "LYS" | "K" => Ok(AminoAcid::Lys),
        "MET" | "M" => Ok(AminoAcid::Met),
        "PHE" | "F" => Ok(AminoAcid::Phe),
        "PRO" | "P" => Ok(AminoAcid::Pro),
        "SER" | "S" => Ok(AminoAcid::Ser),
        "THR" | "T" => Ok(AminoAcid::Thr),
        "TRP" | "W" => Ok(AminoAcid::Trp),
        "TYR" | "Y" => Ok(AminoAcid::Tyr),
        "VAL" | "V" => Ok(AminoAcid::Val),
        "TER" | "*" | "X" => Ok(AminoAcid::Ter),
        "SEC" | "U" => Ok(AminoAcid::Sec),
        _ => Err(PyValueError::new_err(format!(
            "Unknown amino acid: {}",
            code
        ))),
    }
}

// ============================================================================
// MAVE Module
// ============================================================================

/// Context for parsing MAVE-HGVS short-form notation
#[pyclass(name = "MaveContext", from_py_object)]
#[derive(Clone)]
pub struct PyMaveContext {
    inner: MaveContext,
}

#[pymethods]
impl PyMaveContext {
    /// Create a new empty context
    #[new]
    fn new() -> Self {
        Self {
            inner: MaveContext::new(),
        }
    }

    /// Set the protein sequence accession for p. variants
    fn with_protein_accession(&self, accession: &str) -> Self {
        Self {
            inner: self.inner.clone().with_protein_accession(accession),
        }
    }

    /// Set the coding sequence accession for c. variants
    fn with_coding_accession(&self, accession: &str) -> Self {
        Self {
            inner: self.inner.clone().with_coding_accession(accession),
        }
    }

    /// Set the non-coding transcript accession for n. variants
    fn with_noncoding_accession(&self, accession: &str) -> Self {
        Self {
            inner: self.inner.clone().with_noncoding_accession(accession),
        }
    }

    /// Set the genomic sequence accession for g. variants
    fn with_genomic_accession(&self, accession: &str) -> Self {
        Self {
            inner: self.inner.clone().with_genomic_accession(accession),
        }
    }

    /// Set the gene symbol (informational)
    fn with_gene_symbol(&self, symbol: &str) -> Self {
        Self {
            inner: self.inner.clone().with_gene_symbol(symbol),
        }
    }

    /// Check if this context has any accessions defined
    fn has_accessions(&self) -> bool {
        self.inner.has_accessions()
    }

    /// Check if this context can handle a specific coordinate type
    ///
    /// Args:
    ///     coord_type: Single character coordinate type ('p', 'c', 'n', 'g', etc.)
    fn supports_coordinate_type(&self, coord_type: &str) -> PyResult<bool> {
        let c = coord_type
            .chars()
            .next()
            .ok_or_else(|| PyValueError::new_err("coord_type must be a non-empty string"))?;
        Ok(self.inner.supports_coordinate_type(c))
    }

    #[getter]
    fn noncoding_accession(&self) -> Option<String> {
        self.inner.noncoding_accession.clone()
    }

    #[getter]
    fn protein_accession(&self) -> Option<String> {
        self.inner.protein_accession.clone()
    }

    #[getter]
    fn coding_accession(&self) -> Option<String> {
        self.inner.coding_accession.clone()
    }

    #[getter]
    fn genomic_accession(&self) -> Option<String> {
        self.inner.genomic_accession.clone()
    }

    #[getter]
    fn gene_symbol(&self) -> Option<String> {
        self.inner.gene_symbol.clone()
    }
}

/// Parse a MAVE-HGVS variant string with context
///
/// Args:
///     hgvs_string: The MAVE-HGVS variant description (e.g., "p.Glu6Val")
///     context: MaveContext with accession information
///
/// Returns:
///     A HgvsVariant object with the accession filled in from context
///
/// Raises:
///     ValueError: If parsing fails or context doesn't support the coordinate type
#[pyfunction]
fn parse_mave_hgvs_variant(hgvs_string: &str, context: &PyMaveContext) -> PyResult<PyHgvsVariant> {
    match parse_mave_hgvs(hgvs_string, &context.inner) {
        Ok(variant) => Ok(PyHgvsVariant { inner: variant }),
        // `parse_mave_hgvs` yields a `MaveParseError`, not a `FerroError`, so there
        // is no structured code to lift onto the exception.
        Err(e) => Err(ferro_exception(
            "ParseError",
            format!("Parse error: {e}"),
            None,
            &[],
        )),
    }
}

/// Check if a string is in MAVE short-form notation (no accession)
///
/// Args:
///     hgvs_string: The HGVS string to check
///
/// Returns:
///     True if the string is in short form (e.g., "p.Val600Glu"), False otherwise
#[pyfunction]
fn is_mave_short_form_variant(hgvs_string: &str) -> bool {
    is_mave_short_form(hgvs_string)
}

// ============================================================================
// Batch Processing Module
// ============================================================================

/// Progress information for batch processing
#[pyclass(name = "BatchProgress", from_py_object)]
#[derive(Clone)]
pub struct PyBatchProgress {
    #[pyo3(get)]
    pub processed: usize,
    #[pyo3(get)]
    pub total: usize,
    #[pyo3(get)]
    pub successes: usize,
    #[pyo3(get)]
    pub failures: usize,
}

#[pymethods]
impl PyBatchProgress {
    /// Get the percentage complete
    fn percent(&self) -> f64 {
        if self.total == 0 {
            100.0
        } else {
            (self.processed as f64 / self.total as f64) * 100.0
        }
    }
}

impl From<&BatchProgress> for PyBatchProgress {
    fn from(p: &BatchProgress) -> Self {
        Self {
            processed: p.processed,
            total: p.total,
            successes: p.success,
            failures: p.errors,
        }
    }
}

/// Result of batch processing
#[pyclass(name = "BatchResult")]
pub struct PyBatchResult {
    inner: BatchResult<HgvsVariant>,
}

#[pymethods]
impl PyBatchResult {
    /// Total number of items processed
    fn total(&self) -> usize {
        self.inner.total()
    }

    /// Number of successful items
    fn success_count(&self) -> usize {
        self.inner.success_count()
    }

    /// Number of failed items
    fn error_count(&self) -> usize {
        self.inner.error_count()
    }

    /// Success rate as a percentage
    fn success_rate(&self) -> f64 {
        self.inner.success_rate()
    }

    /// Get successfully parsed/normalized variants
    fn successes(&self) -> Vec<PyHgvsVariant> {
        self.inner
            .results
            .iter()
            .filter_map(|r| match r {
                crate::batch::ItemResult::Ok(v) => Some(PyHgvsVariant { inner: v.clone() }),
                _ => None,
            })
            .collect()
    }

    /// Get errors as (index, error_message) tuples
    fn errors(&self) -> Vec<(usize, String)> {
        self.inner
            .results
            .iter()
            .enumerate()
            .filter_map(|(i, r)| match r {
                crate::batch::ItemResult::Err { error, .. } => Some((i, error.to_string())),
                _ => None,
            })
            .collect()
    }

    fn __repr__(&self) -> String {
        format!(
            "BatchResult(total={}, successes={}, errors={})",
            self.total(),
            self.success_count(),
            self.error_count()
        )
    }
}

/// One item from a [`PyBatchStream`], mirroring `ItemResult` (#975).
///
/// A streaming API cannot hand back a `BatchResult`, because that type's whole
/// purpose is to hold every result at once. This is the per-item equivalent:
/// exactly one of `variant` / `error` is set, and `input` carries the string that
/// failed so a caller can report it without keeping its own copy of the input.
#[pyclass(name = "BatchItem")]
pub struct PyBatchItem {
    /// The parsed (and, for the normalize stream, normalized) variant, or `None`.
    #[pyo3(get)]
    variant: Option<PyHgvsVariant>,
    /// The input string, present only on failure — on success the caller has the
    /// variant, and holding the input too would defeat the point.
    #[pyo3(get)]
    input: Option<String>,
    /// The rendered error, or `None` on success.
    #[pyo3(get)]
    error: Option<String>,
}

#[pymethods]
impl PyBatchItem {
    /// Whether this item parsed (and normalized) successfully.
    #[getter]
    fn ok(&self) -> bool {
        self.variant.is_some()
    }

    fn __repr__(&self) -> String {
        match (&self.variant, &self.error) {
            (Some(v), _) => format!("BatchItem(ok=True, variant={})", v.__repr__()),
            (None, Some(e)) => format!("BatchItem(ok=False, error={e:?})"),
            (None, None) => "BatchItem(ok=False)".to_string(),
        }
    }
}

/// Which operation a [`PyBatchStream`] applies to each item.
#[derive(Clone, Copy)]
enum StreamOp {
    Parse,
    ParseAndNormalize,
    /// Re-derive, carrying the same options as the `Vec`-based
    /// `parse_and_rederive`. `Option<usize>` and `bool` are `Copy`, so the enum
    /// stays `Copy` and can be read out of `self.op` per chunk.
    Rederive {
        max_grid_cells: Option<usize>,
        recommended_form: bool,
    },
}

/// Lazy, order-preserving batch stream over a Python iterable (#975).
///
/// The reason this exists rather than another `list`-in/`list`-out method: the
/// existing `parse`/`parse_and_normalize` take a fully materialized
/// `Vec<String>` and return a fully materialized `BatchResult`, so both the input
/// and the output are resident at once *by contract*. No amount of internal
/// chunking can bound peak memory behind that signature — #975 says exactly this
/// — so bounding it needs an entry point that consumes an iterator and yields.
///
/// Per `__next__`, at most one chunk of inputs and one chunk of results are
/// alive. The GIL is held only to pull the chunk out of the Python iterable and
/// to hand results back; the mapping itself runs under `py.detach`, so it still
/// scales across cores and still does not block other Python threads.
#[pyclass(name = "BatchStream")]
pub struct PyBatchStream {
    processor: std::sync::Arc<BatchProcessor<PyProvider>>,
    /// The caller's iterable, pulled from lazily. Held as a Python object rather
    /// than drained into a `Vec`, which is the entire point.
    source: pyo3::Py<pyo3::PyAny>,
    op: StreamOp,
    workers: usize,
    /// Results of the current chunk, yielded front-first to preserve input order.
    pending: std::collections::VecDeque<PyBatchItem>,
    /// Set once the source iterator is exhausted, so a caller that keeps calling
    /// `__next__` after `StopIteration` does not re-poll a spent iterator.
    exhausted: bool,
}

#[pymethods]
impl PyBatchStream {
    fn __iter__(slf: pyo3::PyRef<'_, Self>) -> pyo3::PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<PyBatchItem>> {
        loop {
            if let Some(item) = self.pending.pop_front() {
                return Ok(Some(item));
            }
            if self.exhausted {
                return Ok(None);
            }
            // Pull one bounded chunk with the GIL held. Anything the iterable
            // yields that is not a string is a `TypeError` from `extract`, which
            // propagates rather than being silently skipped.
            //
            // `BATCH_CHUNK_ITEMS` (8192), not the Rust streaming API's larger
            // `STREAM_CHUNK_ITEMS` — measured, because the two paths have very
            // different per-item costs. Here every item becomes a `BatchItem` plus
            // a variant `PyObject`, so a chunk is far heavier than a chunk of Rust
            // strings and the chunk *floor* is what dominates peak memory. At
            // 65536 that floor was ~120 MiB, which made streaming WORSE than the
            // list API below ~150k inputs; at 8192 peak RSS is flat at ~37 MiB and
            // better at every size measured. The same object-creation cost also
            // dwarfs the per-chunk overhead that forced the Rust path to chunk
            // larger, so nothing is lost by chunking small here.
            let mut chunk: Vec<String> = Vec::with_capacity(BATCH_CHUNK_ITEMS.min(1024));
            let source = self.source.bind(py);
            while chunk.len() < BATCH_CHUNK_ITEMS {
                match source.call_method0("__next__") {
                    Ok(value) => chunk.push(value.extract::<String>()?),
                    Err(err) if err.is_instance_of::<pyo3::exceptions::PyStopIteration>(py) => {
                        self.exhausted = true;
                        break;
                    }
                    Err(err) => return Err(err),
                }
            }
            if chunk.is_empty() {
                return Ok(None);
            }
            // Map with the GIL released, exactly as the list-based methods do.
            let processor = std::sync::Arc::clone(&self.processor);
            let op = self.op;
            let workers = self.workers;
            let results = py.detach(move || match op {
                StreamOp::Parse => processor.parse_parallel(&chunk, workers).results,
                StreamOp::ParseAndNormalize => {
                    processor
                        .parse_and_normalize_parallel(&chunk, workers)
                        .results
                }
                StreamOp::Rederive {
                    max_grid_cells,
                    recommended_form,
                } => {
                    processor
                        .parse_and_rederive_parallel(
                            &chunk,
                            max_grid_cells,
                            recommended_form,
                            workers,
                        )
                        .results
                }
            });
            self.pending = results
                .into_iter()
                .map(|result| match result {
                    ItemResult::Ok(variant) => PyBatchItem {
                        variant: Some(PyHgvsVariant { inner: variant }),
                        input: None,
                        error: None,
                    },
                    ItemResult::Err { input, error } => PyBatchItem {
                        variant: None,
                        input,
                        error: Some(error.to_string()),
                    },
                })
                .collect();
        }
    }
}

/// Batch processor for parsing and normalizing multiple variants
#[pyclass(name = "BatchProcessor")]
pub struct PyBatchProcessor {
    /// `Arc` so a `BatchStream` (#975) can share the processor: a `#[pyclass]`
    /// cannot borrow, and the stream outlives the call that created it.
    processor: std::sync::Arc<BatchProcessor<PyProvider>>,
    /// How the backing reference was built (#1012). Captured at construction
    /// because the provider is moved into `processor`.
    kind: ProviderKind,
    /// Whether the backing reference carries genomic sequence data.
    has_genomic_data: bool,
    /// Whether the backing reference carries protein sequence data.
    has_protein_data: bool,
}

#[pymethods]
impl PyBatchProcessor {
    /// Create a new batch processor
    ///
    /// Args:
    ///     reference_json: Optional path to a transcripts.json file for reference data.
    ///         If not provided, uses built-in test data.
    #[new]
    #[pyo3(signature = (reference_json=None))]
    fn new(py: Python<'_>, reference_json: Option<&str>) -> PyResult<Self> {
        let (provider, kind) = match reference_json {
            Some(path) => (
                PyProvider::from_json(Path::new(path))?,
                ProviderKind::TranscriptsJson,
            ),
            None => (PyProvider::test_data(), ProviderKind::TestData),
        };
        Self::from_provider(py, provider, kind)
    }

    /// Create a batch processor from a reference manifest.
    ///
    /// Args:
    ///     manifest_path: Path to a manifest.json file produced by `ferro prepare`.
    ///
    /// Returns:
    ///     A BatchProcessor backed by a MultiFastaProvider.
    #[staticmethod]
    fn from_manifest(py: Python<'_>, manifest_path: &str) -> PyResult<Self> {
        let provider = PyProvider::from_manifest(Path::new(manifest_path))?;
        Self::from_provider(py, provider, ProviderKind::Manifest)
    }

    /// Return `True` if the backing reference provides genomic sequence data.
    ///
    /// A processor without genomic data (built-in test data or a transcript-only
    /// `reference_json`) has limited genome-dependent capability; use
    /// `BatchProcessor.from_manifest(...)` for full capability.
    fn has_genomic_data(&self) -> bool {
        self.has_genomic_data
    }

    /// Return `True` if the backing reference provides protein sequence data.
    fn has_protein_data(&self) -> bool {
        self.has_protein_data
    }

    /// Summarize the reference backend's capabilities as a dict.
    ///
    /// Keys:
    ///     provider_kind: One of "test_data", "json", or "manifest".
    ///     has_genomic_data: Whether genomic sequences are available.
    ///     has_protein_data: Whether protein sequences are available.
    fn reference_summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("provider_kind", self.kind.as_str())?;
        dict.set_item("has_genomic_data", self.has_genomic_data)?;
        dict.set_item("has_protein_data", self.has_protein_data)?;
        Ok(dict)
    }

    /// Parse multiple HGVS strings.
    ///
    /// The batch is processed across a thread pool with the GIL released, so it
    /// scales across cores and does not block other Python threads. Results are
    /// returned in input order.
    ///
    /// Args:
    ///     variants: List of HGVS strings to parse
    ///     workers: Number of worker threads. 0 (default) uses all available
    ///         cores; 1 runs serially; N uses N threads.
    ///
    /// Returns:
    ///     BatchResult with parsed variants and errors
    #[pyo3(signature = (variants, workers=0))]
    fn parse(&self, py: Python<'_>, variants: Vec<String>, workers: usize) -> PyBatchResult {
        let inner = py.detach(|| self.processor.parse_parallel(&variants, workers));
        PyBatchResult { inner }
    }

    /// Parse and normalize multiple HGVS strings.
    ///
    /// The batch is processed across a thread pool with the GIL released, so it
    /// scales across cores and does not block other Python threads. Results are
    /// returned in input order.
    ///
    /// Args:
    ///     variants: List of HGVS strings to parse and normalize
    ///     workers: Number of worker threads. 0 (default) uses all available
    ///         cores; 1 runs serially; N uses N threads.
    ///
    /// Returns:
    ///     BatchResult with normalized variants and errors
    #[pyo3(signature = (variants, workers=0))]
    fn parse_and_normalize(
        &self,
        py: Python<'_>,
        variants: Vec<String>,
        workers: usize,
    ) -> PyBatchResult {
        let inner = py.detach(|| {
            self.processor
                .parse_and_normalize_parallel(&variants, workers)
        });
        PyBatchResult { inner }
    }

    /// Parse and *re-derive* multiple HGVS strings — the batch, parallel
    /// counterpart of `Normalizer.rederive`.
    ///
    /// Re-derivation expresses each variant as the bases it denotes and derives
    /// one canonical description from those bases, so two spellings of one
    /// variant converge. It is a different operation from `parse_and_normalize`
    /// (which 3'-shifts the input's spelling) exactly as `Normalizer.rederive`
    /// differs from `Normalizer.normalize`. This is the entry point to use when
    /// re-deriving a large corpus: it makes one Python->Rust call, releases the
    /// GIL for the whole batch, and scales across cores. Results are returned in
    /// input order.
    ///
    /// Args:
    ///     variants: List of HGVS strings to parse and re-derive.
    ///     max_grid_cells: Largest alignment grid, in cells, the partitioner
    ///         will build (as `Normalizer.rederive` / `from_sequences`). None
    ///         uses the default.
    ///     recommended_form: When True, also apply `normalize`'s recommended-form
    ///         rules to each re-derived description.
    ///     workers: Number of worker threads. 0 (default) uses all available
    ///         cores; 1 runs serially; N uses N threads.
    ///
    /// Returns:
    ///     BatchResult with re-derived variants and errors.
    ///
    /// Raises:
    ///     ValueError: for a `max_grid_cells` of 0, matching `Normalizer.rederive`.
    #[pyo3(signature = (variants, *, max_grid_cells=None, recommended_form=false, workers=0))]
    fn parse_and_rederive(
        &self,
        py: Python<'_>,
        variants: Vec<String>,
        max_grid_cells: Option<usize>,
        recommended_form: bool,
        workers: usize,
    ) -> PyResult<PyBatchResult> {
        // Reject a zero grid up front, as the single `rederive` does via
        // `from_sequences_options`, so the batch path raises the same ValueError
        // rather than silently substituting the default inside the fan-out.
        if max_grid_cells == Some(0) {
            return Err(PyValueError::new_err(
                "max_grid_cells must be positive; 0 admits no alignment grid at all",
            ));
        }
        let inner = py.detach(|| {
            self.processor.parse_and_rederive_parallel(
                &variants,
                max_grid_cells,
                recommended_form,
                workers,
            )
        });
        Ok(PyBatchResult { inner })
    }

    /// Parse an *iterable* of HGVS strings, yielding results lazily (#975).
    ///
    /// The streaming counterpart to `parse`. Use it when the input does not fit
    /// comfortably in memory, or when you want to start consuming results before
    /// the whole input has been read: peak memory is a function of the chunk size
    /// rather than of the input's length. Measured on this path, 1M inputs took
    /// ~1782 MiB through the list API against ~38 MiB streaming, at about 1.8x
    /// the wall clock — the cost of one result object per item. (The Rust
    /// streaming API's own numbers differ; it chunks larger and allocates no
    /// Python objects. Quoting them here would misdescribe this method, so the
    /// figures above match `python/ferro_hgvs/__init__.pyi`.)
    ///
    /// Accepts any iterable of `str` — a list, a generator, or an open file. The
    /// GIL is released for the parsing itself, as with `parse`.
    ///
    /// Args:
    ///     variants: Iterable of HGVS strings.
    ///     workers: Number of worker threads. 0 (default) uses all available
    ///         cores; 1 runs serially; N uses N threads.
    ///
    /// Returns:
    ///     BatchStream yielding one BatchItem per input, in input order.
    #[pyo3(signature = (variants, workers=0))]
    fn parse_streaming(
        &self,
        variants: Bound<'_, pyo3::PyAny>,
        workers: usize,
    ) -> PyResult<PyBatchStream> {
        self.streaming(variants, workers, StreamOp::Parse)
    }

    /// Parse and normalize an *iterable* of HGVS strings, yielding results lazily
    /// (#975). See `parse_streaming` for the rationale and the memory numbers.
    ///
    /// Args:
    ///     variants: Iterable of HGVS strings.
    ///     workers: Number of worker threads. 0 (default) uses all available
    ///         cores; 1 runs serially; N uses N threads.
    ///
    /// Returns:
    ///     BatchStream yielding one BatchItem per input, in input order.
    #[pyo3(signature = (variants, workers=0))]
    fn parse_and_normalize_streaming(
        &self,
        variants: Bound<'_, pyo3::PyAny>,
        workers: usize,
    ) -> PyResult<PyBatchStream> {
        self.streaming(variants, workers, StreamOp::ParseAndNormalize)
    }

    /// Parse and *re-derive* an *iterable* of HGVS strings, yielding results lazily
    /// (#975). The streaming counterpart of `parse_and_rederive` — use it for a
    /// large corpus, where materializing one result object per input is the
    /// dominant cost. See `parse_streaming` for the rationale and memory numbers,
    /// and `parse_and_rederive` for how re-derivation differs from normalization.
    ///
    /// Args:
    ///     variants: Iterable of HGVS strings.
    ///     max_grid_cells: Largest alignment grid, in cells (as
    ///         `Normalizer.rederive`). None uses the default.
    ///     recommended_form: When True, also apply `normalize`'s recommended-form
    ///         rules to each re-derived description.
    ///     workers: Number of worker threads. 0 (default) uses all available
    ///         cores; 1 runs serially; N uses N threads.
    ///
    /// Returns:
    ///     BatchStream yielding one BatchItem per input, in input order.
    ///
    /// Raises:
    ///     ValueError: for a `max_grid_cells` of 0, matching `parse_and_rederive`.
    #[pyo3(signature = (variants, *, max_grid_cells=None, recommended_form=false, workers=0))]
    fn parse_and_rederive_streaming(
        &self,
        variants: Bound<'_, pyo3::PyAny>,
        max_grid_cells: Option<usize>,
        recommended_form: bool,
        workers: usize,
    ) -> PyResult<PyBatchStream> {
        // Reject a zero grid up front, as `parse_and_rederive` does, so the error
        // is raised at the call rather than on the first `__next__`.
        if max_grid_cells == Some(0) {
            return Err(PyValueError::new_err(
                "max_grid_cells must be positive; 0 admits no alignment grid at all",
            ));
        }
        self.streaming(
            variants,
            workers,
            StreamOp::Rederive {
                max_grid_cells,
                recommended_form,
            },
        )
    }

    /// Parse multiple HGVS strings with progress callback
    ///
    /// Args:
    ///     variants: List of HGVS strings to parse
    ///     callback: Python callable that receives BatchProgress
    ///
    /// Returns:
    ///     BatchResult with parsed variants and errors
    fn parse_with_progress(
        &self,
        variants: Vec<String>,
        callback: Bound<'_, pyo3::PyAny>,
    ) -> PyResult<PyBatchResult> {
        let result = self.processor.parse_with_progress(&variants, |progress| {
            let py_progress = PyBatchProgress::from(&progress);
            // Call the Python callback, ignoring errors
            let _ = callback.call1((py_progress,));
        });
        Ok(PyBatchResult { inner: result })
    }
}

impl PyBatchProcessor {
    /// Shared construction for the two streaming entry points.
    ///
    /// `iter()` rather than assuming the argument is already an iterator, so a
    /// list works as naturally as a generator — and so the `TypeError` for a
    /// non-iterable argument is raised here, at the call, rather than on the
    /// first `next()`.
    fn streaming(
        &self,
        variants: Bound<'_, pyo3::PyAny>,
        workers: usize,
        op: StreamOp,
    ) -> PyResult<PyBatchStream> {
        let source = variants
            .call_method0("__iter__")
            .or_else(|_| pyo3::types::PyIterator::from_object(&variants).map(|it| it.into_any()))?;
        Ok(PyBatchStream {
            processor: std::sync::Arc::clone(&self.processor),
            source: source.unbind(),
            op,
            workers,
            pending: std::collections::VecDeque::new(),
            exhausted: false,
        })
    }

    /// Build a processor from a provider, capturing capability before the
    /// provider is moved into the inner processor, and emit the one-time
    /// reduced-capability warning (#1012).
    fn from_provider(py: Python<'_>, provider: PyProvider, kind: ProviderKind) -> PyResult<Self> {
        let has_genomic_data = provider.has_genomic_data();
        let has_protein_data = provider.has_protein_data();
        let processor = Self {
            processor: std::sync::Arc::new(BatchProcessor::new(provider)),
            kind,
            has_genomic_data,
            has_protein_data,
        };
        emit_reduced_capability_warning(
            py,
            has_genomic_data,
            kind,
            "BatchProcessor",
            "BatchProcessor.from_manifest(...)",
        )?;
        Ok(processor)
    }
}

// ============================================================================
// Error Handling Module
// ============================================================================

/// Error handling mode
#[pyclass(name = "ErrorMode", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyErrorMode {
    /// Strict mode - reject all non-standard input
    Strict = 0,
    /// Lenient mode - auto-correct with warnings
    Lenient = 1,
    /// Silent mode - auto-correct without warnings
    Silent = 2,
}

native_enum_pymethods! {
    PyErrorMode as "ErrorMode",
    values {
        0 => Strict,
        1 => Lenient,
        2 => Silent,
    },
}

impl From<ErrorMode> for PyErrorMode {
    fn from(mode: ErrorMode) -> Self {
        match mode {
            ErrorMode::Strict => PyErrorMode::Strict,
            ErrorMode::Lenient => PyErrorMode::Lenient,
            ErrorMode::Silent => PyErrorMode::Silent,
        }
    }
}

impl From<PyErrorMode> for ErrorMode {
    fn from(mode: PyErrorMode) -> Self {
        match mode {
            PyErrorMode::Strict => ErrorMode::Strict,
            PyErrorMode::Lenient => ErrorMode::Lenient,
            PyErrorMode::Silent => ErrorMode::Silent,
        }
    }
}

/// Error type for configurable error handling
#[pyclass(name = "ErrorType", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyErrorType {
    LowercaseAminoAcid = 0,
    MissingVersion = 1,
    WrongDashCharacter = 2,
    ExtraWhitespace = 3,
    ProteinSubstitutionArrow = 4,
    // Discriminant 5 was `PositionZero` (W4002), retired in issue #269.
    // The numeric value is intentionally skipped so existing variants keep
    // their stable repr-C discriminants — Python consumers that hold any
    // value other than 5 continue to round-trip unchanged.
    SingleLetterAminoAcid = 6,
    WrongQuoteCharacter = 7,
    LowercaseAccessionPrefix = 8,
    MixedCaseEditType = 9,
    OldSubstitutionSyntax = 10,
    InvalidUnicodeCharacter = 11,
    SwappedPositions = 12,
    TrailingAnnotation = 13,
    MissingCoordinatePrefix = 14,
    OldAlleleFormat = 15,
    RefSeqMismatch = 16,
    DeprecatedStopCodonStar = 17,
    DeprecatedStopCodonX = 18,
    DeprecatedFrameshiftStar = 19,
    DeprecatedFrameshiftX = 20,
    DelSizeSuffix = 21,
    EmptyDelinsInsert = 22,
    RedundantRepeatLabel = 23,
    SinglePositionRange = 24,
    DeprecatedIvsNotation = 25,
    DeprecatedConSyntax = 26,
    LengthMismatch = 27,
    AlleleFractionAnnotation = 28,
    ClinVarProseMultiAllelic = 29,
    // 30 is W3020 RnaThymineCanonicalized (in main). 31 is W3021
    // ProteinBracketedAaInsertion (in main). 32 is W4004 PositionPastEnd.
    // 33 is W5003 VariantExceedsReference. 34 is W3019 NonSpecMosaicForm
    // (in main). 35 is W5002 OverlapConflictingEdits (in main). 36 is
    // W3022 InitiatorMetCanonicalization. The W-code is the canonical
    // identity; the integer is only a Python-side ABI tag.
    RnaThymineCanonicalized = 30,
    ProteinBracketedAaInsertion = 31,
    PositionPastEnd = 32,
    VariantExceedsReference = 33,
    NonSpecMosaicForm = 34,
    OverlapConflictingEdits = 35,
    InitiatorMetCanonicalization = 36,
    // 37 is W3023 DupSizeSuffix, 38 is W3024 DupExplicitSeq, 39 is W3025
    // DelExplicitSeq — soft-prohibition warnings for dup<N>/dup<seq>/del<seq>.
    DupSizeSuffix = 37,
    DupExplicitSeq = 38,
    DelExplicitSeq = 39,
    // 40 is W3026 NonConformantBracketCardinality — standalone single-member
    // allele bracket (c.[76A>C], p.[=]); brackets require >=2 cis members or
    // >=2 trans groups.
    NonConformantBracketCardinality = 40,
    // 41 is W4005 UnresolvableCentromere — `cen` has no sequence-derivable
    // coordinate; strict mode rejects, lenient/silent preserve (#488).
    UnresolvableCentromere = 41,
    // 42 is W4006 TranscriptFlankNotDescribable — pter/qter on a genomic-reference
    // c. denotes a 5'/3' transcript-flank position, not c.-numberable (#488).
    TranscriptFlankNotDescribable = 42,
    // 43 is W4007 IntronicOnBareTranscript — an intronic offset on a bare
    // transcript reference (no NG_(…)/NC_(…) context; scope in
    // `hgvs::bare_transcript_introns`, which exempts LRG_<N>t<k>); strict
    // mode rejects, lenient warns (#486).
    IntronicOnBareTranscript = 43,
    // 44 is W5004 IncompleteCdsStartReference — a c./p./r. variant against a
    // transcript with an incomplete (unconfirmed ATG) 5' CDS start
    // (cds_start_NF); strict mode rejects, lenient warns + preserves the
    // input unchanged, silent preserves without warning (#972).
    IncompleteCdsStartReference = 44,
    // 45 is W3027 InsertionWithoutInsertedSequence — a bare `ins` (an
    // insertion with no inserted sequence); rejected in every mode, since the
    // missing bases are not recoverable from the description (#1162).
    InsertionWithoutInsertedSequence = 45,
    // 47 is W3028 AlignmentOnlySymbolInDescription — the description states one
    // of `background/standards.md`'s daggered "used in alignment only" symbols
    // (`X` masked nucleotide, `-` gap of indeterminate length). Strict rejects
    // at parse; lenient warns and silent is quiet, and both then fail at
    // normalize since a masked base cannot be resolved (#1627). Numbered after
    // 46 so the existing discriminants are unchanged.
    AlignmentOnlySymbolInDescription = 47,
    // 50 is W3029 InsertionSizeCountWithoutSequence — the insertion states a
    // COUNT of nucleotides where the inserted sequence belongs (`ins6`),
    // which `checklist.md:33` does not allow. Strict rejects at parse; lenient
    // warns and silent is quiet, and both then fail at normalize since a count
    // names no bases (#1789). Numbered after 49 so the existing discriminants
    // are unchanged.
    //
    // It was 49 on this branch's original base, where 49 was free. #1969 landed
    // `GenomicPositionOffset = 49` first, and the rebase merged both additions
    // with no textual conflict — the two declarations sit on different lines —
    // so the collision surfaced only as `E0081` under `--features python`, which
    // the `--features dev` gate does not build. The `from_u8` arm below already
    // reads `50 => InsertionSizeCountWithoutSequence`; this is the declaration
    // catching up to it.
    InsertionSizeCountWithoutSequence = 50,
    // 46 is W5005 MembersCoalescedFromReportedForm — normalization returned
    // fewer cis members than the input described. Purely informational: the
    // normalized string is identical whether or not it is emitted. It carries
    // the provenance `DNA/delins.md:79-84` asks about ("the two variants may
    // have been reported ... individually"), which the canonical string
    // deliberately does not, since making the output depend on the input's
    // spelling is the non-confluence #1235 removes.
    MembersCoalescedFromReportedForm = 46,
    // 48 is W4008 NonCodingPositionOutsideTranscript — an `n.`-axis description
    // states a `-N` position, a zone `background/numbering.md:52` does not put
    // on the non-coding DNA axis (it numbers that axis from the first to the
    // last nucleotide of the reference sequence, and `:53` grants intronic
    // offsets as its only other zone). Strict rejects at parse; lenient warns
    // and silent is quiet — the mode gate is kept because five real ClinVar
    // rows are `n.-N`. Its `*N` sibling has none (0 of 103,762 corpus rows) and
    // is refused in every mode as E1003, so it never reaches this enum. The
    // coding axis keeps both zones — they are CDS-anchored and inside the
    // transcript — and the `r.` axis is untouched because `numbering.md:58`
    // makes its zone set a property of the underlying reference, which the
    // parser cannot resolve (#1748). Numbered after 47 so the existing
    // discriminants are unchanged.
    NonCodingPositionOutsideTranscript = 48,
    // 49 is W4009 GenomicPositionOffset — the description states a `+`/`-`
    // offset on a genomic-family (`g.`/`m.`/`o.`) position, which
    // `background/numbering.md:6`/`:8`/`:11` say "do not include" one. Strict
    // rejects at parse; lenient warns and silent is quiet, and both then fail at
    // normalize since a genomic accession carries no exon boundary for the
    // offset to be measured from (#1628). Numbered after 48 so the existing
    // discriminants are unchanged.
    GenomicPositionOffset = 49,
}

native_enum_pymethods! {
    PyErrorType as "ErrorType",
    values {
        0 => LowercaseAminoAcid,
        1 => MissingVersion,
        2 => WrongDashCharacter,
        3 => ExtraWhitespace,
        4 => ProteinSubstitutionArrow,
        6 => SingleLetterAminoAcid,
        7 => WrongQuoteCharacter,
        8 => LowercaseAccessionPrefix,
        9 => MixedCaseEditType,
        10 => OldSubstitutionSyntax,
        11 => InvalidUnicodeCharacter,
        12 => SwappedPositions,
        13 => TrailingAnnotation,
        14 => MissingCoordinatePrefix,
        15 => OldAlleleFormat,
        16 => RefSeqMismatch,
        17 => DeprecatedStopCodonStar,
        18 => DeprecatedStopCodonX,
        19 => DeprecatedFrameshiftStar,
        20 => DeprecatedFrameshiftX,
        21 => DelSizeSuffix,
        22 => EmptyDelinsInsert,
        23 => RedundantRepeatLabel,
        24 => SinglePositionRange,
        25 => DeprecatedIvsNotation,
        26 => DeprecatedConSyntax,
        27 => LengthMismatch,
        28 => AlleleFractionAnnotation,
        29 => ClinVarProseMultiAllelic,
        30 => RnaThymineCanonicalized,
        31 => ProteinBracketedAaInsertion,
        32 => PositionPastEnd,
        33 => VariantExceedsReference,
        34 => NonSpecMosaicForm,
        35 => OverlapConflictingEdits,
        36 => InitiatorMetCanonicalization,
        37 => DupSizeSuffix,
        38 => DupExplicitSeq,
        39 => DelExplicitSeq,
        40 => NonConformantBracketCardinality,
        41 => UnresolvableCentromere,
        42 => TranscriptFlankNotDescribable,
        43 => IntronicOnBareTranscript,
        44 => IncompleteCdsStartReference,
        45 => InsertionWithoutInsertedSequence,
        46 => MembersCoalescedFromReportedForm,
        47 => AlignmentOnlySymbolInDescription,
        48 => NonCodingPositionOutsideTranscript,
        49 => GenomicPositionOffset,
        50 => InsertionSizeCountWithoutSequence,
    },
}

impl From<ErrorType> for PyErrorType {
    fn from(t: ErrorType) -> Self {
        match t {
            ErrorType::LowercaseAminoAcid => PyErrorType::LowercaseAminoAcid,
            ErrorType::MissingVersion => PyErrorType::MissingVersion,
            ErrorType::WrongDashCharacter => PyErrorType::WrongDashCharacter,
            ErrorType::ExtraWhitespace => PyErrorType::ExtraWhitespace,
            ErrorType::ProteinSubstitutionArrow => PyErrorType::ProteinSubstitutionArrow,
            ErrorType::SingleLetterAminoAcid => PyErrorType::SingleLetterAminoAcid,
            ErrorType::WrongQuoteCharacter => PyErrorType::WrongQuoteCharacter,
            ErrorType::LowercaseAccessionPrefix => PyErrorType::LowercaseAccessionPrefix,
            ErrorType::MixedCaseEditType => PyErrorType::MixedCaseEditType,
            ErrorType::OldSubstitutionSyntax => PyErrorType::OldSubstitutionSyntax,
            ErrorType::InvalidUnicodeCharacter => PyErrorType::InvalidUnicodeCharacter,
            ErrorType::SwappedPositions => PyErrorType::SwappedPositions,
            ErrorType::TrailingAnnotation => PyErrorType::TrailingAnnotation,
            ErrorType::MissingCoordinatePrefix => PyErrorType::MissingCoordinatePrefix,
            ErrorType::OldAlleleFormat => PyErrorType::OldAlleleFormat,
            ErrorType::RefSeqMismatch => PyErrorType::RefSeqMismatch,
            ErrorType::DeprecatedStopCodonStar => PyErrorType::DeprecatedStopCodonStar,
            ErrorType::DeprecatedStopCodonX => PyErrorType::DeprecatedStopCodonX,
            ErrorType::DeprecatedFrameshiftStar => PyErrorType::DeprecatedFrameshiftStar,
            ErrorType::DeprecatedFrameshiftX => PyErrorType::DeprecatedFrameshiftX,
            ErrorType::DelSizeSuffix => PyErrorType::DelSizeSuffix,
            ErrorType::EmptyDelinsInsert => PyErrorType::EmptyDelinsInsert,
            ErrorType::RedundantRepeatLabel => PyErrorType::RedundantRepeatLabel,
            ErrorType::SinglePositionRange => PyErrorType::SinglePositionRange,
            ErrorType::DeprecatedIvsNotation => PyErrorType::DeprecatedIvsNotation,
            ErrorType::DeprecatedConSyntax => PyErrorType::DeprecatedConSyntax,
            ErrorType::LengthMismatch => PyErrorType::LengthMismatch,
            ErrorType::AlleleFractionAnnotation => PyErrorType::AlleleFractionAnnotation,
            ErrorType::ClinVarProseMultiAllelic => PyErrorType::ClinVarProseMultiAllelic,
            ErrorType::RnaThymineCanonicalized => PyErrorType::RnaThymineCanonicalized,
            ErrorType::ProteinBracketedAaInsertion => PyErrorType::ProteinBracketedAaInsertion,
            ErrorType::NonSpecMosaicForm => PyErrorType::NonSpecMosaicForm,
            ErrorType::VariantExceedsReference => PyErrorType::VariantExceedsReference,
            ErrorType::PositionPastEnd => PyErrorType::PositionPastEnd,
            ErrorType::OverlapConflictingEdits => PyErrorType::OverlapConflictingEdits,
            ErrorType::InitiatorMetCanonicalization => PyErrorType::InitiatorMetCanonicalization,
            ErrorType::DupSizeSuffix => PyErrorType::DupSizeSuffix,
            ErrorType::DupExplicitSeq => PyErrorType::DupExplicitSeq,
            ErrorType::DelExplicitSeq => PyErrorType::DelExplicitSeq,
            ErrorType::NonConformantBracketCardinality => {
                PyErrorType::NonConformantBracketCardinality
            }
            ErrorType::UnresolvableCentromere => PyErrorType::UnresolvableCentromere,
            ErrorType::TranscriptFlankNotDescribable => PyErrorType::TranscriptFlankNotDescribable,
            ErrorType::IntronicOnBareTranscript => PyErrorType::IntronicOnBareTranscript,
            ErrorType::IncompleteCdsStartReference => PyErrorType::IncompleteCdsStartReference,
            ErrorType::MembersCoalescedFromReportedForm => {
                PyErrorType::MembersCoalescedFromReportedForm
            }
            ErrorType::InsertionWithoutInsertedSequence => {
                PyErrorType::InsertionWithoutInsertedSequence
            }
            ErrorType::AlignmentOnlySymbolInDescription => {
                PyErrorType::AlignmentOnlySymbolInDescription
            }
            ErrorType::NonCodingPositionOutsideTranscript => {
                PyErrorType::NonCodingPositionOutsideTranscript
            }
            ErrorType::GenomicPositionOffset => PyErrorType::GenomicPositionOffset,
            ErrorType::InsertionSizeCountWithoutSequence => {
                PyErrorType::InsertionSizeCountWithoutSequence
            }
        }
    }
}

impl From<PyErrorType> for ErrorType {
    fn from(t: PyErrorType) -> Self {
        match t {
            PyErrorType::LowercaseAminoAcid => ErrorType::LowercaseAminoAcid,
            PyErrorType::MissingVersion => ErrorType::MissingVersion,
            PyErrorType::WrongDashCharacter => ErrorType::WrongDashCharacter,
            PyErrorType::ExtraWhitespace => ErrorType::ExtraWhitespace,
            PyErrorType::ProteinSubstitutionArrow => ErrorType::ProteinSubstitutionArrow,
            PyErrorType::SingleLetterAminoAcid => ErrorType::SingleLetterAminoAcid,
            PyErrorType::WrongQuoteCharacter => ErrorType::WrongQuoteCharacter,
            PyErrorType::LowercaseAccessionPrefix => ErrorType::LowercaseAccessionPrefix,
            PyErrorType::MixedCaseEditType => ErrorType::MixedCaseEditType,
            PyErrorType::OldSubstitutionSyntax => ErrorType::OldSubstitutionSyntax,
            PyErrorType::InvalidUnicodeCharacter => ErrorType::InvalidUnicodeCharacter,
            PyErrorType::SwappedPositions => ErrorType::SwappedPositions,
            PyErrorType::TrailingAnnotation => ErrorType::TrailingAnnotation,
            PyErrorType::MissingCoordinatePrefix => ErrorType::MissingCoordinatePrefix,
            PyErrorType::OldAlleleFormat => ErrorType::OldAlleleFormat,
            PyErrorType::RefSeqMismatch => ErrorType::RefSeqMismatch,
            PyErrorType::DeprecatedStopCodonStar => ErrorType::DeprecatedStopCodonStar,
            PyErrorType::DeprecatedStopCodonX => ErrorType::DeprecatedStopCodonX,
            PyErrorType::DeprecatedFrameshiftStar => ErrorType::DeprecatedFrameshiftStar,
            PyErrorType::DeprecatedFrameshiftX => ErrorType::DeprecatedFrameshiftX,
            PyErrorType::DelSizeSuffix => ErrorType::DelSizeSuffix,
            PyErrorType::EmptyDelinsInsert => ErrorType::EmptyDelinsInsert,
            PyErrorType::RedundantRepeatLabel => ErrorType::RedundantRepeatLabel,
            PyErrorType::SinglePositionRange => ErrorType::SinglePositionRange,
            PyErrorType::DeprecatedIvsNotation => ErrorType::DeprecatedIvsNotation,
            PyErrorType::DeprecatedConSyntax => ErrorType::DeprecatedConSyntax,
            PyErrorType::LengthMismatch => ErrorType::LengthMismatch,
            PyErrorType::AlleleFractionAnnotation => ErrorType::AlleleFractionAnnotation,
            PyErrorType::ClinVarProseMultiAllelic => ErrorType::ClinVarProseMultiAllelic,
            PyErrorType::RnaThymineCanonicalized => ErrorType::RnaThymineCanonicalized,
            PyErrorType::ProteinBracketedAaInsertion => ErrorType::ProteinBracketedAaInsertion,
            PyErrorType::NonSpecMosaicForm => ErrorType::NonSpecMosaicForm,
            PyErrorType::VariantExceedsReference => ErrorType::VariantExceedsReference,
            PyErrorType::PositionPastEnd => ErrorType::PositionPastEnd,
            PyErrorType::OverlapConflictingEdits => ErrorType::OverlapConflictingEdits,
            PyErrorType::InitiatorMetCanonicalization => ErrorType::InitiatorMetCanonicalization,
            PyErrorType::DupSizeSuffix => ErrorType::DupSizeSuffix,
            PyErrorType::DupExplicitSeq => ErrorType::DupExplicitSeq,
            PyErrorType::DelExplicitSeq => ErrorType::DelExplicitSeq,
            PyErrorType::NonConformantBracketCardinality => {
                ErrorType::NonConformantBracketCardinality
            }
            PyErrorType::UnresolvableCentromere => ErrorType::UnresolvableCentromere,
            PyErrorType::TranscriptFlankNotDescribable => ErrorType::TranscriptFlankNotDescribable,
            PyErrorType::IntronicOnBareTranscript => ErrorType::IntronicOnBareTranscript,
            PyErrorType::IncompleteCdsStartReference => ErrorType::IncompleteCdsStartReference,
            PyErrorType::MembersCoalescedFromReportedForm => {
                ErrorType::MembersCoalescedFromReportedForm
            }
            PyErrorType::InsertionWithoutInsertedSequence => {
                ErrorType::InsertionWithoutInsertedSequence
            }
            PyErrorType::AlignmentOnlySymbolInDescription => {
                ErrorType::AlignmentOnlySymbolInDescription
            }
            PyErrorType::NonCodingPositionOutsideTranscript => {
                ErrorType::NonCodingPositionOutsideTranscript
            }
            PyErrorType::GenomicPositionOffset => ErrorType::GenomicPositionOffset,
            PyErrorType::InsertionSizeCountWithoutSequence => {
                ErrorType::InsertionSizeCountWithoutSequence
            }
        }
    }
}

/// Override behavior for a specific error type
#[pyclass(name = "ErrorOverride", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyErrorOverride {
    /// Use the base mode's behavior
    Default = 0,
    /// Always return an error
    Reject = 1,
    /// Auto-correct and emit a warning
    WarnCorrect = 2,
    /// Auto-correct without warning
    SilentCorrect = 3,
    /// Accept the input as-is without correction
    Accept = 4,
}

native_enum_pymethods! {
    PyErrorOverride as "ErrorOverride",
    values {
        0 => Default,
        1 => Reject,
        2 => WarnCorrect,
        3 => SilentCorrect,
        4 => Accept,
    },
}

impl From<ErrorOverride> for PyErrorOverride {
    fn from(o: ErrorOverride) -> Self {
        match o {
            ErrorOverride::Default => PyErrorOverride::Default,
            ErrorOverride::Reject => PyErrorOverride::Reject,
            ErrorOverride::WarnCorrect => PyErrorOverride::WarnCorrect,
            ErrorOverride::SilentCorrect => PyErrorOverride::SilentCorrect,
            ErrorOverride::Accept => PyErrorOverride::Accept,
        }
    }
}

impl From<PyErrorOverride> for ErrorOverride {
    fn from(o: PyErrorOverride) -> Self {
        match o {
            PyErrorOverride::Default => ErrorOverride::Default,
            PyErrorOverride::Reject => ErrorOverride::Reject,
            PyErrorOverride::WarnCorrect => ErrorOverride::WarnCorrect,
            PyErrorOverride::SilentCorrect => ErrorOverride::SilentCorrect,
            PyErrorOverride::Accept => ErrorOverride::Accept,
        }
    }
}

/// Warning generated during preprocessing
#[pyclass(name = "CorrectionWarning", from_py_object)]
#[derive(Clone)]
pub struct PyCorrectionWarning {
    #[pyo3(get)]
    pub error_type: PyErrorType,
    #[pyo3(get)]
    pub message: String,
    #[pyo3(get)]
    pub original: String,
    #[pyo3(get)]
    pub corrected: String,
}

impl From<&CorrectionWarning> for PyCorrectionWarning {
    fn from(w: &CorrectionWarning) -> Self {
        Self {
            error_type: w.error_type.into(),
            message: w.message.clone(),
            original: w.original.clone(),
            corrected: w.corrected.clone(),
        }
    }
}

#[pymethods]
impl PyCorrectionWarning {
    fn __repr__(&self) -> String {
        format!(
            "CorrectionWarning({:?}: '{}' -> '{}')",
            self.error_type, self.original, self.corrected
        )
    }
}

/// Error handling configuration
#[pyclass(name = "ErrorConfig", from_py_object)]
#[derive(Clone)]
pub struct PyErrorConfig {
    inner: ErrorConfig,
}

#[pymethods]
impl PyErrorConfig {
    /// Create a strict configuration (reject all non-standard input)
    #[staticmethod]
    fn strict() -> Self {
        Self {
            inner: ErrorConfig::strict(),
        }
    }

    /// Create a lenient configuration (auto-correct with warnings)
    #[staticmethod]
    fn lenient() -> Self {
        Self {
            inner: ErrorConfig::lenient(),
        }
    }

    /// Create a silent configuration (auto-correct without warnings)
    #[staticmethod]
    fn silent() -> Self {
        Self {
            inner: ErrorConfig::silent(),
        }
    }

    /// Add an override for a specific error type
    fn with_override(&self, error_type: PyErrorType, override_: PyErrorOverride) -> Self {
        Self {
            inner: self
                .inner
                .clone()
                .with_override(error_type.into(), override_.into()),
        }
    }

    /// Get the current error mode
    #[getter]
    fn mode(&self) -> PyErrorMode {
        self.inner.mode.into()
    }

    /// Check if the given error type should be rejected
    fn should_reject(&self, error_type: PyErrorType) -> bool {
        self.inner.should_reject(error_type.into())
    }

    /// Check if the given error type should be corrected
    fn should_correct(&self, error_type: PyErrorType) -> bool {
        self.inner.should_correct(error_type.into())
    }

    /// Check if the given error type should emit a warning
    fn should_warn(&self, error_type: PyErrorType) -> bool {
        self.inner.should_warn(error_type.into())
    }
}

/// Parse result with warnings
#[pyclass(name = "ParseResultWithWarnings")]
pub struct PyParseResultWithWarnings {
    #[pyo3(get)]
    pub variant: PyHgvsVariant,
    #[pyo3(get)]
    pub warnings: Vec<PyCorrectionWarning>,
    #[pyo3(get)]
    pub original_input: String,
    #[pyo3(get)]
    pub preprocessed_input: String,
}

#[pymethods]
impl PyParseResultWithWarnings {
    /// Returns true if there were any corrections made
    fn had_corrections(&self) -> bool {
        self.original_input != self.preprocessed_input
    }

    /// Returns true if there are any warnings
    fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }
}

/// Parse an HGVS string with lenient error handling
///
/// Args:
///     hgvs_string: The HGVS variant description to parse
///     config: Optional ErrorConfig (defaults to lenient mode)
///
/// Returns:
///     ParseResultWithWarnings containing the parsed variant and any warnings
///
/// Raises:
///     ValueError: If the HGVS string cannot be parsed even after corrections
#[pyfunction]
#[pyo3(signature = (hgvs_string, config=None))]
fn parse_lenient(
    hgvs_string: &str,
    config: Option<&PyErrorConfig>,
) -> PyResult<PyParseResultWithWarnings> {
    let config = config
        .map(|c| c.inner.clone())
        .unwrap_or_else(ErrorConfig::lenient);

    let preprocessor = config.preprocessor();
    let mut preprocess_result = preprocessor.preprocess(hgvs_string);

    if let Some(rejection) = preprocess_result.take_rejection_error() {
        // Surface the rejecting phase's own diagnosis. A rejection records its
        // message and structured code in `error` and leaves `warnings` empty,
        // so the old `{:?}` of the warning list printed `Preprocessing failed:
        // []` and dropped the reason entirely (#1162).
        // `FerroError::Parse`'s Display already opens with "Parse error at
        // position N", so it is passed through unprefixed.
        return Err(ferro_typed("ParseError", rejection.to_string(), &rejection));
    }

    let variant = parse_hgvs(&preprocess_result.preprocessed)
        .map_err(|e| ferro_typed("ParseError", format!("Parse error: {e}"), &e))?;

    Ok(PyParseResultWithWarnings {
        variant: PyHgvsVariant { inner: variant },
        warnings: preprocess_result
            .warnings
            .iter()
            .map(|w| w.into())
            .collect(),
        original_input: hgvs_string.to_string(),
        preprocessed_input: preprocess_result.preprocessed,
    })
}

// ============================================================================
// Backtranslation Module
// ============================================================================

/// A codon change representing a DNA variant
#[pyclass(name = "CodonChange", from_py_object)]
#[derive(Clone)]
pub struct PyCodonChange {
    inner: CodonChange,
}

#[pymethods]
impl PyCodonChange {
    /// Reference codon (e.g., "CTT")
    #[getter]
    fn ref_codon(&self) -> String {
        self.inner.ref_codon.to_string()
    }

    /// Alternate codon (e.g., "TTT")
    #[getter]
    fn alt_codon(&self) -> String {
        self.inner.alt_codon.to_string()
    }

    /// Position(s) in codon that changed (1-indexed)
    ///
    /// Widened from the underlying `u8` because pyo3 special-cases `Vec<u8>`
    /// to Python `bytes`, which is not the `list[int]` the stub declares and
    /// not what a list of positions should be (#1246).
    #[getter]
    fn changed_positions(&self) -> Vec<usize> {
        self.inner
            .changed_positions
            .iter()
            .map(|position| *position as usize)
            .collect()
    }

    /// Number of nucleotide changes
    fn num_changes(&self) -> usize {
        self.inner.nucleotide_changes.len()
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        format!(
            "CodonChange({} -> {}, positions={:?})",
            self.inner.ref_codon, self.inner.alt_codon, self.inner.changed_positions
        )
    }
}

/// Codon table (genetic code)
#[pyclass(name = "CodonTable", from_py_object)]
#[derive(Clone)]
pub struct PyCodonTable {
    inner: CodonTable,
}

#[pymethods]
impl PyCodonTable {
    /// Get the standard genetic code
    #[staticmethod]
    fn standard() -> Self {
        Self {
            inner: CodonTable::standard(),
        }
    }
}

/// Backtranslation engine for converting protein changes to DNA changes
#[pyclass(name = "Backtranslator")]
pub struct PyBacktranslator {
    inner: Backtranslator,
}

#[pymethods]
impl PyBacktranslator {
    /// Create a new backtranslator with the given codon table
    #[new]
    #[pyo3(signature = (codon_table=None))]
    fn new(codon_table: Option<&PyCodonTable>) -> Self {
        let table = codon_table
            .map(|t| t.inner.clone())
            .unwrap_or_else(CodonTable::standard);
        Self {
            inner: Backtranslator::new(table),
        }
    }

    /// Create a backtranslator with the standard genetic code
    #[staticmethod]
    fn standard() -> Self {
        Self {
            inner: Backtranslator::standard(),
        }
    }

    /// Backtranslate an amino acid substitution
    ///
    /// Args:
    ///     ref_aa: Reference amino acid (3-letter code, e.g., "Leu")
    ///     alt_aa: Alternate amino acid (3-letter code, e.g., "Phe")
    ///
    /// Returns:
    ///     List of possible CodonChange objects (single-nucleotide changes only)
    fn backtranslate_substitution(
        &self,
        ref_aa: &str,
        alt_aa: &str,
    ) -> PyResult<Vec<PyCodonChange>> {
        let ref_aa = parse_amino_acid(ref_aa)?;
        let alt_aa = parse_amino_acid(alt_aa)?;
        Ok(self
            .inner
            .backtranslate_substitution(&ref_aa, &alt_aa)
            .into_iter()
            .map(|c| PyCodonChange { inner: c })
            .collect())
    }

    /// Backtranslate a nonsense mutation (amino acid to stop codon)
    ///
    /// Args:
    ///     ref_aa: Reference amino acid (3-letter code)
    ///
    /// Returns:
    ///     List of possible CodonChange objects
    fn backtranslate_to_stop(&self, ref_aa: &str) -> PyResult<Vec<PyCodonChange>> {
        let ref_aa = parse_amino_acid(ref_aa)?;
        Ok(self
            .inner
            .backtranslate_to_stop(&ref_aa)
            .into_iter()
            .map(|c| PyCodonChange { inner: c })
            .collect())
    }

    /// Backtranslate a stop loss (stop codon to amino acid)
    ///
    /// Args:
    ///     alt_aa: Alternate amino acid (3-letter code)
    ///
    /// Returns:
    ///     List of possible CodonChange objects
    fn backtranslate_stop_loss(&self, alt_aa: &str) -> PyResult<Vec<PyCodonChange>> {
        let alt_aa = parse_amino_acid(alt_aa)?;
        Ok(self
            .inner
            .backtranslate_stop_loss(&alt_aa)
            .into_iter()
            .map(|c| PyCodonChange { inner: c })
            .collect())
    }
}

// ============================================================================
// rsID Module
// ============================================================================

/// Parse rsID string to numeric value
///
/// Args:
///     rsid: rsID string (e.g., "rs121913529" or "121913529")
///
/// Returns:
///     Numeric rsID value
///
/// Raises:
///     ValueError: If the rsID cannot be parsed
#[pyfunction]
fn parse_rsid_value(rsid: &str) -> PyResult<u64> {
    rust_parse_rsid(rsid).map_err(|e| ferro_typed("ParseError", format!("Invalid rsID: {e}"), &e))
}

/// Format numeric rsID to string with "rs" prefix
///
/// Args:
///     rsid_num: Numeric rsID value
///
/// Returns:
///     rsID string (e.g., "rs121913529")
#[pyfunction]
fn format_rsid_value(rsid_num: u64) -> String {
    format_rsid(rsid_num)
}

/// Result of rsID lookup
#[pyclass(name = "RsIdResult", from_py_object)]
#[derive(Clone)]
pub struct PyRsIdResult {
    inner: RsIdResult,
}

#[pymethods]
impl PyRsIdResult {
    #[getter]
    fn rsid(&self) -> &str {
        &self.inner.rsid
    }

    #[getter]
    fn contig(&self) -> &str {
        &self.inner.contig
    }

    #[getter]
    fn position(&self) -> u64 {
        self.inner.position
    }

    #[getter]
    fn reference(&self) -> &str {
        &self.inner.reference
    }

    #[getter]
    fn alternate(&self) -> &str {
        &self.inner.alternate
    }

    #[getter]
    fn hgvs(&self) -> Option<&str> {
        self.inner.hgvs.as_deref()
    }

    #[getter]
    fn allele_frequency(&self) -> Option<f64> {
        self.inner.allele_frequency
    }

    #[getter]
    fn clinical_significance(&self) -> Option<&str> {
        self.inner.clinical_significance.as_deref()
    }

    /// Check if this is a substitution (SNV)
    fn is_snv(&self) -> bool {
        self.inner.is_snv()
    }

    /// Check if this is a deletion
    fn is_deletion(&self) -> bool {
        self.inner.is_deletion()
    }

    /// Check if this is an insertion
    fn is_insertion(&self) -> bool {
        self.inner.is_insertion()
    }

    /// Generate simple genomic HGVS notation
    fn to_hgvs(&self) -> String {
        self.inner.to_hgvs()
    }

    fn __repr__(&self) -> String {
        format!(
            "RsIdResult({}, {}:{}, {}>{})",
            self.inner.rsid,
            self.inner.contig,
            self.inner.position,
            self.inner.reference,
            self.inner.alternate
        )
    }
}

/// Simple in-memory rsID lookup for testing
#[pyclass(name = "InMemoryRsIdLookup")]
pub struct PyInMemoryRsIdLookup {
    inner: InMemoryRsIdLookup,
}

#[pymethods]
impl PyInMemoryRsIdLookup {
    /// Create with common test variants (BRAF V600E, BRCA1 185delAG)
    #[staticmethod]
    fn with_test_data() -> Self {
        Self {
            inner: InMemoryRsIdLookup::with_test_data(),
        }
    }

    /// Look up rsID and return matching variants
    ///
    /// Args:
    ///     rsid: rsID string (e.g., "rs121913529")
    ///
    /// Returns:
    ///     List of RsIdResult objects
    ///
    /// Raises:
    ///     ValueError: If rsID not found
    fn lookup(&self, rsid: &str) -> PyResult<Vec<PyRsIdResult>> {
        use crate::rsid::RsIdLookup;
        self.inner
            .lookup(rsid)
            .map(|results| {
                results
                    .into_iter()
                    .map(|r| PyRsIdResult { inner: r })
                    .collect()
            })
            .map_err(|e| ferro_typed("ReferenceDataError", format!("Lookup failed: {e}"), &e))
    }

    /// Check if rsID exists
    fn contains(&self, rsid: &str) -> bool {
        use crate::rsid::RsIdLookup;
        self.inner.contains(rsid)
    }
}

// ============================================================================
// VCF Module
// ============================================================================

/// A VCF record
#[pyclass(name = "VcfRecord", from_py_object)]
#[derive(Clone)]
pub struct PyVcfRecord {
    inner: VcfRecord,
}

#[pymethods]
impl PyVcfRecord {
    /// Create a new VCF record
    ///
    /// Args:
    ///     chrom: Chromosome name (e.g., "chr7")
    ///     pos: 1-based position
    ///     reference: Reference allele
    ///     alternate: The alternate allele, as one string. It is stored as given and
    ///         not split on commas, so the record always has exactly one ALT.
    ///     id: Optional variant ID (e.g., rsID)
    #[new]
    #[pyo3(signature = (chrom, pos, reference, alternate, id=None))]
    fn new(chrom: &str, pos: u64, reference: &str, alternate: &str, id: Option<&str>) -> Self {
        Self {
            inner: VcfRecord {
                chrom: chrom.to_string(),
                pos,
                id: id.map(|s| s.to_string()),
                reference: reference.to_string(),
                alternate: vec![alternate.to_string()],
                quality: None,
                filter: None,
                info: std::collections::HashMap::new(),
                format: None,
                samples: Vec::new(),
                genome_build: GenomeBuild::default(),
            },
        }
    }

    /// Create a SNV record
    ///
    /// Args:
    ///     chrom: Chromosome name
    ///     pos: 1-based position
    ///     ref_base: Reference base (single character)
    ///     alt_base: Alternate base (single character)
    ///
    /// Raises:
    ///     ValueError: If ref_base or alt_base is empty
    #[staticmethod]
    fn snv(chrom: &str, pos: u64, ref_base: &str, alt_base: &str) -> PyResult<Self> {
        let ref_char = ref_base
            .chars()
            .next()
            .ok_or_else(|| PyValueError::new_err("ref_base must be a non-empty string"))?;
        let alt_char = alt_base
            .chars()
            .next()
            .ok_or_else(|| PyValueError::new_err("alt_base must be a non-empty string"))?;
        Ok(Self {
            inner: VcfRecord::snv(chrom, pos, ref_char, alt_char),
        })
    }

    #[getter]
    fn chrom(&self) -> &str {
        &self.inner.chrom
    }

    #[getter]
    fn pos(&self) -> u64 {
        self.inner.pos
    }

    #[getter]
    fn id(&self) -> Option<&str> {
        self.inner.id.as_deref()
    }

    #[getter]
    fn reference(&self) -> &str {
        &self.inner.reference
    }

    /// Get the first alternate allele (for simple variants)
    #[getter]
    fn alternate(&self) -> Option<&str> {
        self.inner.alternate.first().map(|s| s.as_str())
    }

    /// Get all alternate alleles
    #[getter]
    fn alternates(&self) -> Vec<String> {
        self.inner.alternate.clone()
    }

    fn __repr__(&self) -> String {
        let alt_str = self.inner.alternate.join(",");
        format!(
            "VcfRecord({}:{} {}>{})",
            self.inner.chrom, self.inner.pos, self.inner.reference, alt_str
        )
    }
}

/// Convert a VCF record to genomic HGVS notation
///
/// Args:
///     record: VcfRecord object
///     alt_index: Index of the alternate allele to convert (default 0)
///
/// Returns:
///     HgvsVariant object
///
/// Raises:
///     ProjectionError: If conversion fails (a subclass of ValueError and
///         RuntimeError).
#[pyfunction]
#[pyo3(signature = (record, alt_index=0))]
fn vcf_to_genomic_hgvs(record: &PyVcfRecord, alt_index: usize) -> PyResult<PyHgvsVariant> {
    rust_vcf_to_hgvs(&record.inner, alt_index)
        .map(|v| PyHgvsVariant {
            inner: HgvsVariant::Genome(v),
        })
        .map_err(|e| ferro_typed("ProjectionError", format!("Conversion error: {e}"), &e))
}

// ============================================================================
// Prepare Module
// ============================================================================

/// Configuration for reference data preparation
#[pyclass(name = "PrepareConfig", from_py_object)]
#[derive(Clone)]
pub struct PyPrepareConfig {
    inner: PrepareConfig,
}

#[pymethods]
impl PyPrepareConfig {
    /// Create a new prepare configuration
    #[new]
    #[pyo3(signature = (
        output_dir="ferro-reference",
        download_transcripts=true,
        download_genome=false,
        download_genome_grch37=false,
        download_refseqgene=false,
        download_lrg=false,
        download_cdot=true,
        skip_existing=true,
        dry_run=false,
        download_cdot_grch37=false,
        download_ensembl=false,
        backfill_transcripts=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        output_dir: &str,
        download_transcripts: bool,
        download_genome: bool,
        download_genome_grch37: bool,
        download_refseqgene: bool,
        download_lrg: bool,
        download_cdot: bool,
        skip_existing: bool,
        dry_run: bool,
        download_cdot_grch37: bool,
        download_ensembl: bool,
        backfill_transcripts: Option<&str>,
    ) -> Self {
        Self {
            inner: PrepareConfig {
                output_dir: std::path::PathBuf::from(output_dir),
                download_transcripts,
                download_proteins: false,
                download_genome,
                download_genome_grch37,
                download_refseqgene,
                download_lrg,
                download_cdot,
                download_cdot_grch37,
                download_ensembl,
                skip_existing,
                clinvar_file: None,
                patterns_file: None,
                validate_canonical_accessions: None,
                derive_ng_placements: None,
                backfill_transcripts: backfill_transcripts.map(std::path::PathBuf::from),
                genome: "grch38".to_string(),
                dry_run,
            },
        }
    }

    #[getter]
    fn output_dir(&self) -> String {
        self.inner.output_dir.display().to_string()
    }

    #[getter]
    fn download_transcripts(&self) -> bool {
        self.inner.download_transcripts
    }

    #[getter]
    fn download_genome(&self) -> bool {
        self.inner.download_genome
    }

    #[getter]
    fn download_cdot(&self) -> bool {
        self.inner.download_cdot
    }

    #[getter]
    fn download_cdot_grch37(&self) -> bool {
        self.inner.download_cdot_grch37
    }

    #[getter]
    fn download_ensembl(&self) -> bool {
        self.inner.download_ensembl
    }

    #[getter]
    fn backfill_transcripts(&self) -> Option<String> {
        self.inner
            .backfill_transcripts
            .as_ref()
            .map(|p| p.display().to_string())
    }
}

/// Manifest of prepared reference data
#[pyclass(name = "ReferenceManifest", from_py_object)]
#[derive(Clone)]
pub struct PyReferenceManifest {
    inner: ReferenceManifest,
}

#[pymethods]
impl PyReferenceManifest {
    #[getter]
    fn prepared_at(&self) -> &str {
        &self.inner.prepared_at
    }

    #[getter]
    fn transcript_count(&self) -> usize {
        self.inner.transcript_count
    }

    #[getter]
    fn transcript_fastas(&self) -> Vec<String> {
        self.inner
            .transcript_fastas
            .iter()
            .map(|p| p.display().to_string())
            .collect()
    }

    #[getter]
    fn genome_fasta(&self) -> Option<String> {
        self.inner
            .genome_fasta
            .as_ref()
            .map(|p| p.display().to_string())
    }

    #[getter]
    fn cdot_json(&self) -> Option<String> {
        self.inner
            .cdot_json
            .as_ref()
            .map(|p| p.display().to_string())
    }

    #[getter]
    fn cdot_grch37_json(&self) -> Option<String> {
        self.inner
            .cdot_grch37_json
            .as_ref()
            .map(|p| p.display().to_string())
    }

    #[getter]
    fn available_prefixes(&self) -> Vec<String> {
        self.inner.available_prefixes.clone()
    }

    fn __repr__(&self) -> String {
        format!(
            "ReferenceManifest(transcripts={}, prefixes={:?})",
            self.inner.transcript_count, self.inner.available_prefixes
        )
    }
}

/// Prepare reference data for normalization
///
/// Args:
///     config: PrepareConfig with download options
///
/// Returns:
///     ReferenceManifest describing the prepared data
///
/// Raises:
///     RuntimeError: If preparation fails
#[pyfunction]
fn prepare_reference_data(config: &PyPrepareConfig) -> PyResult<PyReferenceManifest> {
    prepare_references(&config.inner)
        .map(|m| PyReferenceManifest { inner: m })
        .map_err(|e| ferro_typed("ReferenceDataError", format!("Prepare failed: {e}"), &e))
}

/// Check existing reference data
///
/// Args:
///     directory: Path to reference data directory
///
/// Returns:
///     ReferenceManifest if manifest.json exists
///
/// Raises:
///     RuntimeError: If check fails
#[pyfunction]
fn check_reference_data(directory: &str) -> PyResult<PyReferenceManifest> {
    check_references(Path::new(directory))
        .map(|m| PyReferenceManifest { inner: m })
        .map_err(|e| ferro_typed("ReferenceDataError", format!("Check failed: {e}"), &e))
}

// ============================================================================
// Convert-GFF (GFF3/GTF -> transcripts.json)
// ============================================================================

/// Coerce a `--transcripts` / `--genes` filter argument, accepted as either a
/// single comma-separated string (`"NM_1.1,NM_2.1"`, matching the CLI flag) or
/// a Python list of strings (`["NM_1.1", "NM_2.1"]`), into the trimmed
/// `Vec<String>` the library filter expects. `None` (or Python `None`) means
/// "no filter".
fn coerce_filter(obj: Option<&Bound<'_, PyAny>>) -> PyResult<Option<Vec<String>>> {
    let Some(obj) = obj else { return Ok(None) };
    if obj.is_none() {
        return Ok(None);
    }
    // Try a single string first: a Python str also extracts as `Vec<String>`
    // (iterating its characters), so the list branch must not see it.
    if let Ok(s) = obj.extract::<String>() {
        Ok(Some(s.split(',').map(|t| t.trim().to_string()).collect()))
    } else if let Ok(v) = obj.extract::<Vec<String>>() {
        Ok(Some(v.into_iter().map(|t| t.trim().to_string()).collect()))
    } else {
        Err(PyValueError::new_err(
            "transcripts/genes must be a string or a list of strings",
        ))
    }
}

/// Configuration for [`convert_gff`], mirroring the `ferro convert-gff` CLI
/// flags. Construct it, then pass it to `convert_gff`.
#[pyclass(name = "ConvertGffConfig", from_py_object)]
#[derive(Clone)]
pub struct PyConvertGffConfig {
    gff: String,
    fasta: Option<String>,
    output: Option<String>,
    build: String,
    mane_only: bool,
    transcripts: Option<Vec<String>>,
    genes: Option<Vec<String>>,
    error_mode: String,
    validate_fasta: bool,
    emit_genomic_sequences: bool,
    diagnostics_json: Option<String>,
}

#[pymethods]
impl PyConvertGffConfig {
    /// Create a convert-gff configuration.
    ///
    /// Args:
    ///     gff: Path to the input GFF3/GTF annotation file.
    ///     fasta: Optional reference FASTA, used to extract exonic sequences and
    ///         (with ``emit_genomic_sequences``) the embedded contig sequences.
    ///     output: Optional output path for the ``transcripts.json``. If ``None``
    ///         (the default), the JSON is returned in ``ConvertGffReport.transcripts_json``
    ///         instead of written to disk (mirrors the CLI's stdout default).
    ///     build: Genome build recorded in the output ("GRCh38" or "GRCh37").
    ///     mane_only: Emit only MANE Select / MANE Plus Clinical transcripts.
    ///     transcripts: Optional transcript-ID filter — a list of IDs or a single
    ///         comma-separated string.
    ///     genes: Optional gene-symbol filter — a list of symbols or a single
    ///         comma-separated string.
    ///     error_mode: "lenient" (default), "strict", or "silent".
    ///     validate_fasta: Run CDS-length / start-codon FASTA validation when a
    ///         FASTA is supplied (default True; the inverse of ``--no-validate-fasta``).
    ///     emit_genomic_sequences: Embed referenced contig sequences so the output
    ///         is genome-capable. Requires ``fasta``.
    ///     diagnostics_json: Optional path to write the sampled loader diagnostics.
    #[new]
    #[pyo3(signature = (
        gff,
        fasta=None,
        output=None,
        build="GRCh38".to_string(),
        mane_only=false,
        transcripts=None,
        genes=None,
        error_mode="lenient".to_string(),
        validate_fasta=true,
        emit_genomic_sequences=false,
        diagnostics_json=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        gff: String,
        fasta: Option<String>,
        output: Option<String>,
        build: String,
        mane_only: bool,
        transcripts: Option<Bound<'_, PyAny>>,
        genes: Option<Bound<'_, PyAny>>,
        error_mode: String,
        validate_fasta: bool,
        emit_genomic_sequences: bool,
        diagnostics_json: Option<String>,
    ) -> PyResult<Self> {
        Ok(Self {
            gff,
            fasta,
            output,
            build,
            mane_only,
            transcripts: coerce_filter(transcripts.as_ref())?,
            genes: coerce_filter(genes.as_ref())?,
            error_mode,
            validate_fasta,
            emit_genomic_sequences,
            diagnostics_json,
        })
    }
}

/// Result of a [`convert_gff`] run.
#[pyclass(name = "ConvertGffReport")]
pub struct PyConvertGffReport {
    summary: String,
    transcripts_json: Option<String>,
    output_path: Option<String>,
    transcript_count: usize,
    emitted_genomic_bytes: u64,
    warnings: Vec<String>,
}

#[pymethods]
impl PyConvertGffReport {
    /// One-line loader summary (records read, transcripts built, diagnostics).
    #[getter]
    fn summary(&self) -> &str {
        &self.summary
    }

    /// The serialized ``transcripts.json`` text, present only when the config's
    /// ``output`` was ``None`` (otherwise the JSON was written to that path and
    /// this is ``None``). Feed it to a normalizer by writing it to a file:
    /// ``Normalizer(reference_json=path)`` reads a path, not inline JSON.
    #[getter]
    fn transcripts_json(&self) -> Option<&str> {
        self.transcripts_json.as_deref()
    }

    /// The path the ``transcripts.json`` was written to, or ``None`` if it was
    /// returned in ``transcripts_json`` instead.
    #[getter]
    fn output_path(&self) -> Option<&str> {
        self.output_path.as_deref()
    }

    /// Number of transcripts emitted.
    #[getter]
    fn transcript_count(&self) -> usize {
        self.transcript_count
    }

    /// Total bytes of genomic sequence embedded under ``genomic_sequences``
    /// (0 when ``emit_genomic_sequences`` was off or nothing was placed).
    #[getter]
    fn emitted_genomic_bytes(&self) -> u64 {
        self.emitted_genomic_bytes
    }

    /// Non-fatal warnings raised during conversion (also emitted as
    /// ``UserWarning``), e.g. an ``emit_genomic_sequences`` request with nothing
    /// to place, or an unusually large embedded genome.
    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.warnings.clone()
    }
}

/// Convert a GFF3/GTF annotation into the ``transcripts.json`` format.
///
/// This is the in-process equivalent of `ferro convert-gff`; both call the same
/// library serializer, so the output is byte-identical for the same inputs and
/// flags. Use it to build a reference for `Normalizer(reference_json=...)`
/// without shelling out to the CLI.
///
/// Args:
///     config: A ConvertGffConfig describing the inputs and options.
///
/// Returns:
///     ConvertGffReport with the loader summary, the written path (or the JSON
///     text when ``output`` is ``None``), and any warnings.
///
/// Raises:
///     ValueError: If ``error_mode`` is not recognized, or
///         ``emit_genomic_sequences`` is set without a ``fasta``.
///     ReferenceDataError: If the annotation or FASTA cannot be read/parsed, or
///         (in strict mode) an error diagnostic is recorded.
#[pyfunction]
fn convert_gff(py: Python<'_>, config: &PyConvertGffConfig) -> PyResult<PyConvertGffReport> {
    use crate::reference::annotation::{
        convert::LARGE_GENOMIC_SEQUENCES_WARN_BYTES, convert_gff as lib_convert_gff,
        ConvertGffConfig,
    };

    // Map the string error mode to the library's strict/silent flags.
    let (strict, silent) = match config.error_mode.to_ascii_lowercase().as_str() {
        "lenient" => (false, false),
        "strict" => (true, false),
        "silent" => (false, true),
        other => {
            return Err(PyValueError::new_err(format!(
                "invalid error_mode {other:?}; expected 'lenient', 'strict', or 'silent'"
            )));
        }
    };

    // Fail fast with a clear Python error rather than deep in the library.
    if config.emit_genomic_sequences && config.fasta.is_none() {
        return Err(PyValueError::new_err(
            "emit_genomic_sequences=True requires a fasta to read the contig sequences",
        ));
    }

    let lib_config = ConvertGffConfig {
        genome_build: crate::cli::parse_genome_build(&config.build),
        mane_only: config.mane_only,
        transcripts: config.transcripts.clone(),
        genes: config.genes.clone(),
        strict,
        silent,
        no_validate_fasta: !config.validate_fasta,
        emit_genomic_sequences: config.emit_genomic_sequences,
    };

    let fasta_path = config.fasta.as_deref().map(Path::new);
    let outcome = lib_convert_gff(Path::new(&config.gff), fasta_path, &lib_config)
        .map_err(|e| ferro_typed("ReferenceDataError", format!("convert-gff failed: {e}"), &e))?;

    // Serialize exactly as the CLI does: pretty JSON. The CLI appends a trailing
    // newline via `writeln!`, so a written file matches byte-for-byte.
    let json_text = serde_json::to_string_pretty(&outcome.json)
        .map_err(|e| PyRuntimeError::new_err(format!("serialize transcripts.json: {e}")))?;

    let output_path = match config.output.as_deref() {
        Some(path) => {
            std::fs::write(path, format!("{json_text}\n"))
                .map_err(|e| PyRuntimeError::new_err(format!("write {path}: {e}")))?;
            Some(path.to_string())
        }
        None => None,
    };

    // Write diagnostics JSON if requested, matching the CLI (no trailing newline).
    if let Some(path) = config.diagnostics_json.as_deref() {
        let diagnostics = serde_json::to_string_pretty(&outcome.report.sample_diagnostics)
            .map_err(|e| PyRuntimeError::new_err(format!("serialize diagnostics: {e}")))?;
        std::fs::write(path, diagnostics)
            .map_err(|e| PyRuntimeError::new_err(format!("write {path}: {e}")))?;
    }

    // Collect the same conditions the CLI reports on stderr, and surface them as
    // Python UserWarnings (idiomatic for a binding) as well as in the report.
    let mut warnings: Vec<String> = Vec::new();
    if outcome.emit_requested_no_placement {
        warnings.push(
            "emit_genomic_sequences was set but no emitted transcript has a genomic placement; \
             genomic_sequences not written (reference stays transcript-only)"
                .to_string(),
        );
    }
    if outcome.emitted_genomic_bytes > LARGE_GENOMIC_SEQUENCES_WARN_BYTES {
        warnings.push(format!(
            "emit_genomic_sequences embedded {:.1} MB of genomic sequence; the transcripts.json \
             will be large to store and slow to parse. For a genome-scale reference prefer \
             `prepare_reference_data(...)` + `Normalizer.from_manifest(...)`.",
            outcome.emitted_genomic_bytes as f64 / 1_000_000.0
        ));
    }
    for message in &warnings {
        let message = std::ffi::CString::new(message.as_str())
            .map_err(|e| PyRuntimeError::new_err(format!("invalid warning message: {e}")))?;
        PyErr::warn(py, &py.get_type::<PyUserWarning>(), &message, 1)?;
    }

    // Return the JSON in-memory only when it was not written to a file, matching
    // the CLI's stdout-by-default behavior and keeping large payloads off-heap
    // when the caller asked for a file.
    let transcripts_json = if output_path.is_none() {
        Some(json_text)
    } else {
        None
    };
    let transcript_count = outcome
        .json
        .get("transcripts")
        .and_then(|t| t.as_array())
        .map(|a| a.len())
        .unwrap_or(0);

    Ok(PyConvertGffReport {
        summary: outcome.report.summary_line(),
        transcripts_json,
        output_path,
        transcript_count,
        emitted_genomic_bytes: outcome.emitted_genomic_bytes,
        warnings,
    })
}

// ============================================================================
// Build-Transcript (single FASTA construct -> transcripts.json)
// ============================================================================

/// Configuration for [`build_transcript`], mirroring the `ferro build-transcript`
/// CLI flags. Construct it, then pass it to `build_transcript`.
#[pyclass(name = "BuildTranscriptConfig", from_py_object)]
#[derive(Clone)]
pub struct PyBuildTranscriptConfig {
    fasta: String,
    cds_start: u64,
    cds_end: u64,
    output: Option<String>,
    id: Option<String>,
    strand: String,
    contig: Option<String>,
    gene: Option<String>,
    genome_build: String,
    emit_genomic_sequences: bool,
}

#[pymethods]
impl PyBuildTranscriptConfig {
    /// Create a build-transcript configuration.
    ///
    /// Args:
    ///     fasta: Path to the FASTA (indexed or plain; the index is built on the
    ///         fly if absent).
    ///     cds_start: CDS start position (1-based inclusive, transcript coordinates).
    ///     cds_end: CDS end position (1-based inclusive, transcript coordinates).
    ///     output: Optional output path for the ``transcripts.json``. If ``None``
    ///         (the default), the JSON is returned in
    ///         ``BuildTranscriptReport.transcripts_json`` instead of written to disk.
    ///     id: Transcript ID; defaults to the FASTA contig name.
    ///     strand: "+" (default) or "-". Minus-strand sequences are reverse-
    ///         complemented, so the CDS positions are relative to that sequence.
    ///     contig: Contig to use when the FASTA has multiple contigs.
    ///     gene: Optional gene symbol to embed in the transcript record.
    ///     genome_build: Genome build name embedded verbatim (default "GRCh38").
    ///     emit_genomic_sequences: Embed the contig's forward bytes so the output
    ///         is genome-capable.
    #[new]
    #[pyo3(signature = (
        fasta,
        cds_start,
        cds_end,
        output=None,
        id=None,
        strand="+".to_string(),
        contig=None,
        gene=None,
        genome_build="GRCh38".to_string(),
        emit_genomic_sequences=false
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        fasta: String,
        cds_start: u64,
        cds_end: u64,
        output: Option<String>,
        id: Option<String>,
        strand: String,
        contig: Option<String>,
        gene: Option<String>,
        genome_build: String,
        emit_genomic_sequences: bool,
    ) -> Self {
        Self {
            fasta,
            cds_start,
            cds_end,
            output,
            id,
            strand,
            contig,
            gene,
            genome_build,
            emit_genomic_sequences,
        }
    }
}

/// Result of a [`build_transcript`] run.
#[pyclass(name = "BuildTranscriptReport")]
pub struct PyBuildTranscriptReport {
    transcript_id: String,
    transcripts_json: Option<String>,
    output_path: Option<String>,
    emitted_genomic_bytes: u64,
    warnings: Vec<String>,
}

#[pymethods]
impl PyBuildTranscriptReport {
    /// The transcript ID that was emitted (the configured id or the contig name).
    #[getter]
    fn transcript_id(&self) -> &str {
        &self.transcript_id
    }

    /// The serialized ``transcripts.json`` text, present only when the config's
    /// ``output`` was ``None`` (otherwise the JSON was written to that path and
    /// this is ``None``). Feed it to a normalizer by writing it to a file:
    /// ``Normalizer(reference_json=path)`` reads a path, not inline JSON.
    #[getter]
    fn transcripts_json(&self) -> Option<&str> {
        self.transcripts_json.as_deref()
    }

    /// The path the ``transcripts.json`` was written to, or ``None`` if it was
    /// returned in ``transcripts_json`` instead.
    #[getter]
    fn output_path(&self) -> Option<&str> {
        self.output_path.as_deref()
    }

    /// Total bytes of genomic sequence embedded under ``genomic_sequences``
    /// (0 when ``emit_genomic_sequences`` was off).
    #[getter]
    fn emitted_genomic_bytes(&self) -> u64 {
        self.emitted_genomic_bytes
    }

    /// Non-fatal warnings raised during the build (also emitted as ``UserWarning``),
    /// e.g. an unusually large embedded genome.
    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.warnings.clone()
    }
}

/// Build a single-construct ``transcripts.json`` from a FASTA + CDS bounds.
///
/// In-process equivalent of `ferro build-transcript`; both call the same library
/// builder, so the output is byte-identical for the same inputs and flags. Use
/// it to wrap a synthetic construct's FASTA as a reference for
/// `Normalizer(reference_json=...)` without shelling out to the CLI.
///
/// Args:
///     config: A BuildTranscriptConfig describing the inputs and options.
///
/// Returns:
///     BuildTranscriptReport with the transcript id, the written path (or the
///     JSON text when ``output`` is ``None``), and any warnings.
///
/// Raises:
///     ValueError: If ``strand`` is not "+"/"-", or the CDS bounds are invalid.
///     ReferenceDataError: If the FASTA cannot be read or the contig cannot be
///         resolved.
#[pyfunction]
fn build_transcript(
    py: Python<'_>,
    config: &PyBuildTranscriptConfig,
) -> PyResult<PyBuildTranscriptReport> {
    use crate::reference::annotation::{
        build_transcript as lib_build_transcript, convert::LARGE_GENOMIC_SEQUENCES_WARN_BYTES,
        BuildTranscriptConfig,
    };

    // Fail fast with a clear Python error rather than deep in the library.
    if config.strand != "+" && config.strand != "-" {
        return Err(PyValueError::new_err(format!(
            "invalid strand {:?}; expected '+' or '-'",
            config.strand
        )));
    }

    let lib_config = BuildTranscriptConfig {
        cds_start: config.cds_start,
        cds_end: config.cds_end,
        id: config.id.clone(),
        strand: config.strand.clone(),
        contig: config.contig.clone(),
        gene: config.gene.clone(),
        genome_build: config.genome_build.clone(),
        emit_genomic_sequences: config.emit_genomic_sequences,
    };

    let outcome = lib_build_transcript(Path::new(&config.fasta), &lib_config).map_err(|e| {
        // Invalid CDS bounds are a caller error (ValueError); everything else is a
        // reference-data failure.
        match &e {
            crate::error::FerroError::InvalidCoordinates { msg } => {
                PyValueError::new_err(msg.clone())
            }
            _ => ferro_typed(
                "ReferenceDataError",
                format!("build-transcript failed: {e}"),
                &e,
            ),
        }
    })?;

    // Serialize exactly as the CLI does: pretty JSON with NO trailing newline
    // (the CLI writes via `std::fs::write`), so a written file matches byte-for-byte.
    let json_text = serde_json::to_string_pretty(&outcome.json)
        .map_err(|e| PyRuntimeError::new_err(format!("serialize transcripts.json: {e}")))?;

    let output_path = match config.output.as_deref() {
        Some(path) => {
            std::fs::write(path, &json_text)
                .map_err(|e| PyRuntimeError::new_err(format!("write {path}: {e}")))?;
            Some(path.to_string())
        }
        None => None,
    };

    let mut warnings: Vec<String> = Vec::new();
    if outcome.emitted_genomic_bytes > LARGE_GENOMIC_SEQUENCES_WARN_BYTES {
        warnings.push(format!(
            "emit_genomic_sequences embedded {:.1} MB of genomic sequence; the transcripts.json \
             will be large to store and slow to parse. For a genome-scale reference prefer \
             `prepare_reference_data(...)` + `Normalizer.from_manifest(...)`.",
            outcome.emitted_genomic_bytes as f64 / 1_000_000.0
        ));
    }
    for message in &warnings {
        let message = std::ffi::CString::new(message.as_str())
            .map_err(|e| PyRuntimeError::new_err(format!("invalid warning message: {e}")))?;
        PyErr::warn(py, &py.get_type::<PyUserWarning>(), &message, 1)?;
    }

    let transcripts_json = if output_path.is_none() {
        Some(json_text)
    } else {
        None
    };

    Ok(PyBuildTranscriptReport {
        transcript_id: outcome.transcript_id,
        transcripts_json,
        output_path,
        emitted_genomic_bytes: outcome.emitted_genomic_bytes,
        warnings,
    })
}

// ============================================================================
// Reference Module
// ============================================================================

/// Genome build (GRCh37 or GRCh38)
#[pyclass(name = "GenomeBuild", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyGenomeBuild {
    GRCh37 = 0,
    GRCh38 = 1,
    Unknown = 2,
}

impl From<GenomeBuild> for PyGenomeBuild {
    fn from(b: GenomeBuild) -> Self {
        match b {
            GenomeBuild::GRCh37 => PyGenomeBuild::GRCh37,
            GenomeBuild::GRCh38 => PyGenomeBuild::GRCh38,
            GenomeBuild::Unknown => PyGenomeBuild::Unknown,
        }
    }
}

native_enum_pymethods! {
    PyGenomeBuild as "GenomeBuild",
    values {
        0 => GRCh37,
        1 => GRCh38,
        2 => Unknown,
    },
    methods {
        fn __str__(&self) -> &'static str {
            match self {
                PyGenomeBuild::GRCh37 => "GRCh37",
                PyGenomeBuild::GRCh38 => "GRCh38",
                PyGenomeBuild::Unknown => "Unknown",
            }
        }
    }
}

/// Strand direction
#[pyclass(name = "Strand", eq, eq_int, ord, frozen, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum PyStrand {
    Plus = 0,
    Minus = 1,
    Unknown = 2,
}

impl From<Strand> for PyStrand {
    fn from(s: Strand) -> Self {
        match s {
            Strand::Plus => PyStrand::Plus,
            Strand::Minus => PyStrand::Minus,
            Strand::Unknown => PyStrand::Unknown,
        }
    }
}

native_enum_pymethods! {
    PyStrand as "Strand",
    values {
        0 => Plus,
        1 => Minus,
        2 => Unknown,
    },
    methods {
        fn __str__(&self) -> &'static str {
            match self {
                PyStrand::Plus => "+",
                PyStrand::Minus => "-",
                PyStrand::Unknown => ".",
            }
        }
    }
}

// ============================================================================
// Coordinate Mapper Module
// ============================================================================

/// Coordinate mapper for converting between HGVS coordinate systems
///
/// This class provides methods for converting between genomic (g.), coding (c.),
/// transcript (n.), and protein (p.) coordinate systems.
#[pyclass(name = "CoordinateMapper")]
pub struct PyCoordinateMapper {
    provider: PyProvider,
    /// How the backing reference was built (#1012).
    kind: ProviderKind,
}

#[pymethods]
impl PyCoordinateMapper {
    /// Create a new coordinate mapper
    ///
    /// Args:
    ///     reference_json: Optional path to a transcripts.json file for reference data.
    ///         If not provided, uses built-in test data.
    #[new]
    #[pyo3(signature = (reference_json=None))]
    fn new(py: Python<'_>, reference_json: Option<&str>) -> PyResult<Self> {
        let (provider, kind) = match reference_json {
            Some(path) => (
                PyProvider::from_json(Path::new(path))?,
                ProviderKind::TranscriptsJson,
            ),
            None => (PyProvider::test_data(), ProviderKind::TestData),
        };

        let mapper = Self { provider, kind };
        mapper.warn_if_reduced_capability(py)?;
        Ok(mapper)
    }

    /// Create a coordinate mapper from a reference manifest.
    ///
    /// Args:
    ///     manifest_path: Path to a manifest.json file produced by `ferro prepare`.
    ///
    /// Returns:
    ///     A CoordinateMapper backed by a MultiFastaProvider.
    #[staticmethod]
    fn from_manifest(py: Python<'_>, manifest_path: &str) -> PyResult<Self> {
        let provider = PyProvider::from_manifest(Path::new(manifest_path))?;
        let mapper = Self {
            provider,
            kind: ProviderKind::Manifest,
        };
        mapper.warn_if_reduced_capability(py)?;
        Ok(mapper)
    }

    /// Return `True` if the backing reference provides genomic sequence data.
    ///
    /// A mapper without genomic data (built-in test data or a transcript-only
    /// `reference_json`) cannot resolve genomic coordinates; use
    /// `CoordinateMapper.from_manifest(...)` for full capability.
    fn has_genomic_data(&self) -> bool {
        self.provider.has_genomic_data()
    }

    /// Return `True` if the backing reference provides protein sequence data.
    fn has_protein_data(&self) -> bool {
        self.provider.has_protein_data()
    }

    /// Summarize the reference backend's capabilities as a dict.
    ///
    /// Keys:
    ///     provider_kind: One of "test_data", "json", or "manifest".
    ///     has_genomic_data: Whether genomic sequences are available.
    ///     has_protein_data: Whether protein sequences are available.
    fn reference_summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("provider_kind", self.kind.as_str())?;
        dict.set_item("has_genomic_data", self.provider.has_genomic_data())?;
        dict.set_item("has_protein_data", self.provider.has_protein_data())?;
        Ok(dict)
    }

    /// Convert a CDS position to genomic position
    ///
    /// Args:
    ///     transcript_id: Transcript accession (e.g., "NM_000088.3")
    ///     cds_position: CDS position in the transcript's c. numbering, 1-based
    ///         (e.g., 100 for c.100). Negative values are 5' UTR positions
    ///         (-1 for c.-1); 0 is not a position on this axis and is refused.
    ///     offset: Optional intronic offset in bases from the nearest exon
    ///         boundary (e.g., 5 for c.100+5). Must be a measured distance:
    ///         the unknown-offset sentinels that `c.100+?` / `c.100-?` parse to
    ///         (2**63 - 1 and -2**63) denote no distance and are refused.
    ///
    /// Returns:
    ///     Tuple of (chromosome, genomic_position), where genomic_position is
    ///     a 1-based coordinate on that chromosome; or None if the position is
    ///     intronic without offset support.
    ///
    /// Raises:
    ///     ParseError: If cds_position is 0 (E1003; HGVS has no c.0).
    ///     ProjectionError: If offset is an unknown-offset sentinel (E4003), or
    ///         the conversion fails.
    ///     ReferenceDataError: If the transcript is not found.
    #[pyo3(signature = (transcript_id, cds_position, offset=None))]
    fn c_to_g(
        &self,
        transcript_id: &str,
        cds_position: i64,
        offset: Option<i64>,
    ) -> PyResult<Option<(String, u64)>> {
        reject_zero_base('c', cds_position, false).map_err(BoundaryRejection::into_pyerr)?;
        reject_sentinel_offset('c', cds_position, false, offset)
            .map_err(BoundaryRejection::into_pyerr)?;

        let transcript = self.provider.get_transcript(transcript_id).map_err(|e| {
            ferro_typed(
                "ReferenceDataError",
                format!("Transcript not found: {transcript_id}: {e}"),
                &e,
            )
        })?;

        let mapper = CoordinateMapper::new(&transcript);

        // Treat offset=0 as no offset (semantically equivalent)
        let effective_offset = offset.filter(|&o| o != 0);

        let cds_pos = CdsPos {
            base: cds_position,
            offset: effective_offset,
            utr3: false,
            special: None,
        };

        if effective_offset.is_some() {
            // Use intronic-aware conversion
            match mapper.cds_to_genomic_with_intron(&cds_pos) {
                Ok(genomic_pos) => {
                    let chrom = mapper
                        .chromosome()
                        .ok_or_else(|| {
                            ferro_exception(
                                "ProjectionError",
                                "Transcript has no chromosome".to_string(),
                                None,
                                &[],
                            )
                        })?
                        .to_string();
                    Ok(Some((chrom, genomic_pos)))
                }
                Err(e) => Err(ferro_typed(
                    "ProjectionError",
                    format!("Conversion error: {e}"),
                    &e,
                )),
            }
        } else {
            // Use standard conversion
            match mapper.cds_to_genomic(&cds_pos) {
                Ok(Some(genomic_pos)) => {
                    let chrom = mapper
                        .chromosome()
                        .ok_or_else(|| {
                            ferro_exception(
                                "ProjectionError",
                                "Transcript has no chromosome".to_string(),
                                None,
                                &[],
                            )
                        })?
                        .to_string();
                    Ok(Some((chrom, genomic_pos)))
                }
                Ok(None) => Ok(None),
                Err(e) => Err(ferro_typed(
                    "ProjectionError",
                    format!("Conversion error: {e}"),
                    &e,
                )),
            }
        }
    }

    /// Convert a genomic position to CDS position
    ///
    /// Args:
    ///     transcript_id: Transcript accession (e.g., "NM_000088.3")
    ///     genomic_position: Genomic position on the transcript's chromosome,
    ///         1-based.
    ///
    /// Returns:
    ///     Tuple of (cds_position, offset, is_utr3), where cds_position is
    ///     1-based in the transcript's c. numbering (negative in the 5' UTR,
    ///     and counted from the CDS end when is_utr3 is True, i.e. c.*N). For
    ///     exonic positions, offset will be None. For intronic positions,
    ///     offset is the signed distance in bases from the nearest exon
    ///     boundary.
    ///
    /// Raises:
    ///     ProjectionError: If the position is outside transcript bounds or the
    ///         conversion fails.
    ///     ReferenceDataError: If the transcript is not found.
    fn g_to_c(
        &self,
        transcript_id: &str,
        genomic_position: u64,
    ) -> PyResult<(i64, Option<i64>, bool)> {
        let transcript = self.provider.get_transcript(transcript_id).map_err(|e| {
            ferro_typed(
                "ReferenceDataError",
                format!("Transcript not found: {transcript_id}: {e}"),
                &e,
            )
        })?;

        let mapper = CoordinateMapper::new(&transcript);

        match mapper.genomic_to_cds(genomic_position) {
            Ok(Some(cds_pos)) => Ok((cds_pos.base, cds_pos.offset, cds_pos.utr3)),
            Ok(None) => {
                // Position is intronic, try with intronic support
                mapper
                    .genomic_to_cds_intronic(genomic_position)
                    .map(|cds_pos| (cds_pos.base, cds_pos.offset, cds_pos.utr3))
                    .map_err(|e| {
                        ferro_typed(
                            "ProjectionError",
                            format!(
                                "Position {genomic_position} is outside transcript bounds or in \
                                 an unsupported region: {e}"
                            ),
                            &e,
                        )
                    })
            }
            Err(e) => Err(ferro_typed(
                "ProjectionError",
                format!("Conversion error: {e}"),
                &e,
            )),
        }
    }

    /// Convert a CDS position to protein position
    ///
    /// Args:
    ///     transcript_id: Transcript accession (e.g., "NM_000088.3")
    ///     cds_position: CDS position in the transcript's c. numbering, 1-based
    ///         (e.g., 100 for c.100). Negative values are 5' UTR positions and
    ///         have no protein position; 0 is not a position on this axis and
    ///         is refused.
    ///
    /// Returns:
    ///     Protein position in the encoded protein's p. numbering, 1-based
    ///     (the codon number).
    ///
    /// Raises:
    ///     ParseError: If cds_position is 0 (E1003; HGVS has no c.0).
    ///     ProjectionError: If the position is in a UTR or intronic.
    ///     ReferenceDataError: If the transcript is not found.
    fn c_to_p(&self, transcript_id: &str, cds_position: i64) -> PyResult<u64> {
        reject_zero_base('c', cds_position, false).map_err(BoundaryRejection::into_pyerr)?;

        let transcript = self.provider.get_transcript(transcript_id).map_err(|e| {
            ferro_typed(
                "ReferenceDataError",
                format!("Transcript not found: {transcript_id}: {e}"),
                &e,
            )
        })?;

        let mapper = CoordinateMapper::new(&transcript);

        let cds_pos = CdsPos::new(cds_position);

        mapper
            .cds_to_protein(&cds_pos)
            .map(|prot_pos| prot_pos.number)
            .map_err(|e| ferro_typed("ProjectionError", format!("Conversion error: {e}"), &e))
    }

    /// Convert a CDS position to transcript position
    ///
    /// Args:
    ///     transcript_id: Transcript accession (e.g., "NM_000088.3")
    ///     cds_position: CDS position in the transcript's c. numbering, 1-based
    ///         (e.g., 100 for c.100). Negative values are 5' UTR positions; when
    ///         utr3 is True the value counts from the CDS end (c.*N). 0 is not a
    ///         position on this axis and is refused.
    ///     offset: Optional intronic offset in bases from the nearest exon
    ///         boundary. Must be a measured distance: the unknown-offset
    ///         sentinels that `c.100+?` / `c.100-?` parse to (2**63 - 1 and
    ///         -2**63) denote no distance and are refused.
    ///     utr3: Whether this is a 3' UTR position (c.*N notation)
    ///
    /// Returns:
    ///     Tuple of (transcript_position, offset), where transcript_position is
    ///     1-based in the transcript's n. numbering and offset is the same
    ///     signed intronic distance in bases, or None for an exonic position.
    ///
    /// Raises:
    ///     ParseError: If cds_position is 0 (E1003; HGVS has no c.0).
    ///     ProjectionError: If offset is an unknown-offset sentinel (E4003), or
    ///         the conversion fails.
    ///     ReferenceDataError: If the transcript is not found.
    #[pyo3(signature = (transcript_id, cds_position, offset=None, utr3=false))]
    fn c_to_n(
        &self,
        transcript_id: &str,
        cds_position: i64,
        offset: Option<i64>,
        utr3: bool,
    ) -> PyResult<(i64, Option<i64>)> {
        reject_zero_base('c', cds_position, utr3).map_err(BoundaryRejection::into_pyerr)?;
        reject_sentinel_offset('c', cds_position, utr3, offset)
            .map_err(BoundaryRejection::into_pyerr)?;

        let transcript = self.provider.get_transcript(transcript_id).map_err(|e| {
            ferro_typed(
                "ReferenceDataError",
                format!("Transcript not found: {transcript_id}: {e}"),
                &e,
            )
        })?;

        let mapper = CoordinateMapper::new(&transcript);

        let cds_pos = CdsPos {
            base: cds_position,
            offset,
            utr3,
            special: None,
        };

        let tx_pos = mapper
            .cds_to_tx(&cds_pos)
            .map_err(|e| ferro_typed("ProjectionError", format!("Conversion error: {e}"), &e))?;

        // `cds_to_tx` copies the offset through without arithmetic, so a
        // sentinel that got past the entry check would leave here as a plain
        // integer. Refusing on the way out too costs nothing and keeps the
        // guarantee a property of the return value.
        reject_sentinel_result('n', tx_pos.base, tx_pos.offset)
            .map_err(BoundaryRejection::into_pyerr)?;

        Ok((tx_pos.base, tx_pos.offset))
    }

    /// Convert a transcript position to CDS position
    ///
    /// Args:
    ///     transcript_id: Transcript accession (e.g., "NM_000088.3")
    ///     tx_position: Transcript position in the transcript's n. numbering,
    ///         1-based. 0 is not a position on this axis and is refused.
    ///     offset: Optional intronic offset in bases from the nearest exon
    ///         boundary. Must be a measured distance: the unknown-offset
    ///         sentinels that `n.100+?` / `n.100-?` parse to (2**63 - 1 and
    ///         -2**63) denote no distance and are refused.
    ///     downstream: Whether this is a downstream position (n.*100 notation for
    ///         positions past the end of the transcript). Defaults to False.
    ///         Currently refused when True — the conversion does not honour it.
    ///         It names a nucleotide beyond the transcript's last base, which
    ///         the n. axis cannot number and which has no CDS position (HGVS
    ///         background/numbering.md:52, :54). It previously returned a
    ///         position derived from `tx_position` alone, i.e. a different
    ///         nucleotide, with no error.
    ///
    /// Returns:
    ///     Tuple of (cds_position, offset, is_utr3), where cds_position is
    ///     1-based in the transcript's c. numbering (negative in the 5' UTR,
    ///     and counted from the CDS end when is_utr3 is True, i.e. c.*N) and
    ///     offset is the same signed intronic distance in bases, or None for an
    ///     exonic position.
    ///
    /// Raises:
    ///     ParseError: If tx_position is 0 (E1003; HGVS has no n.0).
    ///     ProjectionError: If offset is an unknown-offset sentinel, if
    ///         downstream is True (both E4003), if the transcript resolves but
    ///         has no CDS (E5001), or the conversion otherwise fails.
    ///     ReferenceDataError: If the transcript is not found (E2001).
    #[pyo3(signature = (transcript_id, tx_position, offset=None, downstream=false))]
    fn n_to_c(
        &self,
        transcript_id: &str,
        tx_position: i64,
        offset: Option<i64>,
        downstream: bool,
    ) -> PyResult<(i64, Option<i64>, bool)> {
        reject_zero_base('n', tx_position, false).map_err(BoundaryRejection::into_pyerr)?;
        reject_sentinel_offset('n', tx_position, false, offset)
            .map_err(BoundaryRejection::into_pyerr)?;
        reject_unhonoured_downstream(downstream).map_err(BoundaryRejection::into_pyerr)?;

        let transcript = self.provider.get_transcript(transcript_id).map_err(|e| {
            ferro_typed(
                "ReferenceDataError",
                format!("Transcript not found: {transcript_id}: {e}"),
                &e,
            )
        })?;

        let mapper = CoordinateMapper::new(&transcript);

        let tx_pos = TxPos {
            base: tx_position,
            offset,
            downstream,
        };

        mapper
            .tx_to_cds(&tx_pos)
            .map(|cds_pos| (cds_pos.base, cds_pos.offset, cds_pos.utr3))
            .map_err(|e| ferro_typed("ProjectionError", format!("Conversion error: {e}"), &e))
    }

    /// Get the strand of a transcript
    ///
    /// Args:
    ///     transcript_id: Transcript accession
    ///
    /// Returns:
    ///     Strand (Plus or Minus)
    fn get_strand(&self, transcript_id: &str) -> PyResult<PyStrand> {
        let transcript = self.provider.get_transcript(transcript_id).map_err(|e| {
            ferro_typed(
                "ReferenceDataError",
                format!("Transcript not found: {transcript_id}: {e}"),
                &e,
            )
        })?;

        Ok(transcript.strand.into())
    }

    /// Get the chromosome of a transcript
    ///
    /// Args:
    ///     transcript_id: Transcript accession
    ///
    /// Returns:
    ///     Chromosome name or None if not set
    fn get_chromosome(&self, transcript_id: &str) -> PyResult<Option<String>> {
        let transcript = self.provider.get_transcript(transcript_id).map_err(|e| {
            ferro_typed(
                "ReferenceDataError",
                format!("Transcript not found: {transcript_id}: {e}"),
                &e,
            )
        })?;

        Ok(transcript.chromosome.clone())
    }

    /// Check if a transcript exists in the reference
    fn has_transcript(&self, transcript_id: &str) -> bool {
        self.provider.get_transcript(transcript_id).is_ok()
    }
}

impl PyCoordinateMapper {
    /// Emit the one-time reduced-capability warning when the backing provider
    /// has no genomic data (#1012), pointing callers at `from_manifest(...)`.
    fn warn_if_reduced_capability(&self, py: Python<'_>) -> PyResult<()> {
        emit_reduced_capability_warning(
            py,
            self.provider.has_genomic_data(),
            self.kind,
            "CoordinateMapper",
            "CoordinateMapper.from_manifest(...)",
        )
    }
}

// ============================================================================
// Enhanced PyHgvsVariant
// ============================================================================

/// ferro-hgvs Python module
#[pymodule]
fn ferro_hgvs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    // Core functions
    m.add_function(wrap_pyfunction!(parse, m)?)?;
    m.add_function(wrap_pyfunction!(normalize, m)?)?;
    m.add_function(wrap_pyfunction!(normalize_with_warnings, m)?)?;
    m.add_function(wrap_pyfunction!(from_sequences, m)?)?;
    m.add_function(wrap_pyfunction!(from_sequences_detailed, m)?)?;

    // SPDI functions
    m.add_function(wrap_pyfunction!(parse_spdi, m)?)?;
    m.add_function(wrap_pyfunction!(hgvs_to_spdi, m)?)?;
    m.add_function(wrap_pyfunction!(spdi_to_hgvs_variant, m)?)?;

    // Coordinate functions
    m.add_function(wrap_pyfunction!(hgvs_pos_to_index, m)?)?;
    m.add_function(wrap_pyfunction!(index_to_hgvs_pos, m)?)?;

    // MAVE functions
    m.add_function(wrap_pyfunction!(parse_mave_hgvs_variant, m)?)?;
    m.add_function(wrap_pyfunction!(is_mave_short_form_variant, m)?)?;

    // Error handling functions
    m.add_function(wrap_pyfunction!(parse_lenient, m)?)?;

    // rsID functions
    m.add_function(wrap_pyfunction!(parse_rsid_value, m)?)?;
    m.add_function(wrap_pyfunction!(format_rsid_value, m)?)?;

    // VCF functions
    m.add_function(wrap_pyfunction!(vcf_to_genomic_hgvs, m)?)?;

    // Prepare functions
    m.add_function(wrap_pyfunction!(prepare_reference_data, m)?)?;
    m.add_function(wrap_pyfunction!(check_reference_data, m)?)?;

    // Convert-GFF function
    m.add_function(wrap_pyfunction!(convert_gff, m)?)?;

    // Build-Transcript function
    m.add_function(wrap_pyfunction!(build_transcript, m)?)?;

    // Core classes
    m.add_class::<PyHgvsVariant>()?;
    m.add_class::<PyCoordinateAxis>()?;
    m.add_class::<PyNormalizer>()?;

    // SPDI classes
    m.add_class::<PySpdiVariant>()?;

    // Coordinate classes
    m.add_class::<PyZeroBasedPos>()?;
    m.add_class::<PyOneBasedPos>()?;

    // Equivalence classes
    m.add_class::<PyEquivalenceLevel>()?;
    m.add_class::<PyEquivalenceResult>()?;
    m.add_class::<PyEquivalenceChecker>()?;

    // Effect prediction classes
    m.add_class::<PyConsequence>()?;
    m.add_class::<PyImpact>()?;
    m.add_class::<PyProteinEffect>()?;
    m.add_class::<PyEffectPredictor>()?;

    // MAVE classes
    m.add_class::<PyMaveContext>()?;

    // Batch processing classes
    m.add_class::<PyBatchProgress>()?;
    m.add_class::<PyBatchResult>()?;
    m.add_class::<PyAppliedVariant>()?;
    m.add_class::<PySequencePair>()?;
    m.add_class::<PyDerivedDescription>()?;
    m.add_class::<PyBatchProcessor>()?;
    m.add_class::<PyBatchStream>()?;
    m.add_class::<PyBatchItem>()?;

    // Error handling classes
    m.add_class::<PyErrorMode>()?;
    m.add_class::<PyErrorType>()?;
    m.add_class::<PyErrorOverride>()?;
    m.add_class::<PyCorrectionWarning>()?;
    m.add_class::<PyErrorConfig>()?;
    m.add_class::<PyParseResultWithWarnings>()?;
    m.add_class::<PyNormalizationWarning>()?;
    m.add_class::<PyNormalizeResultWithWarnings>()?;

    // Backtranslation classes
    m.add_class::<PyCodonChange>()?;
    m.add_class::<PyCodonTable>()?;
    m.add_class::<PyBacktranslator>()?;

    // rsID classes
    m.add_class::<PyRsIdResult>()?;
    m.add_class::<PyInMemoryRsIdLookup>()?;

    // VCF classes
    m.add_class::<PyVcfRecord>()?;

    // Prepare classes
    m.add_class::<PyPrepareConfig>()?;
    m.add_class::<PyReferenceManifest>()?;

    // Convert-GFF classes
    m.add_class::<PyConvertGffConfig>()?;
    m.add_class::<PyConvertGffReport>()?;

    // Build-Transcript classes
    m.add_class::<PyBuildTranscriptConfig>()?;
    m.add_class::<PyBuildTranscriptReport>()?;

    // Reference classes
    m.add_class::<PyGenomeBuild>()?;
    m.add_class::<PyStrand>()?;

    // Coordinate mapping classes
    m.add_class::<PyCoordinateMapper>()?;

    // Variant projection classes
    m.add_class::<PyVariantProjector>()?;
    m.add_class::<PyVariantProjection>()?;
    m.add_class::<PyMutalyzerWarning>()?;
    m.add_class::<PyMutalyzerResult>()?;

    // The typed exception hierarchy (FerroError + ParseError / NormalizationError
    // / ReferenceDataError / ProjectionError) is defined in
    // `python/ferro_hgvs/__init__.py`; the Rust raise helpers look those classes
    // up on the module at raise time. Nothing to register here.

    // Add version
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_provider_forwards_exact_genomic_reads() {
        let mut json = JsonProvider::new();
        json.add_genomic_sequence("NC_000001.10", "CCGA");
        let dir = tempfile::tempdir().unwrap();
        let header = ">NC_000001.10\n";
        std::fs::write(dir.path().join("genome.fa"), format!("{header}CCGA\n")).unwrap();
        std::fs::write(
            dir.path().join("genome.fa.fai"),
            format!("NC_000001.10\t4\t{}\t4\t5\n", header.len()),
        )
        .unwrap();
        let providers = [
            PyProvider::Mock(Arc::new(json)),
            PyProvider::MultiFasta(Arc::new(
                MultiFastaProvider::from_directory(dir.path()).unwrap(),
            )),
        ];
        for provider in providers {
            assert_eq!(
                provider
                    .get_genomic_sequence_exact("NC_000001.10", 1, 3)
                    .unwrap(),
                "CG"
            );
            assert!(matches!(
                provider.get_genomic_sequence_exact("NC_000001.11", 0, 1),
                Err(crate::error::FerroError::GenomicReferenceNotAvailable { .. })
            ));
        }
    }

    /// The numeric coordinate entry points' boundary validators.
    ///
    /// These are asserted here rather than only through `tests/python/` because
    /// they are pure — they never touch the interpreter — so they can be
    /// exercised by `cargo test --features python --lib` with no Python
    /// runtime. The end-to-end half, which proves the guards are actually wired
    /// into the five methods and that the refusals cross into Python as the
    /// right exception classes, is
    /// `tests/python/test_numeric_entry_point_validation.py`.
    mod numeric_entry_point_validation {
        use super::*;
        use crate::error::ErrorCode;
        use crate::hgvs::parser::position::{OFFSET_UNKNOWN_NEGATIVE, OFFSET_UNKNOWN_POSITIVE};

        #[test]
        fn a_zero_base_is_refused_with_the_parsers_code() {
            for (axis, utr3, rendered) in [
                ('c', false, "c.0"),
                ('c', true, "c.*0"),
                ('n', false, "n.0"),
            ] {
                let rejection =
                    reject_zero_base(axis, 0, utr3).expect_err("a base of zero must be refused");

                assert_eq!(rejection.class, "ParseError");
                assert_eq!(rejection.error.code(), Some(ErrorCode::InvalidPosition));
                assert!(
                    rejection
                        .message
                        .contains("Position 0 is not valid in HGVS notation"),
                    "message must reuse the parser's wording, got {:?}",
                    rejection.message
                );
                assert!(
                    rejection.message.contains(rendered),
                    "message must name the coordinate {rendered}, got {:?}",
                    rejection.message
                );
            }
        }

        /// The guard fires at zero and nowhere else — in particular not on the
        /// negative 5'UTR coordinates a "positions must be positive" check
        /// would wrongly reject.
        #[test]
        fn every_other_base_is_admitted() {
            for base in [-1000, -1, 1, 2, i64::MAX] {
                assert!(reject_zero_base('c', base, false).is_ok(), "c.{base}");
                assert!(reject_zero_base('c', base, true).is_ok(), "c.*{base}");
                assert!(reject_zero_base('n', base, false).is_ok(), "n.{base}");
            }
        }

        #[test]
        fn a_sentinel_offset_is_refused_in_both_directions() {
            for (offset, sign) in [
                (OFFSET_UNKNOWN_POSITIVE, '+'),
                (OFFSET_UNKNOWN_NEGATIVE, '-'),
            ] {
                let rejection = reject_sentinel_offset('c', 100, false, Some(offset))
                    .expect_err("an unknown-offset sentinel must be refused");

                assert_eq!(rejection.class, "ProjectionError");
                assert_eq!(
                    rejection.error.code(),
                    Some(ErrorCode::UnsupportedProjection),
                    "must reuse the #1088 guard's code, not invent one",
                );
                assert!(
                    rejection
                        .message
                        .contains(&format!("unknown intronic offset (`{sign}?`)")),
                    "message must name the direction, got {:?}",
                    rejection.message
                );
                assert!(
                    rejection.message.contains("c.100"),
                    "{:?}",
                    rejection.message
                );
            }
        }

        /// A measured distance — including one large enough to be implausible —
        /// is not a sentinel and must pass *this* guard. Only the two exact
        /// sentinel values are markers; everything else is a number the
        /// conversion judges for itself.
        ///
        /// That last clause used to be an assumption and is now true: #1765
        /// measured that the conversion did **not** judge them — it overflowed
        /// on `i64::MIN + 1` and returned a coordinate-shaped number for
        /// `i64::MAX - 1` — so this test was pinning the gap open rather than
        /// stating a property. `intronic_to_genomic` is now total and bounded by
        /// the intron the offset is measured into, which is what makes admitting
        /// them here safe; see
        /// `reference::transcript::tests::intronic_to_genomic_declines_an_offset_that_leaves_its_own_intron`
        /// and its sibling, which pin the other side of that contract.
        #[test]
        fn a_measured_offset_is_admitted() {
            for offset in [
                None,
                Some(-1_000_000),
                Some(-5),
                Some(0),
                Some(5),
                Some(i64::MAX - 1),
            ] {
                assert!(
                    reject_sentinel_offset('c', 100, false, offset).is_ok(),
                    "offset {offset:?}",
                );
                assert!(
                    reject_sentinel_result('n', 100, offset).is_ok(),
                    "offset {offset:?}"
                );
            }
        }

        #[test]
        fn a_sentinel_result_is_refused_on_the_way_out() {
            for offset in [OFFSET_UNKNOWN_POSITIVE, OFFSET_UNKNOWN_NEGATIVE] {
                let rejection = reject_sentinel_result('n', 100, Some(offset))
                    .expect_err("a sentinel must not be returned to Python");

                assert_eq!(rejection.class, "ProjectionError");
                assert_eq!(
                    rejection.error.code(),
                    Some(ErrorCode::UnsupportedProjection)
                );
                assert!(
                    rejection.message.contains("n.100"),
                    "{:?}",
                    rejection.message
                );
            }
        }

        #[test]
        fn the_downstream_flag_is_refused_only_when_set() {
            assert!(reject_unhonoured_downstream(false).is_ok());

            let rejection = reject_unhonoured_downstream(true)
                .expect_err("a flag the conversion discards must not be accepted");
            assert_eq!(rejection.class, "ProjectionError");
            assert_eq!(
                rejection.error.code(),
                Some(ErrorCode::UnsupportedProjection)
            );
            assert!(
                rejection.message.contains("downstream"),
                "{:?}",
                rejection.message
            );
        }

        /// The sentinel predicate must key on the two exact values, so that a
        /// neighbouring magnitude is still treated as a distance. Pinned
        /// separately because both guards above are built on it.
        ///
        /// "Treated as a distance" is the right answer to a question about
        /// *sentinel identity* and was the wrong answer to the question #1765
        /// actually asked, which is about magnitude. Keying this predicate wider
        /// would have been the wrong repair — a sentinel is a sentinel, and
        /// `i64::MIN + 1` is a number — so the magnitude condition is enforced in
        /// `intronic_to_genomic` instead, where the intron is in hand.
        #[test]
        fn only_the_two_exact_sentinels_are_sentinels() {
            assert!(is_unknown_offset(Some(OFFSET_UNKNOWN_POSITIVE)));
            assert!(is_unknown_offset(Some(OFFSET_UNKNOWN_NEGATIVE)));
            assert!(!is_unknown_offset(None));
            assert!(!is_unknown_offset(Some(OFFSET_UNKNOWN_POSITIVE - 1)));
            assert!(!is_unknown_offset(Some(OFFSET_UNKNOWN_NEGATIVE + 1)));
        }
    }

    /// Closes #395 item 5 — verifies the `From<&NormalizationWarning>
    /// for PyNormalizationWarning` converter at the Rust level.
    /// Complements `tests/python/test_issue_395_normalization_warnings.py`
    /// which exercises the Python-facing surface (under maturin develop).
    #[test]
    fn py_normalization_warning_carries_code_and_message() {
        let cases: Vec<(crate::normalize::NormalizationWarning, &str)> = vec![
            (
                crate::normalize::NormalizationWarning::RefSeqMismatch {
                    stated_ref: "A".to_string(),
                    actual_ref: "T".to_string(),
                    position: "100".to_string(),
                    corrected: true,
                    details: Some("stated A but reference is T".to_string()),
                },
                "REFSEQ_MISMATCH",
            ),
            (
                crate::normalize::NormalizationWarning::OverlapConflict {
                    accession: "NC_000001.11".to_string(),
                    coordinate_system: "g".to_string(),
                    location: "100".to_string(),
                    edit_kinds: vec!["sub".to_string(), "sub".to_string()],
                },
                "OVERLAP_CONFLICTING_EDITS",
            ),
            (
                crate::normalize::NormalizationWarning::MembersCoalesced {
                    accession: "NC_000001.11".to_string(),
                    coordinate_system: "g".to_string(),
                    reported_members: 2,
                    normalized_members: 1,
                },
                "MEMBERS_COALESCED_FROM_REPORTED_FORM",
            ),
            (
                crate::normalize::NormalizationWarning::PositionPastEnd {
                    accession: "NM_X.1".to_string(),
                    coordinate_system: "c".to_string(),
                    position: "946".to_string(),
                    bound_kind: "cds-end".to_string(),
                    bound_value: 945,
                },
                "POSITION_PAST_END",
            ),
        ];
        for (w, expected_code) in cases {
            let py: PyNormalizationWarning = (&w).into();
            assert_eq!(py.code, expected_code, "code mismatch for {expected_code}");
            assert_eq!(py.message, w.message(), "message round-trip mismatch");
        }
    }

    /// #968: `PyProvider` must forward `infer_genome_build` to its inner provider,
    /// so the wrapped `MultiFasta` provider's assembly-report-derived build
    /// inference reaches the Python path. Complements
    /// `tests/python/test_issue_968_length_build_forwarders.py` (which covers the
    /// sibling `get_sequence_length` forwarder through the Python surface).
    ///
    /// There is no Python-facing surface for `infer_genome_build` — it is consulted
    /// only internally by projection — so the forwarding contract is verified here
    /// at the Rust level (runs under `cargo test --features python`).
    ///
    /// The probe uses the report-only accession `NC_000017.99`: the hardcoded,
    /// accession-only heuristic (the trait default) returns `None` for it, so a
    /// `Some("GRCh38")` answer through the wrapper can only come from the
    /// assembly-report `ContigAliases` the inner `MultiFasta` provider loads —
    /// making the test non-vacuous (it fails if `PyProvider` falls through to the
    /// trait default instead of forwarding).
    #[test]
    fn infer_genome_build_is_forwarded_to_inner_provider() {
        use crate::hgvs::variant::Accession;
        use std::fs;
        use tempfile::tempdir;

        let dir = tempdir().unwrap();
        let d = dir.path();
        // A minimal transcript FASTA (required by `from_manifest`) + its `.fai`.
        fs::write(d.join("tx.fna"), ">NM_000001.1\nACGT\n").unwrap();
        fs::write(d.join("tx.fna.fai"), "NM_000001.1\t4\t13\t4\t5\n").unwrap();
        // A minimal assembly report whose chr17 row uses `.99` — a version the
        // hardcoded heuristic does not know, so only the report can classify it.
        let report = "# Assembly name:  GRCh38.test\n\
            # Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\t\
            GenBank-Accn\tRelationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name\n\
            17\tassembled-molecule\t17\tChromosome\tCM000679.9\t=\tNC_000017.99\t\
            Primary Assembly\t83257441\tchr17\n";
        fs::write(d.join("assembly_report.txt"), report).unwrap();
        fs::write(
            d.join("manifest.json"),
            r#"{"prepared_at":"test","transcript_fastas":["tx.fna"],"assembly_report":"assembly_report.txt","transcript_count":1,"available_prefixes":[]}"#,
        )
        .unwrap();

        // Build the inner provider directly and wrap it, mirroring how the Python
        // constructors produce a `PyProvider::MultiFasta` (avoids the PyO3 GIL).
        let inner = MultiFastaProvider::from_manifest(d.join("manifest.json"))
            .expect("manifest with an assembly report loads");
        let provider = PyProvider::MultiFasta(Arc::new(inner));

        let future_chr17 = Accession::new("NC", "000017", Some(99));
        // Premise: the accession-only default cannot classify `.99`.
        assert_eq!(
            crate::liftover::aliases::infer_genome_build_from_accession(&future_chr17),
            None,
            "hardcoded heuristic must not know NC_000017.99 (test premise)",
        );
        // Forwarded: the wrapper reaches the inner provider's report-derived table.
        assert_eq!(
            provider.infer_genome_build(&future_chr17),
            Some("GRCh38"),
            "PyProvider must forward infer_genome_build to the inner MultiFasta provider",
        );
    }

    /// #968: `PyProvider` must forward the build-aware `get_transcript_for_accession`
    /// / `get_transcript_for_variant` (#332) to its inner provider. The trait default
    /// self-dispatches to the build-*unaware* `get_transcript`, so without the
    /// forwarder a Python consumer resolving a transcript for a build-bearing
    /// `genomic_context` parent would silently get the primary-build transcript
    /// instead of the parent-build one.
    ///
    /// These methods have no Python-facing surface, so the contract is verified here
    /// at the Rust level (runs under `cargo test --features python`), mirroring the
    /// `infer_genome_build` test above.
    ///
    /// The fixture gives `NM_TEST.1` a GRCh38 primary cdot (contig `NC_000017.11`)
    /// and a deferred GRCh37 secondary cdot (contig `NC_000017.10`). A bare
    /// `get_transcript` resolves the primary build (`.11`); resolving *for* an
    /// accession whose parent is the GRCh37 `NC_000017.10` must probe GRCh37 first
    /// and return the `.10` transcript. The differing chromosome makes the test
    /// non-vacuous — the trait default (bare `get_transcript`) would return `.11`.
    #[test]
    fn get_transcript_for_accession_build_aware_is_forwarded() {
        use crate::hgvs::variant::Accession;
        use std::fs;
        use tempfile::tempdir;

        let dir = tempdir().unwrap();
        let d = dir.path();

        // A 73-base transcript FASTA (matches the exon tx-span 0..73 below).
        let seq = "A".repeat(73);
        fs::write(d.join("tx.fna"), format!(">NM_TEST.1\n{seq}\n")).unwrap();
        fs::write(d.join("tx.fna.fai"), "NM_TEST.1\t73\t11\t73\t74\n").unwrap();

        // Primary GRCh38 cdot: NM_TEST.1 on NC_000017.11.
        fs::write(
            d.join("cdot.json"),
            r#"{"transcripts":{"NM_TEST.1":{"gene_name":"COL1A1","contig":"NC_000017.11",
                "strand":"+","exons":[[50184096,50184169,0,73,"M73"]],
                "start_codon":10,"stop_codon":60}}}"#,
        )
        .unwrap();

        // Deferred GRCh37 secondary cdot: same transcript on NC_000017.10, nested
        // under genome_builds["GRCh37"] (the real GRCh37 cdot shape).
        fs::write(
            d.join("cdot-grch37.json"),
            r#"{"transcripts":{"NM_TEST.1":{"gene_name":"COL1A1","genome_builds":{"GRCh37":{
                "contig":"NC_000017.10","strand":"+","exons":[[48263025,48263098,0,1,73,"M73"]],
                "cds_start":48263035,"cds_end":48263085}}}}}"#,
        )
        .unwrap();

        fs::write(
            d.join("manifest.json"),
            r#"{"prepared_at":"test","transcript_fastas":["tx.fna"],"cdot_json":"cdot.json",
                "cdot_grch37_json":"cdot-grch37.json","transcript_count":1,"available_prefixes":[]}"#,
        )
        .unwrap();

        let inner = MultiFastaProvider::from_manifest(d.join("manifest.json"))
            .expect("manifest with primary + GRCh37 cdot loads");
        let provider = PyProvider::MultiFasta(Arc::new(inner));

        // Bare resolution → primary GRCh38 build (contig .11).
        let bare = provider.get_transcript("NM_TEST.1").expect("bare resolves");
        assert_eq!(bare.chromosome.as_deref(), Some("NC_000017.11"));

        // Build-aware resolution for a GRCh37 (`NC_000017.10`) parent → probes GRCh37
        // first and returns the .10 transcript. Only reachable if PyProvider forwards
        // get_transcript_for_accession to the inner provider.
        let context = Accession::new("NC", "000017", Some(10));
        let accession = Accession::new("NM", "TEST", Some(1)).with_genomic_context(context);
        let aware = provider
            .get_transcript_for_accession(&accession)
            .expect("build-aware resolution succeeds");
        assert_eq!(
            aware.chromosome.as_deref(),
            Some("NC_000017.10"),
            "PyProvider must forward the build-aware get_transcript_for_accession \
             (GRCh37 parent → .10 transcript), not fall through to the primary-build default",
        );

        // The by-variant sibling delegates to the same build-aware path.
        let variant = crate::parse_hgvs("NC_000017.10(NM_TEST.1):c.1A>G").expect("parse");
        let via_variant = provider
            .get_transcript_for_variant(&variant)
            .expect("build-aware by-variant resolution succeeds");
        assert_eq!(via_variant.chromosome.as_deref(), Some("NC_000017.10"));
    }
}
