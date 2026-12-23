//! Accession parsing
//!
//! Parses reference sequence accessions like NC_000001.11, NM_000088.3,
//! ENST00000012345.1, etc.

use crate::hgvs::variant::Accession;
use memchr::memchr;
use nom::{
    bytes::complete::{tag, take_while, take_while1},
    character::complete::digit1,
    combinator::{map, opt},
    sequence::preceded,
    IResult, Parser,
};

/// Parse an accession (e.g., "NM_000088.3" or "ENST00000012345.1" or "GRCh37(chr23)" or "P54802").
///
/// For a compound reference `outer(inner)` (e.g. `NC_000013.11(NM_004119.3)`) the outer must be a
/// genomic/gene reference; backwards pairings such as `NM_x(NG_y)`, `ENSP…(ENST…)`, or
/// `ENST…(ENSG…)` are rejected here. See `is_valid_compound_outer` (#963).
#[inline]
pub fn parse_accession(input: &str) -> IResult<&str, Accession> {
    let (rest, acc) = parse_accession_dispatch(input)?;
    // A compound reference stores the inner as the primary accession and the outer in
    // `genomic_context`. Validate the pairing: the outer must be a genomic/gene reference,
    // otherwise the parenthetical form is backwards (transcript/protein outer) and rejected.
    if let Some(outer) = acc.genomic_context.as_deref() {
        if !is_valid_compound_outer(outer) {
            return Err(nom::Err::Error(nom::error::Error::new(
                input,
                nom::error::ErrorKind::Verify,
            )));
        }
    }
    Ok((rest, acc))
}

/// Whether `outer` may serve as the outer reference of a compound `outer(inner)` reference —
/// i.e. it is a genomic or gene reference. In a compound reference the parenthetical inner names
/// the annotated transcript/feature whose coordinates are used, so the outer must be genomic or
/// gene: RefSeq `NC_`/`NG_`/`NT_`/`NW_`, Ensembl `ENSG`, or a bare LRG record `LRG_<N>`. This is
/// keyed off the accession's inferred coordinate class (`g`), so RefSeq, Ensembl, and LRG are
/// treated consistently, and transcript/protein outers (`NM_`, `NR_`, `XM_`, `XR_`, `ENST`,
/// `ENSP`, `NP_`, `LRG_<N>t<M>`, …) are rejected. The inner is intentionally not constrained:
/// non-standard but real forms such as mutalyzer's `NG_x(NP_y)` protein wrapper must still parse.
///
/// `pub(crate)` because the normalizer asks the same question in the other
/// direction: `#1704` builds a compound reference rather than reading one, and a
/// wrapper this predicate would reject is one ferro's own parser would refuse to
/// read back. One predicate for both directions is what keeps them from
/// drifting.
pub(crate) fn is_valid_compound_outer(outer: &Accession) -> bool {
    // The shared coordinate-class oracle already classifies `NC_`/`NG_`/`NT_`/`NW_`/`ENSG`/
    // bare `LRG_<N>` as genomic (`g`). Also accept the RefSeq genomic prefixes it does not
    // classify — `AC_` (alternate-assembly) and `NZ_` (WGS) — so a valid genomic outer is
    // never falsely rejected.
    if outer.inferred_variant_type() == Some("g") || matches!(&*outer.prefix, "AC" | "NZ") {
        return true;
    }
    // An assembly/chromosome reference (`GRCh38(chr1)`) names a genomic sequence, and a
    // custom (SAM-refname) accession is unclassifiable — ferro cannot call either pairing
    // backwards, and rejecting them would leave a custom or assembly reference unable to
    // carry a specification at all (#1146). Only a *known* transcript/protein outer
    // (`NM_`, `ENST`, `NP_`, `LRG_<N>t<M>`, …) is a genuine backwards pairing (#963).
    outer.is_assembly_ref() || outer.inferred_variant_type().is_none()
}

/// Dispatch an accession parse on the first byte(s), avoiding trying all alternatives.
/// Compound-reference pairing validation lives in [`parse_accession`].
#[inline]
fn parse_accession_dispatch(input: &str) -> IResult<&str, Accession> {
    let bytes = input.as_bytes();
    if bytes.is_empty() {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Eof,
        )));
    }

    // Dispatch based on first character(s)
    match bytes[0] {
        // Standard RefSeq accessions: NC_, NM_, NP_, NG_, NR_, NW_, NT_, XM_, XR_, XP_
        b'N' | b'X' => {
            // Check for underscore pattern (standard accession)
            if bytes.len() > 2 && bytes[2] == b'_' {
                if let Ok(result) = parse_standard_accession(input, ALLOW_COMPOUND) {
                    return Ok(result);
                }
            }
            // Fall through to simple accession
            parse_simple_accession(input)
        }
        // Ensembl accessions: ENST, ENSG, ENSP, ENSE, ENSR
        b'E' => {
            if bytes.len() >= 4 && bytes[1] == b'N' && bytes[2] == b'S' {
                if let Ok(result) = parse_ensembl_accession(input, ALLOW_COMPOUND) {
                    return Ok(result);
                }
            }
            parse_simple_accession(input)
        }
        // Assembly notation: GRCh37, GRCh38
        b'G' => {
            if bytes.len() >= 4 && bytes[1] == b'R' && bytes[2] == b'C' && bytes[3] == b'h' {
                if let Ok(result) = parse_assembly_accession(input) {
                    return Ok(result);
                }
            }
            parse_simple_accession(input)
        }
        // Assembly notation: hg18, hg19, hg38
        b'h' => {
            if bytes.len() >= 2 && bytes[1] == b'g' {
                if let Ok(result) = parse_assembly_accession(input) {
                    return Ok(result);
                }
            }
            parse_simple_accession(input)
        }
        // LRG accessions: LRG_XXX
        b'L' => {
            if bytes.len() >= 4 && bytes[1] == b'R' && bytes[2] == b'G' && bytes[3] == b'_' {
                if let Ok(result) = parse_standard_accession(input, ALLOW_COMPOUND) {
                    return Ok(result);
                }
            }
            parse_simple_accession(input)
        }
        // Potential UniProt: uppercase letter followed by digits (P54802, Q8TAM1, A0A...)
        b'A'..=b'Z' => {
            // Try UniProt first if second char is digit or looks like UniProt pattern
            if bytes.len() >= 6 && bytes[1].is_ascii_digit() {
                if let Ok(result) = parse_uniprot_accession(input) {
                    return Ok(result);
                }
            }
            // Try standard accession for other letter prefixes (like AC_)
            if bytes.len() > 2 && bytes[2] == b'_' {
                if let Ok(result) = parse_standard_accession(input, ALLOW_COMPOUND) {
                    return Ok(result);
                }
            }
            parse_simple_accession(input)
        }
        // Anything else goes to simple accession
        _ => parse_simple_accession(input),
    }
}

// Note: HGVS type prefixes (c., g., n., p., r., m., o.) are checked inline
// using byte matching for better performance - see parse_simple_accession()

/// Check if a character is valid in a SAM reference sequence name.
///
/// Per SAM spec v1, reference names may contain printable ASCII `[!-~]` except:
/// `\ , " ' ( ) [ ] { } < >`
/// Additionally, they cannot start with `*` or `=` (handled separately).
/// A version suffix is a non-empty all-digit run that is **canonical** and fits
/// `u32`.
///
/// Both conditions are part of the definition, not implementation details:
/// `Accession::version` is a `u32`, so anything it cannot represent *exactly*
/// is dropped from `Display` and silently renames the reference —
/// `MYTX.4294967296` → `MYTX` on overflow, `MYTX.007` → `MYTX.7` on
/// zero-padding. Callers therefore treat `None` as "this token is not
/// versioned" and keep the text verbatim, which is lossless.
///
/// Canonical means no leading zeros; a bare `0` is itself canonical.
fn parse_version_suffix(digits: &str) -> Option<u32> {
    if digits.is_empty() || !digits.chars().all(|c| c.is_ascii_digit()) {
        return None;
    }
    if digits.len() > 1 && digits.starts_with('0') {
        return None; // zero-padded: not representable without rewriting the text
    }
    digits.parse::<u32>().ok()
}

fn is_sam_refname_char(c: char) -> bool {
    // Printable ASCII range: ! (33) to ~ (126)
    let code = c as u32;
    if !(33..=126).contains(&code) {
        return false;
    }
    // Disallowed characters: \ , " ' ( ) [ ] { } < >
    !matches!(
        c,
        '\\' | ',' | '"' | '\'' | '(' | ')' | '[' | ']' | '{' | '}' | '<' | '>'
    )
}

/// Parse a simple chromosome/contig accession using SAM-compatible character restrictions.
///
/// This handles bare reference sequence names like "chr1", "contig", "1", etc.
/// Uses look-ahead to correctly identify the HGVS separator (`:` followed by type prefix).
///
/// SAM spec: Reference names may contain printable ASCII `[!-~]` except `\ , " ' ( ) [ ] { } < >`
/// and cannot start with `*` or `=`. Because `(` is forbidden in SAM refnames, a `(` before
/// the type-prefix colon must be the start of an optional gene/transcript selector
/// (e.g. `MYSEQ(GENE1):c.…`); the accession ends there and `parse_gene_symbol` consumes
/// the selector next.
fn parse_simple_accession(input: &str) -> IResult<&str, Accession> {
    // Check first character: cannot be empty, and cannot start with * or =
    let first_char = input.chars().next().ok_or_else(|| {
        nom::Err::Error(nom::error::Error::new(input, nom::error::ErrorKind::Alpha))
    })?;

    if first_char == '*' || first_char == '=' || !is_sam_refname_char(first_char) {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Alpha,
        )));
    }

    // Find the HGVS separator: a colon followed by a valid type prefix
    // Use memchr for faster byte scanning
    let mut separator_pos = None;
    let mut search_start = 0;
    let input_bytes = input.as_bytes();

    while let Some(colon_offset) = memchr(b':', &input_bytes[search_start..]) {
        let colon_pos = search_start + colon_offset;
        let after_colon = &input_bytes[colon_pos + 1..];

        // Check if this colon is followed by a valid HGVS type prefix (X. format)
        // All prefixes are single letter + dot: c., g., n., p., r., m., o.
        let is_hgvs_prefix = after_colon.len() >= 2
            && after_colon[1] == b'.'
            && matches!(
                after_colon[0],
                b'c' | b'g' | b'n' | b'p' | b'r' | b'm' | b'o'
            );

        if is_hgvs_prefix {
            separator_pos = Some(colon_pos);
            break;
        }

        // Also accept colon followed by digit, '(', or '?' for type-less variants
        // e.g., AL513220.9:40902_43653del, NG_011403.2:(80027_96047)_(99154_121150)del
        // But only if there's no valid type prefix later in the string
        // (to avoid breaking HLA-style accessions like HLA-A*01:01:p.Arg100)
        let is_typeless_variant =
            !after_colon.is_empty() && matches!(after_colon[0], b'0'..=b'9' | b'(' | b'?');

        if is_typeless_variant {
            // Check if there's a type prefix later - if so, skip this colon
            let has_later_type_prefix = after_colon.windows(2).any(|w| {
                w[1] == b'.' && matches!(w[0], b'c' | b'g' | b'n' | b'p' | b'r' | b'm' | b'o')
            });
            if !has_later_type_prefix {
                separator_pos = Some(colon_pos);
                break;
            }
        }

        // This colon is part of the accession name, keep searching
        search_start = colon_pos + 1;
    }

    let separator_pos = separator_pos.ok_or_else(|| {
        nom::Err::Error(nom::error::Error::new(input, nom::error::ErrorKind::Tag))
    })?;

    // See doc comment: '(' before the colon ends the accession (selector boundary).
    let accession_end = memchr(b'(', &input_bytes[..separator_pos]).unwrap_or(separator_pos);

    // Validate all characters in the accession name are SAM-compatible
    let accession_str = &input[..accession_end];
    if accession_str.is_empty() || !accession_str.chars().all(is_sam_refname_char) {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Alpha,
        )));
    }

    // Check for optional version suffix: ".N" at the end where N is digits.
    //
    // A digit run that does not fit `u32` is NOT a version: splitting it off and
    // storing `None` would drop it from `Display`, silently rewriting
    // `MYTX.4294967296` into `MYTX` — a different reference sequence. Keep the
    // whole token as the name instead, so the accession round-trips verbatim.
    let (name, version) = if let Some(dot_pos) = accession_str.rfind('.') {
        let potential_version = &accession_str[dot_pos + 1..];
        match parse_version_suffix(potential_version) {
            Some(version_num) => (&accession_str[..dot_pos], Some(version_num)),
            None => (accession_str, None),
        }
    } else {
        (accession_str, None)
    };

    let outer = Accession::with_style(name, "", version, true);
    let remaining = &input[accession_end..];

    // A custom accession can carry a specification too (#1146): the compound
    // branch used to be reachable only for RefSeq/Ensembl/LRG outers, so
    // `Template(Template-gene.1):c.…` — the form the projector emits — re-parsed
    // with the transcript id sitting in `gene_symbol`.
    if let Some(result) = try_compound_suffix(remaining, &outer) {
        return Ok(result);
    }

    Ok((remaining, outer))
}

/// Parse a UniProt-style accession (e.g., "P54802", "Q8TAM1", "A0A024R1R8")
///
/// Formats:
/// - 6-char: single letter + 5 alphanumeric (e.g., P54802)
/// - 10-char: letter + digit + letter + 2 alphanumeric + digit + letter + 2 alphanumeric + digit (e.g., A0A024R1R8)
///
/// UniProt accessions don't have versions or underscores
fn parse_uniprot_accession(input: &str) -> IResult<&str, Accession> {
    // Try 10-char format first (longer match)
    if let Ok(result) = parse_uniprot_10char(input) {
        return Ok(result);
    }
    // Fall back to 6-char format
    parse_uniprot_6char(input)
}

/// Parse 6-character UniProt accession (e.g., "P54802", "Q8TAM1")
fn parse_uniprot_6char(input: &str) -> IResult<&str, Accession> {
    let bytes = input.as_bytes();

    // Need at least 6 chars for accession + 3 for ":p." or ":p("
    if bytes.len() < 9 {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Eof,
        )));
    }

    // First char must be uppercase letter
    if !bytes[0].is_ascii_uppercase() {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Alpha,
        )));
    }

    // Next 5 chars must be alphanumeric
    for &b in &bytes[1..6] {
        if !b.is_ascii_alphanumeric() {
            return Err(nom::Err::Error(nom::error::Error::new(
                input,
                nom::error::ErrorKind::AlphaNumeric,
            )));
        }
    }

    // Check what follows (must be ':p.' or ':p(')
    if bytes[6] != b':' || bytes[7] != b'p' || (bytes[8] != b'.' && bytes[8] != b'(') {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Tag,
        )));
    }

    // Safe: all bytes verified as ASCII
    let first = &input[0..1];
    let number_part = &input[1..6];
    Ok((
        &input[6..],
        Accession::with_style(first, number_part, None, true),
    ))
}

/// Parse 10-character UniProt accession (e.g., "A0A024R1R8")
/// Format: [A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9][A-Z][A-Z0-9]{2}[0-9]
fn parse_uniprot_10char(input: &str) -> IResult<&str, Accession> {
    let bytes = input.as_bytes();

    // Need at least 10 chars for accession + 3 for ":p." or ":p("
    if bytes.len() < 13 {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Eof,
        )));
    }

    // First char must be uppercase letter
    if !bytes[0].is_ascii_uppercase() {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Alpha,
        )));
    }

    // Next 9 chars must be alphanumeric
    for &b in &bytes[1..10] {
        if !b.is_ascii_alphanumeric() {
            return Err(nom::Err::Error(nom::error::Error::new(
                input,
                nom::error::ErrorKind::AlphaNumeric,
            )));
        }
    }

    // Check what follows (must be ':p.' or ':p(')
    if bytes[10] != b':' || bytes[11] != b'p' || (bytes[12] != b'.' && bytes[12] != b'(') {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Tag,
        )));
    }

    // Safe: all bytes verified as ASCII
    let first = &input[0..1];
    let number_part = &input[1..10];
    Ok((
        &input[10..],
        Accession::with_style(first, number_part, None, true),
    ))
}

/// Parse assembly/chromosome notation (e.g., "GRCh37(chr23)")
fn parse_assembly_accession(input: &str) -> IResult<&str, Accession> {
    // Parse assembly name (alphanumeric, e.g., GRCh37, GRCh38, hg19, hg38)
    let (input, assembly) = take_while1(|c: char| c.is_ascii_alphanumeric()).parse(input)?;

    // Must be a recognized assembly name
    if !matches!(
        assembly,
        "GRCh37" | "GRCh38" | "hg19" | "hg38" | "hg18" | "GRCh36"
    ) {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Tag,
        )));
    }

    let (input, _) = tag("(").parse(input)?;
    let (input, chromosome) = take_while1(|c: char| c.is_ascii_alphanumeric()).parse(input)?;
    let (input, _) = tag(")").parse(input)?;

    let outer = Accession::from_assembly(assembly, chromosome);

    // An assembly/chromosome reference can carry a specification too (#1146),
    // e.g. `GRCh38(chr1)(NM_004006.2):c.…`; without this the transcript was
    // modelled as a gene symbol (found while resolving #1145).
    if let Some(result) = try_compound_suffix(input, &outer) {
        return Ok(result);
    }

    Ok((input, outer))
}

/// Parse a standard RefSeq-style accession with underscore (e.g., "NM_000088.3")
/// Also handles compound reference syntax: NC_000013.11(NM_004119.3)
fn parse_standard_accession(input: &str, allow_compound: bool) -> IResult<&str, Accession> {
    let (input, prefix) = parse_prefix(input)?;
    let (input, _) = tag("_").parse(input)?;
    let (input, number) = parse_number(input)?;
    let (input, version) = opt(preceded(tag("."), parse_version)).parse(input)?;

    let outer = Accession::with_style(prefix, number, version, false);

    // Compound reference syntax: outer(inner). See `try_compound_suffix`.
    if allow_compound {
        if let Some(result) = try_compound_suffix(input, &outer) {
            return Ok(result);
        }
    }

    Ok((input, outer))
}

/// Attempt the compound-reference suffix `(inner)` at the head of `input`,
/// given the already-parsed `outer` accession.
///
/// On success returns the remaining input (past the closing paren) and the
/// compound accession — the **inner** becomes the primary accession and `outer`
/// becomes its `genomic_context`, so `Accession::transcript_accession` resolves
/// the inner. This is the single implementation of the rule; every accession
/// family's parser calls it (#1146), so `NC_`, Ensembl, custom, and
/// assembly/chromosome outers all admit a specification on the same terms.
///
/// Returns `None` — leaving the parens for the caller's gene-symbol selector
/// parse — when the token is not accession-shaped, when it is already compound
/// (nested compound refs are rejected), or when the parens are unbalanced.
fn try_compound_suffix<'a>(input: &'a str, outer: &Accession) -> Option<(&'a str, Accession)> {
    let rest = input.strip_prefix('(')?;
    if !looks_like_accession_start(rest) && versioned_inner_span(rest).is_none() {
        return None;
    }
    let (after_inner, inner) = parse_compound_inner(rest).ok()?;
    // Reject nested compound refs: inner must not already have a genomic_context.
    if inner.genomic_context.is_some() {
        return None;
    }
    let after_close = after_inner.strip_prefix(')')?;
    Some((after_close, inner.with_genomic_context(outer.clone())))
}

/// Locate a **custom** accession carrying a `.<digits>` version in the token up
/// to the closing `)`, e.g. `MYTX.1` or `Template-gene.1`. Returns
/// `(close_paren_index, version_dot_index)`, or `None` when the token is not
/// accession-shaped.
///
/// This is the disambiguator between a compound reference's inner accession and
/// a gene-symbol selector for accession families that no prefix whitelist can
/// recognise (#1146). HGNC gene symbols do not carry a version suffix, so
/// `MYREF_SEQ(GENE1)` keeps its gene-symbol reading (PR #70) while
/// `MYREF_SEQ(MYTX.1)` is read as a specification. The version must follow at
/// least one character, so a bare `(.1)` is not accession-shaped.
///
/// Returning the indices rather than a bool lets [`parse_compound_inner`] build
/// the accession without re-scanning and without `expect`ing invariants this
/// function already established.
fn versioned_inner_span(input: &str) -> Option<(usize, usize)> {
    let close = memchr(b')', input.as_bytes())?;
    let token = &input[..close];
    if token.is_empty() || !token.chars().all(is_sam_refname_char) {
        return None;
    }
    let dot = token.rfind('.')?;
    if dot == 0 || parse_version_suffix(&token[dot + 1..]).is_none() {
        return None;
    }
    Some((close, dot))
}

/// Check if the input starts with something that looks like an accession
/// (not a gene symbol). Accessions have patterns like NC_, NM_, ENST, LRG_, etc.
pub(crate) fn looks_like_accession_start(input: &str) -> bool {
    let bytes = input.as_bytes();
    if bytes.len() < 3 {
        return false;
    }
    // Standard RefSeq/GenBank: XX_digits (NC_, NM_, NP_, NR_, NG_, NW_, NT_, XM_, XR_, XP_, AC_)
    if bytes.len() > 2
        && bytes[2] == b'_'
        && bytes[0].is_ascii_uppercase()
        && bytes[1].is_ascii_uppercase()
    {
        return true;
    }
    // Ensembl: ENS followed by T/G/P/E/R
    if bytes.len() >= 4 && bytes[0] == b'E' && bytes[1] == b'N' && bytes[2] == b'S' {
        return true;
    }
    // LRG: LRG_
    if bytes.len() >= 4
        && bytes[0] == b'L'
        && bytes[1] == b'R'
        && bytes[2] == b'G'
        && bytes[3] == b'_'
    {
        return true;
    }
    false
}

/// Parse the inner accession of a compound reference (after the opening paren)
/// Nesting cap for compound references (#1146/#1151). The parse cycle is
/// `try_compound_suffix` → [`parse_compound_inner`] → an accession parser →
/// `try_compound_suffix`, which is unbounded on input like
/// `NC_1(NC_1(NC_1(…)))`. Callers at the top level pass `ALLOW_COMPOUND`;
/// [`parse_compound_inner`] passes `FORBID_COMPOUND`, capping the nesting at a
/// single level and terminating the recursion.
///
/// This is behavior-preserving, not a new restriction: `try_compound_suffix`
/// already rejects an inner that is itself compound
/// (`inner.genomic_context.is_some()`), so a nested form never parsed as a
/// compound reference anyway — it fell back to a bare outer accession, which is
/// exactly what the cap produces.
const ALLOW_COMPOUND: bool = true;

/// See [`ALLOW_COMPOUND`].
const FORBID_COMPOUND: bool = false;

/// Parse the inner accession of a compound reference (after the opening paren).
/// Called only from `try_compound_suffix`; it passes [`FORBID_COMPOUND`] to its
/// callees so the mutual recursion is capped at one level.
fn parse_compound_inner(input: &str) -> IResult<&str, Accession> {
    let bytes = input.as_bytes();
    // Try standard 2-letter-prefix accession (NC_, NM_, NG_, etc.)
    if bytes.len() > 2 && bytes[2] == b'_' {
        if let Ok(result) = parse_standard_accession(input, FORBID_COMPOUND) {
            return Ok(result);
        }
    }
    // Try LRG (3-letter prefix + underscore: `LRG_…`).
    // `parse_standard_accession` already handles LRG once we know we're
    // looking at the right shape — gate on the prefix bytes here so we
    // don't double-call it for the 2-letter case.
    if bytes.len() > 3
        && bytes[0] == b'L'
        && bytes[1] == b'R'
        && bytes[2] == b'G'
        && bytes[3] == b'_'
    {
        if let Ok(result) = parse_standard_accession(input, FORBID_COMPOUND) {
            return Ok(result);
        }
    }
    // Try Ensembl
    if bytes.len() >= 4 && bytes[0] == b'E' && bytes[1] == b'N' && bytes[2] == b'S' {
        if let Ok(result) = parse_ensembl_accession(input, FORBID_COMPOUND) {
            return Ok(result);
        }
    }
    // Custom (SAM-refname) accession carrying a version, e.g. `MYTX.1` or
    // `Template-gene.1` (#1146). Built exactly as `parse_simple_accession`
    // builds a versioned custom accession, so Display renders it back verbatim.
    if let Some((close, dot)) = versioned_inner_span(input) {
        let token = &input[..close];
        // `versioned_inner_span` already established this fits `u32`.
        let version = parse_version_suffix(&token[dot + 1..]);
        return Ok((
            &input[close..],
            Accession::with_style(&token[..dot], "", version, true),
        ));
    }
    Err(nom::Err::Error(nom::error::Error::new(
        input,
        nom::error::ErrorKind::Tag,
    )))
}

/// Parse an Ensembl-style accession without underscore (e.g., "ENST00000012345.1").
///
/// Also handles the compound reference form `ENSG(ENST)` — an Ensembl gene
/// wrapping the transcript that defines the coordinates, the Ensembl analogue of
/// `NG_(NM_)` (`background/refseq.md`: the parenthetical specification names the
/// annotated transcript). Mirrors the compound branch in
/// [`parse_standard_accession`]: the inner transcript becomes the primary
/// accession and the outer gene becomes its `genomic_context`, so
/// `Accession::transcript_accession` resolves the inner `ENST` (not the gene).
fn parse_ensembl_accession(input: &str, allow_compound: bool) -> IResult<&str, Accession> {
    let (input, prefix) = parse_ensembl_prefix(input)?;
    let (input, number) = digit1.parse(input)?;
    let (input, version) = opt(preceded(tag("."), parse_version)).parse(input)?;
    let (input, par_y) = opt(tag("_PAR_Y")).parse(input)?;

    // HGVS delegates identifier structure to its source database
    // (assets/hgvs-nomenclature/docs/background/refseq.md:21-25). GENCODE
    // releases 25-43 appended _PAR_Y to Y-PAR gene/transcript identifiers:
    // https://www.gencodegenes.org/pages/faq.html
    // https://www.gencodegenes.org/pages/data_format.html
    // Keep that discriminator independent of the numeric version for both
    // direct and compound references; otherwise an inner transcript becomes
    // a gene selector. This shared Ensembl rule is lexical compatibility, not
    // a claim that GENCODE issued every accepted feature/species combination.
    let outer = if par_y.is_some() {
        Accession::with_style(prefix, format!("{number}_PAR_Y"), version, true)
    } else {
        Accession::with_style(prefix, number, version, true)
    };

    // Compound reference syntax: outer(inner), e.g. `ENSG…(ENST…)`. See
    // `try_compound_suffix`.
    if allow_compound {
        if let Some(result) = try_compound_suffix(input, &outer) {
            return Ok(result);
        }
    }

    Ok((input, outer))
}

/// Parse an Ensembl prefix of the shape `ENS<species_code><feature>`.
///
/// `species_code` is 0–5 uppercase letters (`""` for human, `MUS` for mouse,
/// `RNO` for rat, `BTA` for cow, `DAR` for zebrafish, etc.). `feature` is one
/// of `G` (gene), `T` (transcript), `P` (peptide), `E` (exon), or `R`
/// (regulatory). Examples: `ENST`, `ENSP`, `ENSMUST`, `ENSRNOT`.
#[inline]
fn parse_ensembl_prefix(input: &str) -> IResult<&str, &str> {
    let (after_ens, _) = tag("ENS").parse(input)?;
    let (after_letters, letters) =
        take_while1(|c: char| c.is_ascii_uppercase()).parse(after_ens)?;
    // letters = species_code + feature. Per the Ensembl stable-ID convention
    // the species code is 0..=5 uppercase letters, so the total length of
    // `letters` must be at most 6 (5 species + 1 feature). This rejects
    // arbitrarily long uppercase runs that would otherwise be misparsed as
    // Ensembl accessions.
    if letters.len() > 6 {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Tag,
        )));
    }
    // The last letter of the alpha run is the feature suffix; any preceding
    // letters are the species code.
    let last = letters.as_bytes()[letters.len() - 1];
    if !matches!(last, b'G' | b'T' | b'P' | b'E' | b'R') {
        return Err(nom::Err::Error(nom::error::Error::new(
            input,
            nom::error::ErrorKind::Tag,
        )));
    }
    let prefix_len = 3 + letters.len();
    Ok((after_letters, &input[..prefix_len]))
}

/// Parse accession prefix (letters like NC, NM, NP, LRG)
#[inline]
fn parse_prefix(input: &str) -> IResult<&str, &str> {
    take_while1(|c: char| c.is_ascii_alphabetic()).parse(input)
}

/// Parse accession number (digits, possibly with embedded letters)
#[inline]
fn parse_number(input: &str) -> IResult<&str, &str> {
    take_while1(|c: char| c.is_ascii_alphanumeric()).parse(input)
}

/// Parse version number
#[inline]
fn parse_version(input: &str) -> IResult<&str, u32> {
    let (remaining, s) = digit1.parse(input)?;
    // Use checked parsing to return error on overflow instead of silent 0
    let version: u32 = s.parse().map_err(|_| {
        nom::Err::Error(nom::error::Error::new(input, nom::error::ErrorKind::Digit))
    })?;
    Ok((remaining, version))
}

/// Parse optional gene symbol in parentheses, e.g., "(COL1A1)"
///
/// Returns None for missing gene symbols or empty parentheses "()"
pub fn parse_gene_symbol(input: &str) -> IResult<&str, Option<String>> {
    opt(map(
        (tag("("), take_while(|c: char| c != ')'), tag(")")),
        |(_, symbol, _): (&str, &str, &str)| {
            // Treat empty strings as None (no gene symbol)
            if symbol.is_empty() {
                None
            } else {
                Some(symbol.to_string())
            }
        },
    ))
    .parse(input)
    .map(|(remaining, opt_opt)| (remaining, opt_opt.flatten()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_nm_accession() {
        let (remaining, acc) = parse_accession("NM_000088.3:c").unwrap();
        assert_eq!(remaining, ":c");
        assert_eq!(&*acc.prefix, "NM");
        assert_eq!(&*acc.number, "000088");
        assert_eq!(acc.version, Some(3));
        assert!(!acc.ensembl_style);
    }

    #[test]
    fn test_parse_nc_accession() {
        let (remaining, acc) = parse_accession("NC_000001.11:g").unwrap();
        assert_eq!(remaining, ":g");
        assert_eq!(&*acc.prefix, "NC");
        assert_eq!(&*acc.number, "000001");
        assert_eq!(acc.version, Some(11));
        assert!(!acc.ensembl_style);
    }

    #[test]
    fn test_parse_accession_no_version() {
        let (remaining, acc) = parse_accession("NM_000088:c").unwrap();
        assert_eq!(remaining, ":c");
        assert_eq!(acc.version, None);
    }

    #[test]
    fn test_parse_ensembl_transcript() {
        // Standard Ensembl format without underscore
        let (remaining, acc) = parse_accession("ENST00000012345.1:c").unwrap();
        assert_eq!(remaining, ":c");
        assert_eq!(&*acc.prefix, "ENST");
        assert_eq!(&*acc.number, "00000012345");
        assert_eq!(acc.version, Some(1));
        assert!(acc.ensembl_style);
        assert!(acc.is_ensembl());
        // Check display format - should be without underscore
        assert_eq!(acc.full(), "ENST00000012345.1");
    }

    #[test]
    fn test_parse_ensembl_gene() {
        let (remaining, acc) = parse_accession("ENSG00000141510.5:g").unwrap();
        assert_eq!(remaining, ":g");
        assert_eq!(&*acc.prefix, "ENSG");
        assert!(acc.ensembl_style);
        assert_eq!(acc.full(), "ENSG00000141510.5");
    }

    #[test]
    fn test_parse_ensembl_protein() {
        let (remaining, acc) = parse_accession("ENSP00000012345.2:p").unwrap();
        assert_eq!(remaining, ":p");
        assert_eq!(&*acc.prefix, "ENSP");
        assert!(acc.ensembl_style);
    }

    #[test]
    fn test_parse_ensembl_gene_transcript_compound() {
        // #933: `ENSG(ENST)` is the Ensembl analogue of `NG_(NM_)` — the inner
        // transcript defines the coordinates (refseq.md: the parenthetical names
        // the annotated transcript). The inner ENST must become the PRIMARY
        // accession (so `transcript_accession` resolves it), with the outer ENSG
        // as its `genomic_context`.
        let (remaining, acc) = parse_accession("ENSG00000204370.13(ENST00000375549.8):c").unwrap();
        assert_eq!(remaining, ":c");
        // Primary = inner transcript.
        assert_eq!(&*acc.prefix, "ENST");
        assert_eq!(&*acc.number, "00000375549");
        assert_eq!(acc.version, Some(8));
        assert_eq!(acc.transcript_accession(), "ENST00000375549.8");
        // Context = outer gene.
        let ctx = acc.genomic_context.as_ref().expect("has genomic context");
        assert_eq!(&*ctx.prefix, "ENSG");
        assert_eq!(ctx.version, Some(13));
        // Round-trips to the compound display form.
        assert_eq!(acc.full(), "ENSG00000204370.13(ENST00000375549.8)");
    }

    #[test]
    fn test_parse_ensembl_compound_rejects_nested() {
        // A bare Ensembl transcript (no parens) is unchanged — no context.
        let (_rest, acc) = parse_accession("ENST00000375549.8:c").unwrap();
        assert!(acc.genomic_context.is_none());

        // A nested Ensembl compound `ENSG(ENSG(ENST))` must be rejected the same
        // way the RefSeq `NC_(NG_(NM_))` nesting is: the outer accession parses
        // as a bare `ENSG` (not a compound), because its inner is itself compound
        // and the guard refuses an inner that already carries a genomic_context.
        let (remaining, acc) =
            parse_accession("ENSG00000204370.13(ENSG00000000001.1(ENST00000375549.8)):c").unwrap();
        assert!(
            acc.genomic_context.is_none(),
            "nested Ensembl compound refs should be rejected, got: {}",
            acc.full()
        );
        assert_eq!(&*acc.prefix, "ENSG");
        assert!(remaining.starts_with('('));
    }

    #[test]
    fn test_parse_ensembl_no_version() {
        let (remaining, acc) = parse_accession("ENST00000012345:c").unwrap();
        assert_eq!(remaining, ":c");
        assert_eq!(acc.version, None);
        assert!(acc.ensembl_style);
        assert_eq!(acc.full(), "ENST00000012345");
    }

    #[test]
    fn test_parse_ensembl_mouse_transcript() {
        // Mouse Ensembl IDs have species code "MUS" between "ENS" and the
        // feature suffix.
        let (remaining, acc) = parse_accession("ENSMUST00000123456.7:c").unwrap();
        assert_eq!(remaining, ":c");
        assert_eq!(&*acc.prefix, "ENSMUST");
        assert_eq!(&*acc.number, "00000123456");
        assert_eq!(acc.version, Some(7));
        assert!(acc.ensembl_style);
        assert_eq!(acc.full(), "ENSMUST00000123456.7");
    }

    #[test]
    fn test_parse_ensembl_rat_protein() {
        let (remaining, acc) = parse_accession("ENSRNOP00000001234.2:p").unwrap();
        assert_eq!(remaining, ":p");
        assert_eq!(&*acc.prefix, "ENSRNOP");
        assert!(acc.ensembl_style);
        assert_eq!(acc.full(), "ENSRNOP00000001234.2");
    }

    #[test]
    fn test_parse_ensembl_zebrafish_gene() {
        let (remaining, acc) = parse_accession("ENSDARG00000056789:g").unwrap();
        assert_eq!(remaining, ":g");
        assert_eq!(&*acc.prefix, "ENSDARG");
        assert_eq!(acc.version, None);
        assert!(acc.ensembl_style);
        assert_eq!(acc.full(), "ENSDARG00000056789");
    }

    #[test]
    fn test_parse_ensembl_invalid_feature_suffix_falls_through() {
        // `A` is not in the feature suffix set {G,T,P,E,R}, so this string is
        // not recognized as an Ensembl accession by the dedicated path — the
        // dispatcher falls through to `parse_simple_accession`, which treats
        // the whole string as an opaque accession.  The structural check is
        // that the prefix is not "ENSA" (which is what a malformed Ensembl
        // parse would yield) but the entire name.
        let (_, acc) = parse_accession("ENSA00000000001:c.100A>G").unwrap();
        assert_eq!(&*acc.prefix, "ENSA00000000001");
        assert!(!Accession::is_ensembl_prefix(&acc.prefix));
    }

    #[test]
    fn test_ensembl_validation() {
        // Valid: 11 digits
        let acc =
            Accession::with_style("ENST".to_string(), "00000012345".to_string(), Some(1), true);
        assert!(acc.validate_ensembl());

        // Valid: 15 digits
        let acc = Accession::with_style(
            "ENST".to_string(),
            "000000123456789".to_string(),
            Some(1),
            true,
        );
        assert!(acc.validate_ensembl());

        // Invalid: too few digits (10)
        let acc =
            Accession::with_style("ENST".to_string(), "0000001234".to_string(), Some(1), true);
        assert!(!acc.validate_ensembl());

        // Invalid: too many digits (16)
        let acc = Accession::with_style(
            "ENST".to_string(),
            "0000001234567890".to_string(),
            Some(1),
            true,
        );
        assert!(!acc.validate_ensembl());
    }

    #[test]
    fn test_inferred_variant_type() {
        let acc = Accession::new("NC".to_string(), "000001".to_string(), Some(11));
        assert_eq!(acc.inferred_variant_type(), Some("g"));

        let acc = Accession::new("NM".to_string(), "000088".to_string(), Some(3));
        assert_eq!(acc.inferred_variant_type(), Some("c"));

        let acc = Accession::new("NR".to_string(), "000001".to_string(), Some(1));
        assert_eq!(acc.inferred_variant_type(), Some("n"));

        let acc = Accession::new("NP".to_string(), "000079".to_string(), Some(2));
        assert_eq!(acc.inferred_variant_type(), Some("p"));

        let acc =
            Accession::with_style("ENST".to_string(), "00000012345".to_string(), Some(1), true);
        assert_eq!(acc.inferred_variant_type(), Some("c"));

        let acc =
            Accession::with_style("ENSG".to_string(), "00000141510".to_string(), Some(5), true);
        assert_eq!(acc.inferred_variant_type(), Some("g"));

        let acc =
            Accession::with_style("ENSP".to_string(), "00000012345".to_string(), Some(2), true);
        assert_eq!(acc.inferred_variant_type(), Some("p"));
    }

    #[test]
    fn test_parse_lrg_inferred_variant_type() {
        // Bare LRG record → genomic coordinates
        let (_, acc) = parse_accession("LRG_1:g.100A>G").unwrap();
        assert_eq!(&*acc.prefix, "LRG");
        assert_eq!(&*acc.number, "1");
        assert_eq!(acc.inferred_variant_type(), Some("g"));

        // LRG transcript (`t<M>`) → coding (c.)
        let (_, acc) = parse_accession("LRG_1t1:c.100A>G").unwrap();
        assert_eq!(&*acc.prefix, "LRG");
        assert_eq!(&*acc.number, "1t1");
        assert_eq!(acc.inferred_variant_type(), Some("c"));

        // LRG protein (`p<M>`) → protein (p.)
        let (_, acc) = parse_accession("LRG_1p1:p.Arg100Lys").unwrap();
        assert_eq!(&*acc.prefix, "LRG");
        assert_eq!(&*acc.number, "1p1");
        assert_eq!(acc.inferred_variant_type(), Some("p"));

        // Multi-digit LRG and discriminator numbers
        let (_, acc) = parse_accession("LRG_741t1:c.100A>G").unwrap();
        assert_eq!(&*acc.number, "741t1");
        assert_eq!(acc.inferred_variant_type(), Some("c"));

        let (_, acc) = parse_accession("LRG_673p1:p.Lys903delLys").unwrap();
        assert_eq!(&*acc.number, "673p1");
        assert_eq!(acc.inferred_variant_type(), Some("p"));
    }

    #[test]
    fn test_parse_gene_symbol() {
        let (remaining, symbol) = parse_gene_symbol("(COL1A1)c.100").unwrap();
        assert_eq!(remaining, "c.100");
        assert_eq!(symbol, Some("COL1A1".to_string()));
    }

    #[test]
    fn test_parse_no_gene_symbol() {
        let (remaining, symbol) = parse_gene_symbol("c.100").unwrap();
        assert_eq!(remaining, "c.100");
        assert_eq!(symbol, None);
    }

    #[test]
    fn test_parse_simple_accession_chr() {
        // Basic chromosome accession
        let (remaining, acc) = parse_accession("chr1:g.123").unwrap();
        assert_eq!(remaining, ":g.123");
        assert_eq!(&*acc.prefix, "chr1");
        assert_eq!(&*acc.number, "");
        assert_eq!(acc.version, None);
        assert!(acc.ensembl_style); // Uses ensembl_style for no-underscore formatting
        assert_eq!(acc.full(), "chr1");
    }

    #[test]
    fn test_parse_simple_accession_contig() {
        // Bare contig name
        let (remaining, acc) = parse_accession("contig:g.123").unwrap();
        assert_eq!(remaining, ":g.123");
        assert_eq!(&*acc.prefix, "contig");
        assert_eq!(acc.full(), "contig");
    }

    #[test]
    fn test_parse_simple_accession_numeric() {
        // Purely numeric chromosome
        let (remaining, acc) = parse_accession("1:g.123").unwrap();
        assert_eq!(remaining, ":g.123");
        assert_eq!(&*acc.prefix, "1");
        assert_eq!(acc.full(), "1");
    }

    #[test]
    fn test_parse_simple_accession_versioned() {
        // Simple accession with version
        let (remaining, acc) = parse_accession("chr1.2:g.123").unwrap();
        assert_eq!(remaining, ":g.123");
        assert_eq!(&*acc.prefix, "chr1");
        assert_eq!(acc.version, Some(2));
        assert_eq!(acc.full(), "chr1.2");
    }

    #[test]
    fn test_parse_simple_accession_hla_style() {
        // HLA-style accession with internal colons
        let (remaining, acc) = parse_accession("HLA-A*01:01:p.Arg100").unwrap();
        assert_eq!(remaining, ":p.Arg100");
        assert_eq!(&*acc.prefix, "HLA-A*01:01");
        assert_eq!(acc.full(), "HLA-A*01:01");
    }

    #[test]
    fn test_parse_simple_accession_all_types() {
        // Test all HGVS type prefixes
        for type_prefix in ["c.", "g.", "n.", "p.", "r.", "m.", "o."] {
            let input = format!("chr1:{type_prefix}123");
            let (remaining, acc) = parse_accession(&input).unwrap();
            assert_eq!(remaining, format!(":{type_prefix}123"));
            assert_eq!(&*acc.prefix, "chr1");
        }
    }

    #[test]
    fn test_parse_simple_accession_special_chars() {
        // SAM-compatible special characters (no underscore to avoid matching RefSeq pattern)
        let (remaining, acc) = parse_accession("scaffold#1:g.123").unwrap();
        assert_eq!(remaining, ":g.123");
        assert_eq!(&*acc.prefix, "scaffold#1");

        // Pipe character (common in NCBI FASTA headers)
        let (remaining, acc) = parse_accession("gi|12345|ref:g.123").unwrap();
        assert_eq!(remaining, ":g.123");
        assert_eq!(&*acc.prefix, "gi|12345|ref");
    }

    #[test]
    fn test_parse_simple_accession_invalid_start() {
        // Cannot start with * or =
        assert!(parse_accession("*chr1:g.123").is_err());
        assert!(parse_accession("=chr1:g.123").is_err());
    }

    #[test]
    fn test_parse_simple_accession_refseq_still_works() {
        // Ensure RefSeq-style accessions are still parsed by parse_standard_accession
        let (remaining, acc) = parse_accession("NC_000001.11:g.123").unwrap();
        assert_eq!(remaining, ":g.123");
        assert_eq!(&*acc.prefix, "NC");
        assert_eq!(&*acc.number, "000001");
        assert_eq!(acc.version, Some(11));
        assert!(!acc.ensembl_style); // RefSeq uses underscore style
    }

    // =========================================================================
    // Compound reference syntax: NC_000013.11(NM_004119.3):c.…
    // =========================================================================

    #[test]
    fn test_parse_compound_ref_nc_nm() {
        // Genomic context NC with transcript NM
        let (remaining, acc) =
            parse_accession("NC_000013.11(NM_004119.3):c.1837+2_1837+3insA").unwrap();
        assert_eq!(remaining, ":c.1837+2_1837+3insA");
        // The primary accession is the transcript (inner)
        assert_eq!(&*acc.prefix, "NM");
        assert_eq!(&*acc.number, "004119");
        assert_eq!(acc.version, Some(3));
        // Genomic context stores the outer accession
        let ctx = acc
            .genomic_context
            .as_ref()
            .expect("should have genomic context");
        assert_eq!(&*ctx.prefix, "NC");
        assert_eq!(&*ctx.number, "000013");
        assert_eq!(ctx.version, Some(11));
    }

    #[test]
    fn test_parse_compound_ref_nc_nr() {
        // Genomic context with non-coding RNA transcript
        let (remaining, acc) = parse_accession("NC_000001.11(NR_046018.2):n.100A>G").unwrap();
        assert_eq!(remaining, ":n.100A>G");
        assert_eq!(&*acc.prefix, "NR");
        assert_eq!(&*acc.number, "046018");
        assert_eq!(acc.version, Some(2));
        assert!(acc.genomic_context.is_some());
    }

    #[test]
    fn test_parse_compound_ref_nc_np() {
        // Genomic context with protein accession
        let (remaining, acc) = parse_accession("NC_000013.11(NP_004110.2):p.Val600Glu").unwrap();
        assert_eq!(remaining, ":p.Val600Glu");
        assert_eq!(&*acc.prefix, "NP");
        assert!(acc.genomic_context.is_some());
    }

    #[test]
    fn test_parse_compound_ref_ng_nm() {
        // NG (gene region) context with transcript
        let (remaining, acc) = parse_accession("NG_007400.1(NM_000088.3):c.459A>G").unwrap();
        assert_eq!(remaining, ":c.459A>G");
        assert_eq!(&*acc.prefix, "NM");
        let ctx = acc.genomic_context.as_ref().unwrap();
        assert_eq!(&*ctx.prefix, "NG");
    }

    #[test]
    fn test_parse_compound_ref_no_version_outer() {
        // Outer accession without version
        let (remaining, acc) = parse_accession("NC_000013(NM_004119.3):c.100A>G").unwrap();
        assert_eq!(remaining, ":c.100A>G");
        assert_eq!(&*acc.prefix, "NM");
        let ctx = acc.genomic_context.as_ref().unwrap();
        assert_eq!(ctx.version, None);
    }

    #[test]
    fn test_parse_compound_ref_no_version_inner() {
        // Inner accession without version
        let (remaining, acc) = parse_accession("NC_000013.11(NM_004119):c.100A>G").unwrap();
        assert_eq!(remaining, ":c.100A>G");
        assert_eq!(acc.version, None);
        assert!(acc.genomic_context.is_some());
    }

    #[test]
    fn test_parse_compound_ref_display_roundtrip() {
        // Accession Display should produce the compound format
        let (_, acc) = parse_accession("NC_000013.11(NM_004119.3):c.100A>G").unwrap();
        assert_eq!(acc.full(), "NC_000013.11(NM_004119.3)");
        assert_eq!(acc.base(), "NC_000013.11(NM_004119)");
    }

    #[test]
    fn test_parse_compound_ref_does_not_break_gene_symbol() {
        // A bare NC accession followed by a gene symbol should still work
        // NC_000013.11(FLT3):g.… — (FLT3) is a gene symbol, not a compound ref
        // This is handled at the variant parsing level, not at accession level
        let (remaining, acc) = parse_accession("NC_000013.11:g.100A>G").unwrap();
        assert_eq!(remaining, ":g.100A>G");
        assert_eq!(&*acc.prefix, "NC");
        assert!(acc.genomic_context.is_none());
    }

    #[test]
    fn test_parse_compound_ref_ensembl_inner() {
        // Genomic context with Ensembl transcript
        let (remaining, acc) = parse_accession("NC_000013.11(ENST00000241453.7):c.100A>G").unwrap();
        assert_eq!(remaining, ":c.100A>G");
        assert_eq!(&*acc.prefix, "ENST");
        assert!(acc.is_ensembl());
        assert!(acc.genomic_context.is_some());
    }

    #[test]
    fn test_parse_compound_ref_lrg_outer() {
        // LRG as outer context
        let (remaining, acc) = parse_accession("LRG_1(NM_000088.3):c.459A>G").unwrap();
        assert_eq!(remaining, ":c.459A>G");
        assert_eq!(&*acc.prefix, "NM");
        let ctx = acc.genomic_context.as_ref().unwrap();
        assert_eq!(&*ctx.prefix, "LRG");
    }

    #[test]
    fn test_parse_compound_ref_lrg_inner_transcript() {
        // NC outer + LRG transcript inner — primary is LRG.
        let (remaining, acc) = parse_accession("NC_000023.11(LRG_199t1):c.357+1G>A").unwrap();
        assert_eq!(remaining, ":c.357+1G>A");
        assert_eq!(&*acc.prefix, "LRG");
        assert_eq!(&*acc.number, "199t1");
        let ctx = acc.genomic_context.as_ref().unwrap();
        assert_eq!(&*ctx.prefix, "NC");
        assert_eq!(ctx.version, Some(11));
    }

    #[test]
    fn test_parse_compound_ref_lrg_inner_protein() {
        // NC outer + LRG protein inner.
        let (remaining, acc) = parse_accession("NC_000023.11(LRG_199p1):p.Trp24Cys").unwrap();
        assert_eq!(remaining, ":p.Trp24Cys");
        assert_eq!(&*acc.prefix, "LRG");
        assert_eq!(&*acc.number, "199p1");
        assert!(acc.genomic_context.is_some());
    }

    #[test]
    fn test_parse_compound_ref_lrg_inner_bare() {
        // NC outer + bare LRG inner (no discriminator).
        let (remaining, acc) = parse_accession("NC_000023.11(LRG_199):g.1A>G").unwrap();
        assert_eq!(remaining, ":g.1A>G");
        assert_eq!(&*acc.prefix, "LRG");
        assert_eq!(&*acc.number, "199");
    }

    #[test]
    fn test_parse_nested_compound_ref_rejected() {
        // Nested compound refs like NC_...(NG_...(NM_...)) should not be accepted
        // The inner accession should not already carry a genomic_context
        let (remaining, acc) =
            parse_accession("NC_000013.11(NG_000001.1(NM_004119.3)):c.100A>G").unwrap();
        // Should parse NC_000013.11 as a bare accession, not as a compound
        // because the inner itself is compound (NG wrapping NM) which is rejected
        assert!(
            acc.genomic_context.is_none(),
            "nested compound refs should be rejected, got: {}",
            acc.full()
        );
        assert_eq!(&*acc.prefix, "NC");
        assert!(remaining.starts_with('('));
    }

    // =========================================================================
    // Compound reference pairing validation (#963): outer must be genomic/gene.
    // =========================================================================

    #[test]
    fn test_parse_compound_ref_rejects_transcript_outer() {
        // NM_ (transcript) wrapping NG_ (gene) — the backwards RefSeq form.
        assert!(parse_accession("NM_004119.3(NG_012232.1):c.100A>G").is_err());
    }

    #[test]
    fn test_parse_compound_ref_rejects_noncoding_outer() {
        // NR_ (non-coding RNA transcript) as outer.
        assert!(parse_accession("NR_046018.2(NM_000088.3):n.100A>G").is_err());
    }

    #[test]
    fn test_parse_compound_ref_rejects_protein_outer() {
        // NP_ (protein) as outer.
        assert!(parse_accession("NP_004110.2(NM_000088.3):p.Val600Glu").is_err());
    }

    #[test]
    fn test_parse_ensembl_compound_rejects_transcript_outer() {
        // ENST (transcript) wrapping ENSG (gene) — the backwards Ensembl form.
        assert!(parse_accession("ENST00000375549.8(ENSG00000204370.13):c.100A>G").is_err());
    }

    #[test]
    fn test_parse_ensembl_compound_rejects_protein_outer() {
        // ENSP (protein) wrapping ENST (transcript).
        assert!(parse_accession("ENSP00000012345.1(ENST00000375549.8):c.100A>G").is_err());
    }

    #[test]
    fn test_parse_compound_ref_accepts_alt_assembly_genomic_outer() {
        // AC_ (alternate-assembly genomic) and NZ_ (WGS) are valid genomic outers even
        // though the shared coordinate-class oracle does not classify them — they must
        // not be falsely rejected.
        assert!(parse_accession("AC_000001.1(NM_000088.3):c.100A>G").is_ok());
        assert!(parse_accession("NZ_CP000001.1(NM_000088.3):c.100A>G").is_ok());
    }

    #[test]
    fn test_parse_compound_ref_keeps_lenient_inner() {
        // The inner is intentionally not constrained: genomic/gene outers with a
        // protein or bare-genomic inner still parse (mutalyzer emits these, and
        // ferro must parse them to re-express as the spec-correct bare form).
        assert!(parse_accession("NC_000013.11(NP_004110.2):p.Val600Glu").is_ok());
        assert!(parse_accession("NC_000023.11(LRG_199):g.1A>G").is_ok());
    }

    // =========================================================================
    // Gene selectors on non-RefSeq accessions (issue #69)
    // =========================================================================

    #[test]
    fn test_parse_simple_accession_with_gene_selector() {
        // Bare accession not matching the RefSeq XX_digits pattern should still
        // accept an optional gene/transcript selector in parentheses.
        let (remaining, acc) = parse_accession("MYSEQ(1):c.100A>G").unwrap();
        assert_eq!(remaining, "(1):c.100A>G");
        assert_eq!(&*acc.prefix, "MYSEQ");
        assert_eq!(acc.version, None);
    }

    #[test]
    fn test_parse_simple_accession_with_gene_selector_dashed() {
        let (remaining, acc) = parse_accession("MY-SEQ(GENE1):c.100A>G").unwrap();
        assert_eq!(remaining, "(GENE1):c.100A>G");
        assert_eq!(&*acc.prefix, "MY-SEQ");
    }

    #[test]
    fn test_parse_simple_accession_with_underscore_and_selector() {
        // An accession with an underscore that does not match the strict RefSeq
        // 2-letter prefix shape (e.g. MYREF_SEQ vs NM_…). Falls through to the
        // simple-accession path and must still accept a selector.
        let (remaining, acc) = parse_accession("MYREF_SEQ(1):c.100A>G").unwrap();
        assert_eq!(remaining, "(1):c.100A>G");
        assert_eq!(&*acc.prefix, "MYREF_SEQ");
    }

    #[test]
    fn test_parse_hgvs_simple_accession_with_selector_end_to_end() {
        // End-to-end via the public parser: a non-RefSeq accession with a gene
        // selector should parse, retain the bare accession, and capture the
        // selector as gene_symbol. (Display does not currently re-emit the
        // selector for any accession kind, matching existing RefSeq behavior.)
        use crate::hgvs::parser::parse_hgvs;
        use crate::hgvs::variant::HgvsVariant;
        let variant = parse_hgvs("MYREF_SEQ(1):c.100A>G").unwrap();
        let cds = match variant {
            HgvsVariant::Cds(v) => v,
            other => panic!("expected CdsVariant, got {other:?}"),
        };
        assert_eq!(&*cds.accession.prefix, "MYREF_SEQ");
        assert_eq!(cds.gene_symbol.as_deref(), Some("1"));
    }

    #[test]
    fn test_parse_hgvs_simple_accession_with_selector_protein() {
        // Outer parens are the selector; the inner :p.(...) is the predicted form.
        use crate::hgvs::parser::parse_hgvs;
        use crate::hgvs::variant::HgvsVariant;
        let variant = parse_hgvs("MYREF_SEQ(1):p.(Arg8Gln)").unwrap();
        let prot = match variant {
            HgvsVariant::Protein(v) => v,
            other => panic!("expected ProteinVariant, got {other:?}"),
        };
        assert_eq!(&*prot.accession.prefix, "MYREF_SEQ");
        assert_eq!(prot.gene_symbol.as_deref(), Some("1"));
    }
}
