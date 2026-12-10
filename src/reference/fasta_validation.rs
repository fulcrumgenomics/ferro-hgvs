//! Record-bound validation for exact FASTA reads. Backing references must remain
//! unchanged for the lifetime of a provider; cached validation is not a mutation guard.

use std::collections::HashMap;
use std::io::{BufRead, Seek, SeekFrom};
use std::path::Path;
use std::sync::{Arc, Mutex};

use once_cell::sync::OnceCell;

use crate::error::FerroError;

type RecordValidation = OnceCell<Result<(), FerroError>>;

/// Preserve provenance until the memoization decision, while exposing only hard
/// Io errors to callers. Operational failures must leave the cell retryable.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum ValidationFailure {
    Integrity(FerroError),
    Operational(FerroError),
}

impl From<ValidationFailure> for FerroError {
    fn from(failure: ValidationFailure) -> Self {
        match failure {
            ValidationFailure::Integrity(error) | ValidationFailure::Operational(error) => error,
        }
    }
}

/// Memoize successes and integrity failures once per exact indexed name. Each
/// provider binds that name to an immutable file/offset/length/layout entry; an
/// offset alone is not an identity. The map lock is released before scanning,
/// so validation of unrelated records can proceed independently.
#[derive(Default)]
pub(super) struct RecordValidationCache {
    records: Mutex<HashMap<String, Arc<RecordValidation>>>,
}

impl RecordValidationCache {
    pub(super) fn validate<F>(&self, name: &str, validate: F) -> Result<(), FerroError>
    where
        F: FnOnce() -> Result<(), ValidationFailure>,
    {
        let record = {
            let mut records = self
                .records
                .lock()
                .map_err(|_| invalid("validation lock poisoned"))?;
            if let Some(record) = records.get(name) {
                Arc::clone(record)
            } else {
                let record = Arc::new(RecordValidation::new());
                records.insert(name.to_string(), Arc::clone(&record));
                record
            }
        };
        record
            .get_or_try_init(|| match validate() {
                Ok(()) => Ok(Ok(())),
                Err(ValidationFailure::Integrity(error)) => Ok(Err(error)),
                Err(ValidationFailure::Operational(error)) => Err(error),
            })?
            .clone()
    }
}

fn invalid(reason: &str) -> ValidationFailure {
    ValidationFailure::Integrity(FerroError::Io {
        msg: format!("Invalid FASTA record/index for exact reads: {reason}"),
    })
}

pub(super) fn read_error(error: std::io::Error) -> ValidationFailure {
    ValidationFailure::Operational(FerroError::Io {
        msg: format!("Failed to validate FASTA record: {error}"),
    })
}

/// Enrich server-side/provider diagnostics without changing error classification.
pub(super) fn error_context(error: FerroError, name: &str, path: &Path) -> FerroError {
    match error {
        FerroError::Io { msg } => FerroError::Io {
            msg: format!("FASTA record '{name}' in {}: {msg}", path.display()),
        },
        other => other,
    }
}

/// Track fixed-width sequence geometry. A short or unterminated line is legal
/// only at the end; an overwide line is never compatible with the index.
#[derive(Default)]
pub(super) struct FastaRecordLayout {
    pub(super) length: u64,
    geometry: Option<(u64, u64)>,
    previous: Option<(u64, u64)>,
}

impl FastaRecordLayout {
    fn indexed(line_bases: u64, line_bytes: u64) -> Self {
        Self {
            geometry: Some((line_bases, line_bytes)),
            ..Self::default()
        }
    }

    pub(super) fn geometry(&self) -> (u64, u64) {
        self.geometry.unwrap_or((0, 0))
    }

    pub(super) fn push_line(&mut self, line: &[u8]) -> Result<(), ValidationFailure> {
        let terminated = line.ends_with(b"\n");
        let bases = if terminated {
            let bases = &line[..line.len() - 1];
            bases.strip_suffix(b"\r").unwrap_or(bases)
        } else {
            line
        };
        if bases
            .iter()
            .any(|&byte| crate::sequence::complement_base(byte).is_none())
        {
            return Err(invalid("unsupported nucleotide byte in sequence line"));
        }
        self.push_geometry(bases.len() as u64, line.len() as u64, terminated)
    }

    fn push_geometry(
        &mut self,
        bases: u64,
        bytes: u64,
        terminated: bool,
    ) -> Result<(), ValidationFailure> {
        let geometry = *self.geometry.get_or_insert((bases, bytes));
        if self.previous.is_some_and(|previous| previous != geometry) {
            return Err(invalid("short or incompatible interior sequence line"));
        }
        let terminator = geometry
            .1
            .checked_sub(geometry.0)
            .ok_or_else(|| invalid("line width"))?;
        if terminator > 2 || bases > geometry.0 || (terminated && bytes - bases != terminator) {
            return Err(invalid("incompatible sequence line width or terminator"));
        }
        self.length = self
            .length
            .checked_add(bases)
            .ok_or_else(|| invalid("record length overflow"))?;
        self.previous = Some((bases, bytes));
        Ok(())
    }
}

/// Find the start of the line ending at `end`, using bounded backwards reads.
/// This inspects the indexed header, not every preceding record in the file.
fn previous_line_start<R: BufRead + Seek>(
    reader: &mut R,
    mut end: u64,
) -> Result<u64, ValidationFailure> {
    let mut buffer = [0; 8192];
    while end > 0 {
        let start = end.saturating_sub(buffer.len() as u64);
        let length = (end - start) as usize;
        reader.seek(SeekFrom::Start(start)).map_err(read_error)?;
        reader
            .read_exact(&mut buffer[..length])
            .map_err(read_error)?;
        if let Some(index) = buffer[..length].iter().rposition(|&b| b == b'\n') {
            return Ok(start + index as u64 + 1);
        }
        end = start;
    }
    Ok(0)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum TokenState {
    Before,
    Within,
    After,
}

/// Validate every header byte as UTF-8, while comparing the first token against
/// the borrowed expected name. A split code point needs at most four bytes.
struct HeaderMatcher<'a> {
    expected: std::str::Chars<'a>,
    state: TokenState,
    utf8: [u8; 4],
    utf8_length: usize,
    utf8_width: usize,
}

impl<'a> HeaderMatcher<'a> {
    fn new(name: &'a str) -> Self {
        Self {
            expected: name.chars(),
            state: TokenState::Before,
            utf8: [0; 4],
            utf8_length: 0,
            utf8_width: 0,
        }
    }

    fn push(&mut self, byte: u8) -> Result<(), ValidationFailure> {
        if self.utf8_length == 0 {
            if byte.is_ascii() {
                return self.push_character(char::from(byte));
            }
            self.utf8_width = match byte {
                0xc2..=0xdf => 2,
                0xe0..=0xef => 3,
                0xf0..=0xf4 => 4,
                _ => return Err(invalid("header is not UTF-8")),
            };
        }
        self.utf8[self.utf8_length] = byte;
        self.utf8_length += 1;
        if self.utf8_length == self.utf8_width {
            let text = std::str::from_utf8(&self.utf8[..self.utf8_length])
                .map_err(|_| invalid("header is not UTF-8"))?;
            let character = text
                .chars()
                .next()
                .ok_or_else(|| invalid("header is not UTF-8"))?;
            self.utf8_length = 0;
            self.push_character(character)?;
        }
        Ok(())
    }

    fn push_character(&mut self, character: char) -> Result<(), ValidationFailure> {
        if character.is_whitespace() {
            if self.state == TokenState::Within {
                if !self.expected.as_str().is_empty() {
                    return Err(invalid("indexed accession does not match the FASTA header"));
                }
                self.state = TokenState::After;
            }
        } else if self.state != TokenState::After {
            self.state = TokenState::Within;
            if self.expected.next() != Some(character) {
                return Err(invalid("indexed accession does not match the FASTA header"));
            }
        }
        Ok(())
    }

    fn finish(&self) -> Result<(), ValidationFailure> {
        if self.utf8_length != 0 {
            return Err(invalid("header is not UTF-8"));
        }
        if self.state == TokenState::Before || !self.expected.as_str().is_empty() {
            return Err(invalid("indexed accession does not match the FASTA header"));
        }
        Ok(())
    }
}

fn validate_header<R: BufRead>(
    reader: &mut R,
    name: &str,
    expected_bytes: u64,
) -> Result<(), ValidationFailure> {
    let mut matcher = HeaderMatcher::new(name);
    let mut first = true;
    let mut bytes = 0u64;
    loop {
        let buffer = reader.fill_buf().map_err(read_error)?;
        if buffer.is_empty() {
            break;
        }
        let take = buffer
            .iter()
            .position(|&b| b == b'\n')
            .map_or(buffer.len(), |i| i + 1);
        let terminated = buffer[take - 1] == b'\n';
        for &byte in &buffer[..take] {
            if first {
                if byte != b'>' {
                    return Err(invalid("first-base offset does not follow a FASTA header"));
                }
                first = false;
            } else {
                matcher.push(byte)?;
            }
        }
        reader.consume(take);
        bytes = bytes
            .checked_add(take as u64)
            .ok_or_else(|| invalid("header length overflow"))?;
        if terminated {
            break;
        }
    }
    matcher.finish()?;
    if bytes != expected_bytes {
        return Err(invalid(
            "indexed offset does not match the end of the FASTA header",
        ));
    }
    Ok(())
}

/// Consume borrowed windows, retaining only line counters and a pending CR.
/// Neither an unwrapped sequence nor the next record's header is copied.
fn validate_sequence<R: BufRead>(
    reader: &mut R,
    layout: &mut FastaRecordLayout,
) -> Result<(), ValidationFailure> {
    let mut bases = 0u64;
    let mut bytes = 0u64;
    let mut pending_cr = false;
    loop {
        let buffer = reader.fill_buf().map_err(read_error)?;
        if buffer.is_empty() {
            if pending_cr {
                return Err(invalid("malformed sequence line"));
            }
            if bytes > 0 {
                layout.push_geometry(bases, bytes, false)?;
            }
            return Ok(());
        }
        let mut take = 0;
        let mut next_header = false;
        for &byte in buffer {
            if bytes == 0 && byte == b'>' {
                next_header = true;
                break;
            }
            if pending_cr && byte != b'\n' {
                return Err(invalid("malformed sequence line"));
            }
            bytes = bytes
                .checked_add(1)
                .ok_or_else(|| invalid("line length overflow"))?;
            if byte == b'\n' {
                layout.push_geometry(bases, bytes, true)?;
                bases = 0;
                bytes = 0;
                pending_cr = false;
            } else if byte == b'\r' {
                pending_cr = true;
            } else if crate::sequence::complement_base(byte).is_none() {
                return Err(invalid("unsupported nucleotide byte in sequence line"));
            } else {
                bases = bases
                    .checked_add(1)
                    .ok_or_else(|| invalid("line length overflow"))?;
            }
            take += 1;
        }
        reader.consume(take);
        if next_header {
            return Ok(());
        }
    }
}

/// Bind an indexed entry to its actual header, first base, full length and line
/// layout using bounded state over borrowed input windows. Empty records may end
/// at the next header or EOF, including an unterminated header.
pub(super) fn validate_record<R: BufRead + Seek>(
    reader: &mut R,
    name: &str,
    length: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
) -> Result<(), ValidationFailure> {
    let file_length = reader.seek(SeekFrom::End(0)).map_err(read_error)?;
    if offset == 0 || offset > file_length {
        return Err(invalid("first-base offset is outside the file"));
    }
    let terminator = line_bytes
        .checked_sub(line_bases)
        .ok_or_else(|| invalid("line width"))?;
    if terminator > 2 || (length > 0 && line_bases == 0) {
        return Err(invalid("indexed line geometry"));
    }
    reader
        .seek(SeekFrom::Start(offset - 1))
        .map_err(read_error)?;
    let mut last = [0];
    reader.read_exact(&mut last).map_err(read_error)?;
    let header_end = if last[0] == b'\n' {
        offset - 1
    } else if offset == file_length && length == 0 {
        offset
    } else {
        return Err(invalid("first-base offset does not follow a header line"));
    };
    let header_start = previous_line_start(reader, header_end)?;
    reader
        .seek(SeekFrom::Start(header_start))
        .map_err(read_error)?;
    validate_header(reader, name, offset - header_start)?;

    // No byte-to-base mapping is used for empty records; tolerate empty sequence
    // lines with either conventional zero-width FAI spelling.
    let mut layout = if length == 0 {
        FastaRecordLayout::default()
    } else {
        FastaRecordLayout::indexed(line_bases, line_bytes)
    };
    validate_sequence(reader, &mut layout)?;
    if layout.length != length {
        return Err(invalid(
            "record extent/length does not match the FASTA index",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[test]
    fn exact_sequence_validation_rejects_non_nucleotide_bytes() {
        let mut failures = Vec::new();
        for byte in [0, 1, b'X', b'Z', b'-', b'.', b'1', b' ', b'\t', 0x7f, 0xff] {
            let sequence = [b'A', byte, b'G', b'T', b'\n'];
            let mut layout = FastaRecordLayout::default();
            if layout.push_line(&sequence).is_ok() {
                failures.push(format!("auto-index accepted {byte:#04x}"));
            }
            let mut data = b">NC_000001.10\n".to_vec();
            let offset = data.len();
            data.extend_from_slice(&sequence);
            let mut reader = std::io::BufReader::with_capacity(1, std::io::Cursor::new(data));
            if validate_record(&mut reader, "NC_000001.10", 4, offset as u64, 4, 5).is_ok() {
                failures.push(format!("exact validation accepted {byte:#04x}"));
            }
        }
        assert!(failures.is_empty(), "invalid sequence bytes: {failures:?}");
    }

    #[test]
    fn exact_sequence_validation_accepts_supported_nucleotides_in_both_cases() {
        let sequence = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn\r\n";
        let length = sequence.len() as u64 - 2;
        let mut layout = FastaRecordLayout::default();
        layout.push_line(sequence).unwrap();
        assert_eq!(layout.length, length);
        let mut data = b">NC_000001.10\n".to_vec();
        let offset = data.len();
        data.extend_from_slice(sequence);
        let mut reader = std::io::BufReader::with_capacity(1, std::io::Cursor::new(data));
        validate_record(
            &mut reader,
            "NC_000001.10",
            length,
            offset as u64,
            length,
            length + 2,
        )
        .unwrap();
    }

    #[test]
    fn validation_success_is_memoized_once_across_threads() {
        let cache = RecordValidationCache::default();
        let scans = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            for _ in 0..8 {
                let cache = &cache;
                let scans = &scans;
                scope.spawn(move || {
                    cache
                        .validate("NC_000001.10", || {
                            scans.fetch_add(1, Ordering::SeqCst);
                            Ok(())
                        })
                        .unwrap();
                });
            }
        });
        assert_eq!(scans.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn validation_failures_are_memoized_and_records_are_independent() {
        let cache = RecordValidationCache::default();
        let scans = AtomicUsize::new(0);
        for _ in 0..2 {
            for name in ["NC_000001.10", "NC_000001.11"] {
                assert!(matches!(
                    cache.validate(name, || {
                        scans.fetch_add(1, Ordering::SeqCst);
                        Err(invalid("sentinel"))
                    }),
                    Err(FerroError::Io { .. })
                ));
            }
        }
        assert_eq!(scans.load(Ordering::SeqCst), 2);
    }

    #[test]
    fn validation_operational_failure_is_propagated_then_retried_and_success_memoized() {
        let cache = RecordValidationCache::default();
        let attempts = AtomicUsize::new(0);
        let operational = read_error(std::io::Error::other("injected descriptor exhaustion"));
        let first = cache.validate("NC_000001.10", || {
            attempts.fetch_add(1, Ordering::SeqCst);
            Err(operational.clone())
        });
        assert_eq!(first, Err(FerroError::from(operational)));

        let retry = cache.validate("NC_000001.10", || {
            attempts.fetch_add(1, Ordering::SeqCst);
            Ok(())
        });
        assert_eq!(
            retry,
            Ok(()),
            "an operational failure must not poison the record"
        );
        assert_eq!(attempts.load(Ordering::SeqCst), 2);
        assert_eq!(
            cache.validate("NC_000001.10", || {
                attempts.fetch_add(1, Ordering::SeqCst);
                Err(invalid("successful validation must already be memoized"))
            }),
            Ok(())
        );
        assert_eq!(attempts.load(Ordering::SeqCst), 2);
    }

    #[test]
    fn validation_deterministic_failure_is_memoized_once_across_threads() {
        let cache = RecordValidationCache::default();
        let scans = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            for _ in 0..8 {
                let cache = &cache;
                let scans = &scans;
                scope.spawn(move || {
                    let result = cache.validate("NC_000001.10", || {
                        scans.fetch_add(1, Ordering::SeqCst);
                        Err(invalid("deterministic corrupt layout"))
                    });
                    assert!(matches!(result, Err(FerroError::Io { .. })));
                });
            }
        });
        assert_eq!(scans.load(Ordering::SeqCst), 1);
    }

    /// Observe buffers supplied by the validator, not the generated input or a
    /// process-global allocator. Borrowed fill_buf windows do not allocate copies.
    struct ValidationBufferProbe<'a> {
        inner: std::io::Cursor<&'a [u8]>,
        maximum_buffer: usize,
    }

    impl std::io::Read for ValidationBufferProbe<'_> {
        fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
            self.maximum_buffer = self.maximum_buffer.max(buffer.len());
            std::io::Read::read(&mut self.inner, buffer)
        }

        fn read_to_end(&mut self, buffer: &mut Vec<u8>) -> std::io::Result<usize> {
            let result = std::io::Read::read_to_end(&mut self.inner, buffer);
            self.maximum_buffer = self.maximum_buffer.max(buffer.capacity());
            result
        }

        fn read_to_string(&mut self, buffer: &mut String) -> std::io::Result<usize> {
            let result = std::io::Read::read_to_string(&mut self.inner, buffer);
            self.maximum_buffer = self.maximum_buffer.max(buffer.capacity());
            result
        }
    }

    impl std::io::BufRead for ValidationBufferProbe<'_> {
        fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
            std::io::BufRead::fill_buf(&mut self.inner)
        }

        fn consume(&mut self, amount: usize) {
            std::io::BufRead::consume(&mut self.inner, amount);
        }

        fn read_until(&mut self, byte: u8, buffer: &mut Vec<u8>) -> std::io::Result<usize> {
            let result = std::io::BufRead::read_until(&mut self.inner, byte, buffer);
            self.maximum_buffer = self.maximum_buffer.max(buffer.capacity());
            result
        }

        fn read_line(&mut self, buffer: &mut String) -> std::io::Result<usize> {
            let result = std::io::BufRead::read_line(&mut self.inner, buffer);
            self.maximum_buffer = self.maximum_buffer.max(buffer.capacity());
            result
        }
    }

    impl std::io::Seek for ValidationBufferProbe<'_> {
        fn seek(&mut self, position: std::io::SeekFrom) -> std::io::Result<u64> {
            std::io::Seek::seek(&mut self.inner, position)
        }
    }

    #[test]
    fn validation_of_unwrapped_records_uses_bounded_owned_buffers() {
        const BUFFER_BUDGET: usize = 64 * 1024;
        for length in [4096, 1024 * 1024] {
            for newline in ["\n", "\r\n"] {
                for trailing in [false, true] {
                    let mut data = format!(">NC_000001.10 description{newline}").into_bytes();
                    let offset = data.len();
                    data.resize(offset + length, b'A');
                    if trailing {
                        data.extend_from_slice(newline.as_bytes());
                    }
                    let mut reader = ValidationBufferProbe {
                        inner: std::io::Cursor::new(data.as_slice()),
                        maximum_buffer: 0,
                    };
                    validate_record(
                        &mut reader,
                        "NC_000001.10",
                        length as u64,
                        offset as u64,
                        length as u64,
                        (length + if trailing { newline.len() } else { 0 }) as u64,
                    )
                    .unwrap();
                    assert!(
                        reader.maximum_buffer <= BUFFER_BUDGET,
                        "validator uses {} buffer bytes for {length} unwrapped bases; budget is {BUFFER_BUDGET}",
                        reader.maximum_buffer
                    );
                }
            }
        }
    }

    #[test]
    fn validation_of_large_description_headers_uses_bounded_owned_buffers() {
        const BUFFER_BUDGET: usize = 64 * 1024;
        for newline in ["\n", "\r\n"] {
            for (empty, terminated_header) in [(false, true), (true, true), (true, false)] {
                let mut data = b">NC_000001.10 ".to_vec();
                data.resize(data.len() + 1024 * 1024, b'x');
                if terminated_header {
                    data.extend_from_slice(newline.as_bytes());
                }
                let offset = data.len();
                if !empty {
                    data.extend_from_slice(b"ACGT");
                }
                let length = if empty { 0 } else { 4 };
                let mut reader = ValidationBufferProbe {
                    inner: std::io::Cursor::new(data.as_slice()),
                    maximum_buffer: 0,
                };
                validate_record(
                    &mut reader,
                    "NC_000001.10",
                    length,
                    offset as u64,
                    length,
                    length,
                )
                .unwrap();
                assert!(
                    reader.maximum_buffer <= BUFFER_BUDGET,
                    "description header requires {} buffer bytes; budget is {BUFFER_BUDGET}",
                    reader.maximum_buffer
                );
            }
        }
    }

    #[test]
    fn validation_of_large_raw_header_tokens_uses_bounded_owned_buffers() {
        const BUFFER_BUDGET: usize = 64 * 1024;
        let mut name = String::from("NC_");
        name.extend(std::iter::repeat_n('0', 1024 * 1024));
        let mut data = format!(">{name} description\n").into_bytes();
        let offset = data.len();
        data.extend_from_slice(b"ACGT\n");
        let mut reader = ValidationBufferProbe {
            inner: std::io::Cursor::new(data.as_slice()),
            maximum_buffer: 0,
        };
        validate_record(&mut reader, &name, 4, offset as u64, 4, 5).unwrap();
        assert!(
            reader.maximum_buffer <= BUFFER_BUDGET,
            "raw header token requires {} buffer bytes; budget is {BUFFER_BUDGET}",
            reader.maximum_buffer
        );
    }

    #[test]
    fn validation_streaming_header_matching_preserves_raw_token_and_offset_semantics() {
        for (header, expected) in [
            (">NC_000001.10 description\n", true),
            (">NC_000001.10\u{2003}description\r\n", true),
            (">NC_000001.10extra NC_000001.10\n", false),
            (">other NC_000001.10\n", false),
            (" >NC_000001.10\n", false),
        ] {
            let mut data = header.as_bytes().to_vec();
            let offset = data.len();
            data.extend_from_slice(b"ACGT\r\n");
            // Split UTF-8 whitespace and CRLF across reader windows deliberately.
            let mut reader = std::io::BufReader::with_capacity(1, std::io::Cursor::new(&data));
            let result = validate_record(&mut reader, "NC_000001.10", 4, offset as u64, 4, 6);
            if expected {
                assert_eq!(result, Ok(()), "header={header:?}");
                assert!(matches!(
                    validate_record(&mut reader, "NC_000001.10", 4, offset as u64 + 1, 4, 6),
                    Err(ValidationFailure::Integrity(FerroError::Io { .. }))
                ));
            } else {
                assert!(
                    matches!(
                        result,
                        Err(ValidationFailure::Integrity(FerroError::Io { .. }))
                    ),
                    "header={header:?}"
                );
            }
        }
        let data = b">NC_000001.10 \xff\nACGT\n";
        let offset = data.iter().position(|&b| b == b'\n').unwrap() + 1;
        let mut reader = std::io::BufReader::with_capacity(1, std::io::Cursor::new(data));
        assert!(matches!(
            validate_record(&mut reader, "NC_000001.10", 4, offset as u64, 4, 5),
            Err(ValidationFailure::Integrity(FerroError::Io { .. }))
        ));
    }

    #[test]
    fn validation_truncated_record_is_a_memoized_hard_integrity_failure() {
        let data = b">NC_000001.10\nAC";
        let offset = data.iter().position(|&b| b == b'\n').unwrap() + 1;
        let cache = RecordValidationCache::default();
        let scans = AtomicUsize::new(0);
        for _ in 0..2 {
            let result = cache.validate("NC_000001.10", || {
                scans.fetch_add(1, Ordering::SeqCst);
                validate_record(
                    &mut std::io::Cursor::new(data),
                    "NC_000001.10",
                    4,
                    offset as u64,
                    4,
                    5,
                )
            });
            assert!(matches!(result, Err(FerroError::Io { .. })));
        }
        assert_eq!(scans.load(Ordering::SeqCst), 1);
    }
}
