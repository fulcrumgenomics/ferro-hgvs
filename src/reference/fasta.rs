//! FASTA reference sequence provider
//!
//! This module provides functionality to load and query reference sequences
//! from FASTA files.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::FerroError;
#[cfg(feature = "mmap")]
use crate::hgvs::accession_identity::{
    accession_base, accession_version_sort_key, AccessionIdentity,
};
use crate::reference::fasta_validation::{
    error_context, read_error, validate_record, FastaRecordLayout, RecordValidationCache,
};
use crate::reference::provider::ReferenceProvider;
use crate::reference::transcript::Transcript;

/// Index entry for a sequence in a FASTA file
#[derive(Debug, Clone)]
struct FastaIndexEntry {
    /// Sequence name
    name: String,
    /// Length of the sequence
    length: u64,
    /// Byte offset to the start of sequence data
    offset: u64,
    /// Number of bases per line
    line_bases: u64,
    /// Number of bytes per line (including newline)
    line_bytes: u64,
}

/// FASTA-based reference sequence provider
///
/// Provides efficient random access to sequences in a FASTA file
/// using an index (either .fai file or built on the fly).
///
/// Exact reads validate complete records lazily and memoize integrity outcomes.
/// Backing FASTA/index files must remain unchanged for the provider's lifetime.
pub struct FastaProvider {
    /// Path to the FASTA file
    path: PathBuf,
    /// Index of sequences
    index: HashMap<String, FastaIndexEntry>,
    /// Chromosome name aliases (for mapping between different naming conventions)
    aliases: HashMap<String, String>,
    /// Transcript data (if loaded)
    transcripts: HashMap<String, Arc<Transcript>>,
    /// Exact-read validation assumes the backing reference remains unchanged.
    exact_validation: RecordValidationCache,
}

impl FastaProvider {
    /// Create a new FASTA provider from a file path
    ///
    /// Will look for an accompanying .fai index file. If not found,
    /// will build an index by scanning the FASTA file.
    ///
    /// # Errors
    ///
    /// Returns an error if:
    /// - The file cannot be opened
    /// - The file is gzip-compressed (not supported)
    /// - The file format is invalid
    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self, FerroError> {
        let path = path.as_ref().to_path_buf();

        // Check for gzip compression
        if is_gzip_file(&path)? {
            return Err(FerroError::Io {
                msg: format!(
                    "FASTA file appears to be gzip-compressed: {}. \
                     Please decompress the file first (e.g., 'gunzip {}' or 'bgzip -d {}').",
                    path.display(),
                    path.display(),
                    path.display()
                ),
            });
        }

        // Try to load .fai index
        let fai_path = path.with_extension("fa.fai");
        let index = if fai_path.exists() {
            load_fai_index(&fai_path)?
        } else {
            let fai_path = PathBuf::from(format!("{}.fai", path.display()));
            if fai_path.exists() {
                load_fai_index(&fai_path)?
            } else {
                // Build index by scanning file
                build_fasta_index(&path)?
            }
        };

        Ok(Self {
            path,
            index,
            aliases: build_default_aliases(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        })
    }

    /// Add a chromosome alias
    pub fn add_alias(&mut self, alias: &str, canonical: &str) {
        self.aliases
            .insert(alias.to_string(), canonical.to_string());
    }

    /// Resolve a sequence name to its canonical form
    fn resolve_name(&self, name: &str) -> String {
        // First try direct lookup
        if self.index.contains_key(name) {
            return name.to_string();
        }

        // Try alias
        if let Some(canonical) = self.aliases.get(name) {
            if self.index.contains_key(canonical) {
                return canonical.clone();
            }
        }

        // Try adding/removing "chr" prefix
        let alt_name = if name.starts_with("chr") {
            name.strip_prefix("chr").unwrap().to_string()
        } else {
            format!("chr{}", name)
        };

        if self.index.contains_key(&alt_name) {
            return alt_name;
        }

        // Return original if no match found
        name.to_string()
    }

    /// Get a sequence region from the FASTA file
    fn get_fasta_sequence(&self, name: &str, start: u64, end: u64) -> Result<String, FerroError> {
        let resolved_name = self.resolve_name(name);
        let entry =
            self.index
                .get(&resolved_name)
                .ok_or_else(|| FerroError::ReferenceNotFound {
                    id: name.to_string(),
                })?;

        // Validate coordinates
        if start >= entry.length {
            return Err(FerroError::InvalidCoordinates {
                msg: format!(
                    "Start position {} exceeds sequence length {} for {}",
                    start, entry.length, name
                ),
            });
        }

        let actual_end = end.min(entry.length);
        if start >= actual_end {
            return Ok(String::new());
        }

        // Validate index entry to prevent divide by zero
        if entry.line_bases == 0 || entry.line_bytes == 0 {
            return Err(FerroError::Io {
                msg: format!(
                    "Invalid FASTA index entry for '{}': line_bases={}, line_bytes={} (must be > 0)",
                    name, entry.line_bases, entry.line_bytes
                ),
            });
        }

        // Calculate file position
        let line_start = start / entry.line_bases;
        let byte_offset = start % entry.line_bases;
        let file_offset = entry.offset + line_start * entry.line_bytes + byte_offset;

        // Calculate how many bytes we need to read
        let seq_len = actual_end - start;
        let num_lines = (seq_len + byte_offset).div_ceil(entry.line_bases);
        let bytes_to_read = seq_len + num_lines; // Extra for newlines

        // Read from file
        let mut file = File::open(&self.path).map_err(|e| FerroError::Io {
            msg: format!("Failed to open FASTA file: {}", e),
        })?;

        file.seek(SeekFrom::Start(file_offset))
            .map_err(|e| FerroError::Io {
                msg: format!("Failed to seek in FASTA file: {}", e),
            })?;

        let mut buffer = vec![0u8; bytes_to_read as usize];
        file.read_exact(&mut buffer).map_err(|e| FerroError::Io {
            msg: format!("Failed to read from FASTA file: {}", e),
        })?;

        // Filter out newlines and take exact length
        let sequence: String = buffer
            .iter()
            .filter(|&&b| b != b'\n' && b != b'\r')
            .take(seq_len as usize)
            .map(|&b| b as char)
            .collect();

        Ok(sequence.to_uppercase())
    }

    /// Get the length of a sequence
    pub fn sequence_length(&self, name: &str) -> Option<u64> {
        let resolved_name = self.resolve_name(name);
        self.index.get(&resolved_name).map(|e| e.length)
    }

    /// Check if a sequence exists
    pub fn has_sequence(&self, name: &str) -> bool {
        let resolved_name = self.resolve_name(name);
        self.index.contains_key(&resolved_name)
    }

    /// Get all sequence names
    pub fn sequence_names(&self) -> impl Iterator<Item = &String> {
        self.index.keys()
    }

    /// Add a transcript to the provider
    pub fn add_transcript(&mut self, transcript: Transcript) {
        self.transcripts
            .insert(transcript.id.clone(), Arc::new(transcript));
    }

    /// True when `id` is declared as a chromosome/contig name — either
    /// resolves against the FASTA `.fai` index (directly or via an alias
    /// chain) or appears as the `chromosome` field on a registered
    /// transcript. Used by `get_sequence` to disambiguate genomic
    /// lookups from transcript-id lookups when the two namespaces
    /// collide (e.g. a transcript whose id is `chrN`; see #315).
    fn is_known_contig(&self, id: &str) -> bool {
        let resolved = self.resolve_name(id);
        if self.index.contains_key(&resolved) {
            return true;
        }
        self.transcripts
            .values()
            .any(|tx| tx.chromosome.as_deref() == Some(id))
    }
}

impl ReferenceProvider for FastaProvider {
    fn get_genomic_sequence_exact(
        &self,
        accession: &str,
        start: u64,
        end: u64,
    ) -> Result<String, FerroError> {
        let entry =
            self.index
                .get(accession)
                .ok_or_else(|| FerroError::GenomicReferenceNotAvailable {
                    contig: accession.to_string(),
                    start,
                    end,
                })?;
        let contextual = |error| error_context(error, accession, &self.path);
        let io_error = |error: std::io::Error| {
            contextual(FerroError::Io {
                msg: error.to_string(),
            })
        };
        self.exact_validation
            .validate(accession, || {
                let file = File::open(&self.path).map_err(read_error)?;
                validate_record(
                    &mut BufReader::new(file),
                    accession,
                    entry.length,
                    entry.offset,
                    entry.line_bases,
                    entry.line_bytes,
                )
            })
            .map_err(contextual)?;
        crate::reference::provider::validate_exact_genomic_range(
            accession,
            start,
            end,
            entry.length,
        )?;
        if start == end {
            return Ok(String::new());
        }
        let file_length = std::fs::metadata(&self.path).map_err(io_error)?.len();
        let (file_offset, bytes_to_read) = crate::reference::provider::exact_fasta_byte_span(
            start,
            end,
            entry.offset,
            entry.line_bases,
            entry.line_bytes,
            file_length,
        )
        .map_err(contextual)?;
        let mut file = File::open(&self.path).map_err(io_error)?;
        file.seek(SeekFrom::Start(file_offset)).map_err(io_error)?;
        let mut buffer = vec![0; bytes_to_read];
        file.read_exact(&mut buffer).map_err(io_error)?;
        let sequence = buffer
            .into_iter()
            .filter(|&base| base != b'\n' && base != b'\r')
            .map(|base| char::from(base.to_ascii_uppercase()))
            .collect();
        crate::reference::provider::check_exact_genomic_read(sequence, end - start)
            .map_err(contextual)
    }

    fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
        self.transcripts
            .get(id)
            .map(Arc::clone)
            .ok_or_else(|| FerroError::ReferenceNotFound { id: id.to_string() })
    }

    fn get_sequence_length(&self, id: &str) -> Result<u64, FerroError> {
        // On miss, retry with any trailing `.<digits>` accession-version
        // suffix stripped so versioned RefSeq accessions (e.g. `NC_012920.1`)
        // resolve via the unversioned alias (`NC_012920 -> chrM`).
        self.sequence_length(id)
            .or_else(|| strip_accession_version(id).and_then(|base| self.sequence_length(base)))
            .ok_or_else(|| FerroError::ReferenceNotFound { id: id.to_string() })
    }

    fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
        // If the requested id is registered as a contig — either present
        // in the FASTA index (directly or via an alias) or referenced as
        // the `chromosome` field on a registered transcript — resolve it
        // strictly against the FASTA path. Without this dispatch, a
        // transcript whose id happens to match a contig name would
        // short-circuit the lookup and silently interpret genomic
        // coordinates as transcript-relative indices (#315 / #311).
        if self.is_known_contig(id) {
            return self.get_fasta_sequence(id, start, end);
        }

        // First try as transcript ID. Only return a hit when the transcript
        // has cached sequence bases; coordinate-only transcripts fall through
        // to the FASTA index lookup below.
        if let Some(transcript) = self.transcripts.get(id) {
            if let Some(seq) = transcript.sequence.as_deref() {
                let start_idx = start as usize;
                let end_idx = end as usize;
                if start_idx <= end_idx && end_idx <= seq.len() {
                    return Ok(seq[start_idx..end_idx].to_string());
                } else if start_idx > end_idx {
                    return Err(FerroError::InvalidCoordinates {
                        msg: format!(
                            "Invalid range {}-{} for transcript {} (start must be <= end)",
                            start, end, id
                        ),
                    });
                }
            }
        }

        // Try as chromosome/contig name
        self.get_fasta_sequence(id, start, end)
    }
}

/// Load a FASTA index (.fai) file
fn load_fai_index<P: AsRef<Path>>(path: P) -> Result<HashMap<String, FastaIndexEntry>, FerroError> {
    let file = File::open(path.as_ref()).map_err(|e| FerroError::Io {
        msg: format!("Failed to open FAI file: {}", e),
    })?;
    let reader = BufReader::new(file);

    let mut index = HashMap::new();

    for line in reader.lines() {
        let line = line.map_err(|e| FerroError::Io {
            msg: format!("Failed to read FAI line: {}", e),
        })?;

        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 5 {
            return Err(FerroError::Io {
                msg: format!(
                    "Invalid FAI row for sequence '{}' in {}: expected at least 5 tab-separated fields, found {}",
                    fields[0], path.as_ref().display(), fields.len()
                ),
            });
        }

        // Parse index values with proper error handling instead of silent defaults
        let name = fields[0].to_string();
        let length: u64 = fields[1].parse().map_err(|_| FerroError::Io {
            msg: format!(
                "Invalid length '{}' in FAI for sequence '{}'",
                fields[1], name
            ),
        })?;
        let offset: u64 = fields[2].parse().map_err(|_| FerroError::Io {
            msg: format!(
                "Invalid offset '{}' in FAI for sequence '{}'",
                fields[2], name
            ),
        })?;
        let line_bases: u64 = fields[3].parse().map_err(|_| FerroError::Io {
            msg: format!(
                "Invalid line_bases '{}' in FAI for sequence '{}'",
                fields[3], name
            ),
        })?;
        let line_bytes: u64 = fields[4].parse().map_err(|_| FerroError::Io {
            msg: format!(
                "Invalid line_bytes '{}' in FAI for sequence '{}'",
                fields[4], name
            ),
        })?;

        // Empty records have no sequence lines and need no nonzero line width.
        if length > 0 && (line_bases == 0 || line_bytes == 0) {
            return Err(FerroError::Io {
                msg: format!(
                    "Invalid FAI entry for '{}': line_bases={}, line_bytes={} (must be > 0)",
                    name, line_bases, line_bytes
                ),
            });
        }

        let entry = FastaIndexEntry {
            name: name.clone(),
            length,
            offset,
            line_bases,
            line_bytes,
        };

        index.insert(name, entry);
    }

    Ok(index)
}

/// Build a FASTA index by scanning the file
fn build_fasta_index<P: AsRef<Path>>(
    path: P,
) -> Result<HashMap<String, FastaIndexEntry>, FerroError> {
    let file = File::open(path.as_ref()).map_err(|e| FerroError::Io {
        msg: format!("Failed to open FASTA file: {}", e),
    })?;
    let mut reader = BufReader::new(file);

    let mut index = HashMap::new();
    let mut current_entry: Option<FastaIndexEntry> = None;
    let mut byte_position = 0u64;
    let mut layout = FastaRecordLayout::default();

    let mut line = String::new();
    loop {
        line.clear();
        let bytes_read = reader.read_line(&mut line).map_err(|error| {
            error_context(
                read_error(error).into(),
                current_entry
                    .as_ref()
                    .map_or("<header>", |entry| entry.name.as_str()),
                path.as_ref(),
            )
        })?;

        if bytes_read == 0 {
            break;
        }

        byte_position += bytes_read as u64;

        if let Some(header) = line.strip_prefix('>') {
            // Save previous entry
            if let Some(entry) = current_entry.take() {
                index.insert(entry.name.clone(), entry);
            }

            // Start new entry
            let name = header.split_whitespace().next().unwrap_or("").to_string();
            current_entry = Some(FastaIndexEntry {
                name,
                length: 0,
                offset: byte_position,
                line_bases: 0,
                line_bytes: 0,
            });
            layout = FastaRecordLayout::default();
        } else if let Some(ref mut entry) = current_entry {
            layout
                .push_line(line.as_bytes())
                .map_err(|error| error_context(error.into(), &entry.name, path.as_ref()))?;
            entry.length = layout.length;
            (entry.line_bases, entry.line_bytes) = layout.geometry();
        }
    }

    // Save last entry
    if let Some(entry) = current_entry {
        index.insert(entry.name.clone(), entry);
    }

    Ok(index)
}

/// Check if a file is gzip-compressed by reading its magic bytes
///
/// Gzip files start with the magic bytes 0x1f 0x8b
fn is_gzip_file<P: AsRef<Path>>(path: P) -> Result<bool, FerroError> {
    let mut file = File::open(path.as_ref()).map_err(|e| FerroError::Io {
        msg: format!("Failed to open file: {}", e),
    })?;

    let mut magic = [0u8; 2];
    match file.read_exact(&mut magic) {
        Ok(()) => Ok(magic == [0x1f, 0x8b]),
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
            // File is too small to be gzipped
            Ok(false)
        }
        Err(e) => Err(FerroError::Io {
            msg: format!("Failed to read file: {}", e),
        }),
    }
}

/// Strip a trailing `.<digits>` accession-version suffix, if present.
///
/// Returns the base accession for inputs like `NC_012920.1` (-> `NC_012920`)
/// so a versioned RefSeq accession can fall back to the unversioned alias
/// table. Returns `None` when the input has no `.` or has non-digit
/// characters after the last `.`, so regular sequence names like `chr1.foo`
/// are left untouched.
fn strip_accession_version(name: &str) -> Option<&str> {
    let (base, ver) = name.rsplit_once('.')?;
    if ver.is_empty() || !ver.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    Some(base)
}

/// Build default chromosome aliases
fn build_default_aliases() -> HashMap<String, String> {
    let mut aliases = HashMap::new();

    // RefSeq to UCSC/bare chromosome names
    let refseq_chroms = [
        ("NC_000001", "chr1", "1"),
        ("NC_000002", "chr2", "2"),
        ("NC_000003", "chr3", "3"),
        ("NC_000004", "chr4", "4"),
        ("NC_000005", "chr5", "5"),
        ("NC_000006", "chr6", "6"),
        ("NC_000007", "chr7", "7"),
        ("NC_000008", "chr8", "8"),
        ("NC_000009", "chr9", "9"),
        ("NC_000010", "chr10", "10"),
        ("NC_000011", "chr11", "11"),
        ("NC_000012", "chr12", "12"),
        ("NC_000013", "chr13", "13"),
        ("NC_000014", "chr14", "14"),
        ("NC_000015", "chr15", "15"),
        ("NC_000016", "chr16", "16"),
        ("NC_000017", "chr17", "17"),
        ("NC_000018", "chr18", "18"),
        ("NC_000019", "chr19", "19"),
        ("NC_000020", "chr20", "20"),
        ("NC_000021", "chr21", "21"),
        ("NC_000022", "chr22", "22"),
        ("NC_000023", "chrX", "X"),
        ("NC_000024", "chrY", "Y"),
        ("NC_012920", "chrM", "MT"),
    ];

    for (refseq, ucsc, bare) in &refseq_chroms {
        // Map various formats to each other
        aliases.insert(refseq.to_string(), ucsc.to_string());
        aliases.insert(bare.to_string(), ucsc.to_string());
    }

    aliases
}

/// Cached FASTA provider that wraps FastaProvider with an LRU cache
///
/// This wrapper adds caching for sequence lookups to avoid repeated
/// disk I/O for frequently accessed regions.
///
/// # Example
///
/// ```ignore
/// use ferro_hgvs::reference::fasta::{FastaProvider, CachedFastaProvider};
///
/// let provider = FastaProvider::new("reference.fa")?;
/// let cached = CachedFastaProvider::new(provider, 1000);
/// let seq = cached.get_sequence("chr1", 0, 100)?;
/// ```
pub struct CachedFastaProvider {
    /// Underlying FASTA provider
    inner: FastaProvider,
    /// LRU cache for sequence regions: (name, start, end) -> sequence
    cache: crate::cache::LruCache<(String, u64, u64), String>,
}

impl CachedFastaProvider {
    /// Create a new cached FASTA provider
    ///
    /// # Arguments
    ///
    /// * `inner` - The underlying FastaProvider
    /// * `cache_capacity` - Maximum number of sequence regions to cache
    pub fn new(inner: FastaProvider, cache_capacity: usize) -> Self {
        Self {
            inner,
            cache: crate::cache::LruCache::new(cache_capacity),
        }
    }

    /// Create a new cached FASTA provider from a file path
    ///
    /// Uses a default cache capacity of 1000 regions.
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self, FerroError> {
        Self::from_path_with_capacity(path, 1000)
    }

    /// Create a new cached FASTA provider from a file path with custom cache capacity
    pub fn from_path_with_capacity<P: AsRef<Path>>(
        path: P,
        cache_capacity: usize,
    ) -> Result<Self, FerroError> {
        let inner = FastaProvider::new(path)?;
        Ok(Self::new(inner, cache_capacity))
    }

    /// Get cache statistics
    pub fn cache_stats(&self) -> crate::cache::CacheStats {
        self.cache.stats()
    }

    /// Clear the cache
    pub fn clear_cache(&self) {
        self.cache.clear();
    }

    /// Get the underlying provider (for transcript operations)
    pub fn inner(&self) -> &FastaProvider {
        &self.inner
    }

    /// Get mutable access to the underlying provider
    pub fn inner_mut(&mut self) -> &mut FastaProvider {
        &mut self.inner
    }

    /// Add a transcript to the underlying provider
    pub fn add_transcript(&mut self, transcript: Transcript) {
        self.inner.add_transcript(transcript);
    }

    /// Check if a sequence exists
    pub fn has_sequence(&self, name: &str) -> bool {
        self.inner.has_sequence(name)
    }

    /// Get the length of a sequence
    pub fn sequence_length(&self, name: &str) -> Option<u64> {
        self.inner.sequence_length(name)
    }

    /// Get all sequence names
    pub fn sequence_names(&self) -> impl Iterator<Item = &String> {
        self.inner.sequence_names()
    }
}

impl ReferenceProvider for CachedFastaProvider {
    fn get_genomic_sequence_exact(
        &self,
        accession: &str,
        start: u64,
        end: u64,
    ) -> Result<String, FerroError> {
        // The generic cache may contain alias-resolved entries; never reuse it
        // for an exact read, even when the string key is identical.
        self.inner.get_genomic_sequence_exact(accession, start, end)
    }

    fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
        self.inner.get_transcript(id)
    }

    fn has_transcript_version_exact(&self, id: &str) -> bool {
        // Delegate to the inner provider so the protein version-exact gate
        // (#505) reflects the underlying verdict rather than the trait default
        // `true`. Inert today (the inner `FastaProvider` keeps the default),
        // but forwarding here prevents a silently-dropped gate if it ever
        // gains the override.
        self.inner.has_transcript_version_exact(id)
    }

    fn has_deposited_transcript_sequence(&self, id: &str) -> bool {
        self.inner.has_deposited_transcript_sequence(id)
    }

    fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
        // Create cache key
        let key = (id.to_string(), start, end);

        // Check cache first
        if let Some(cached) = self.cache.get(&key) {
            return Ok(cached);
        }

        // Cache miss - fetch from underlying provider
        let sequence = self.inner.get_sequence(id, start, end)?;

        // Store in cache
        self.cache.insert(key, sequence.clone());

        Ok(sequence)
    }

    fn get_sequence_length(&self, id: &str) -> Result<u64, FerroError> {
        // Same versioned-accession fallback as the underlying FastaProvider:
        // `NC_012920.1` should resolve via the unversioned `NC_012920 -> chrM`
        // alias when the versioned form is not in the FAI index.
        self.sequence_length(id)
            .or_else(|| strip_accession_version(id).and_then(|base| self.sequence_length(base)))
            .ok_or_else(|| FerroError::ReferenceNotFound { id: id.to_string() })
    }
}

/// Memory-mapped FASTA provider for high-performance sequence access
///
/// Uses memory-mapped I/O for efficient access to large FASTA files.
/// The OS handles caching and paging, which is typically more efficient
/// than manual buffering for large files with many random accesses.
///
/// Exact reads validate complete records lazily and memoize integrity outcomes.
/// Backing FASTA/index files must remain unchanged for the provider's lifetime.
///
/// # Example
///
/// ```ignore
/// use ferro_hgvs::reference::fasta::MmapFastaProvider;
///
/// let provider = MmapFastaProvider::new("reference.fa")?;
/// let seq = provider.get_sequence("chr1", 0, 100)?;
/// ```
///
/// # Feature
///
/// This requires the `mmap` feature to be enabled:
/// ```toml
/// ferro-hgvs = { version = "1", features = ["mmap"] }
/// ```
#[cfg(feature = "mmap")]
pub struct MmapFastaProvider {
    /// Backing path retained for provider diagnostics, not for reopening the map.
    path: PathBuf,
    /// Memory-mapped file
    mmap: memmap2::Mmap,
    /// Index of sequences
    index: HashMap<String, FastaIndexEntry>,
    /// Chromosome name aliases
    aliases: HashMap<String, String>,
    /// Transcript data (if loaded)
    transcripts: HashMap<String, Arc<Transcript>>,
    /// Exact-read validation assumes the backing reference remains unchanged.
    exact_validation: RecordValidationCache,
}

#[cfg(feature = "mmap")]
impl MmapFastaProvider {
    /// Create a new memory-mapped FASTA provider from a file path
    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self, FerroError> {
        let path = path.as_ref();
        let file = File::open(path).map_err(|e| FerroError::Io {
            msg: format!("Failed to open FASTA file: {}", e),
        })?;

        // Create memory map
        let mmap = unsafe {
            memmap2::Mmap::map(&file).map_err(|e| FerroError::Io {
                msg: format!("Failed to memory-map FASTA file: {}", e),
            })?
        };

        // Try to load accompanying .fai index
        let fai_path = path.with_extension("fa.fai");
        let index = if fai_path.exists() {
            Self::load_fai_index(&fai_path)?
        } else {
            // Build index by scanning the memory-mapped file
            Self::build_index_from_mmap(&mmap, path)?
        };

        Ok(Self {
            path: path.to_path_buf(),
            mmap,
            index,
            aliases: build_default_aliases(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        })
    }

    /// Use the same fail-closed index parser as the file-backed provider.
    fn load_fai_index(path: &Path) -> Result<HashMap<String, FastaIndexEntry>, FerroError> {
        load_fai_index(path)
    }

    /// Build index by scanning memory-mapped FASTA data
    fn build_index_from_mmap(
        mmap: &memmap2::Mmap,
        path: &Path,
    ) -> Result<HashMap<String, FastaIndexEntry>, FerroError> {
        let mut index = HashMap::new();
        let mut current_entry: Option<FastaIndexEntry> = None;
        let mut layout = FastaRecordLayout::default();
        let mut byte_position = 0u64;
        for line in mmap[..].split_inclusive(|&b| b == b'\n') {
            byte_position += line.len() as u64;
            if let Some(header) = line.strip_prefix(b">") {
                if let Some(entry) = current_entry.take() {
                    index.insert(entry.name.clone(), entry);
                }
                let header = std::str::from_utf8(header).map_err(|_| {
                    error_context(
                        FerroError::Io {
                            msg: "Invalid UTF-8 in FASTA header".to_string(),
                        },
                        "<header>",
                        path,
                    )
                })?;
                current_entry = Some(FastaIndexEntry {
                    name: header.split_whitespace().next().unwrap_or("").to_string(),
                    length: 0,
                    offset: byte_position,
                    line_bases: 0,
                    line_bytes: 0,
                });
                layout = FastaRecordLayout::default();
            } else if let Some(ref mut entry) = current_entry {
                layout
                    .push_line(line)
                    .map_err(|error| error_context(error.into(), &entry.name, path))?;
                entry.length = layout.length;
                (entry.line_bases, entry.line_bytes) = layout.geometry();
            }
        }
        if let Some(entry) = current_entry {
            index.insert(entry.name.clone(), entry);
        }
        Ok(index)
    }

    /// Get sequence from memory-mapped data
    fn get_sequence_from_mmap(
        &self,
        entry: &FastaIndexEntry,
        start: u64,
        end: u64,
    ) -> Result<String, FerroError> {
        // `start > end` rather than `start >= end`: a zero-length range is empty,
        // not invalid, and reads no bases (#1472). The loop below is already
        // safe for it — `bytes_read < 0` never runs — and this is what the
        // indexed read a few hundred lines up already does, via its
        // `if start >= actual_end { return Ok(String::new()) }`. The two served
        // the same provider and disagreed, so an insertion resolved or not
        // depending on whether the record happened to be mmap-backed.
        if start >= entry.length || end > entry.length || start > end {
            return Err(FerroError::InvalidCoordinates {
                msg: format!(
                    "Position {}-{} out of range for {} (length {})",
                    start, end, entry.name, entry.length
                ),
            });
        }

        if entry.line_bases == 0 {
            return Err(FerroError::Io {
                msg: "FASTA index has zero bases per line for a nonempty record".to_string(),
            });
        }
        let length = end - start;
        let mut result = String::with_capacity(length as usize);

        // Calculate byte offset for start position
        let full_lines_before = start / entry.line_bases;
        let pos_in_line = start % entry.line_bases;
        let byte_offset = entry.offset + full_lines_before * entry.line_bytes + pos_in_line;

        let data = &self.mmap[..];
        let mut bytes_read = 0u64;
        let mut pos = byte_offset as usize;

        while bytes_read < length && pos < data.len() {
            let byte = data[pos];
            if byte != b'\n' && byte != b'\r' {
                result.push(byte as char);
                bytes_read += 1;
            }
            pos += 1;
        }

        Ok(result.to_uppercase())
    }

    /// Check if a sequence exists
    pub fn has_sequence(&self, name: &str) -> bool {
        // Check direct name first, then alias
        if self.index.contains_key(name) {
            return true;
        }
        if let Some(alias) = self.aliases.get(name) {
            return self.index.contains_key(alias);
        }
        false
    }

    /// Get the length of a sequence
    pub fn sequence_length(&self, name: &str) -> Option<u64> {
        // Check direct name first, then alias
        if let Some(entry) = self.index.get(name) {
            return Some(entry.length);
        }
        if let Some(alias) = self.aliases.get(name) {
            return self.index.get(alias).map(|e| e.length);
        }
        None
    }

    /// Get all sequence names
    pub fn sequence_names(&self) -> impl Iterator<Item = &String> {
        self.index.keys()
    }

    /// Add a transcript to the provider
    pub fn add_transcript(&mut self, transcript: Transcript) {
        self.transcripts
            .insert(transcript.id.clone(), Arc::new(transcript));
    }
}

#[cfg(feature = "mmap")]
impl ReferenceProvider for MmapFastaProvider {
    fn get_genomic_sequence_exact(
        &self,
        accession: &str,
        start: u64,
        end: u64,
    ) -> Result<String, FerroError> {
        let entry =
            self.index
                .get(accession)
                .ok_or_else(|| FerroError::GenomicReferenceNotAvailable {
                    contig: accession.to_string(),
                    start,
                    end,
                })?;
        let contextual = |error| error_context(error, accession, &self.path);
        self.exact_validation
            .validate(accession, || {
                validate_record(
                    &mut std::io::Cursor::new(&self.mmap[..]),
                    accession,
                    entry.length,
                    entry.offset,
                    entry.line_bases,
                    entry.line_bytes,
                )
            })
            .map_err(contextual)?;
        crate::reference::provider::validate_exact_genomic_range(
            accession,
            start,
            end,
            entry.length,
        )?;
        if start == end {
            return Ok(String::new());
        }
        crate::reference::provider::validate_exact_fasta_layout(
            start,
            end,
            entry.offset,
            entry.line_bases,
            entry.line_bytes,
            self.mmap.len() as u64,
        )
        .map_err(contextual)?;
        let sequence = self
            .get_sequence_from_mmap(entry, start, end)
            .map_err(contextual)?;
        crate::reference::provider::check_exact_genomic_read(sequence, end - start)
            .map_err(contextual)
    }

    fn get_transcript(&self, id: &str) -> Result<Arc<Transcript>, FerroError> {
        // Handle versioned and unversioned lookups
        if let Some(tx) = self.transcripts.get(id) {
            return Ok(Arc::clone(tx));
        }

        // Try without version: match stable IDs, retaining any recognized
        // PAR-Y discriminator independently of the version. A bare
        // `starts_with` would also match unrelated keys that merely share
        // a prefix (e.g. `chr1-gene.1` for a `chr1` lookup), causing a
        // genomic accession to be resolved as a transcript — see #314.
        let base_id = accession_base(id);
        let mut candidates = self
            .transcripts
            .iter()
            .filter(|(key, _)| accession_base(key) == base_id);
        let selected = if matches!(base_id, AccessionIdentity::EnsemblParY(_)) {
            candidates.max_by_key(|(key, _)| accession_version_sort_key(key))
        } else {
            candidates.next()
        };
        if let Some((_, tx)) = selected {
            return Ok(Arc::clone(tx));
        }

        Err(FerroError::ReferenceNotFound { id: id.to_string() })
    }

    fn get_sequence(&self, id: &str, start: u64, end: u64) -> Result<String, FerroError> {
        // Check direct name first, then alias
        let entry = if let Some(e) = self.index.get(id) {
            e
        } else if let Some(alias) = self.aliases.get(id) {
            self.index
                .get(alias)
                .ok_or_else(|| FerroError::ReferenceNotFound { id: id.to_string() })?
        } else {
            return Err(FerroError::ReferenceNotFound { id: id.to_string() });
        };

        self.get_sequence_from_mmap(entry, start, end)
    }

    fn get_sequence_length(&self, id: &str) -> Result<u64, FerroError> {
        // Mmap path has the same versioned-accession gap: `NC_012920.1` is
        // not in the alias table, so fall back to the unversioned alias on
        // miss.
        self.sequence_length(id)
            .or_else(|| strip_accession_version(id).and_then(|base| self.sequence_length(base)))
            .ok_or_else(|| FerroError::ReferenceNotFound { id: id.to_string() })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_build_default_aliases() {
        let aliases = build_default_aliases();
        assert_eq!(aliases.get("NC_000001"), Some(&"chr1".to_string()));
        assert_eq!(aliases.get("1"), Some(&"chr1".to_string()));
        assert_eq!(aliases.get("X"), Some(&"chrX".to_string()));
    }

    #[test]
    fn test_resolve_name_with_chr_prefix() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: {
                let mut idx = HashMap::new();
                idx.insert(
                    "chr1".to_string(),
                    FastaIndexEntry {
                        name: "chr1".to_string(),
                        length: 1000,
                        offset: 0,
                        line_bases: 50,
                        line_bytes: 51,
                    },
                );
                idx
            },
            aliases: build_default_aliases(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        // Direct match
        assert_eq!(provider.resolve_name("chr1"), "chr1");
        // Without chr prefix
        assert_eq!(provider.resolve_name("1"), "chr1");
    }

    #[test]
    fn test_fai_format() {
        // FAI format: name, length, offset, line_bases, line_bytes
        let fai_line = "chr1\t248956422\t6\t50\t51";
        let fields: Vec<&str> = fai_line.split('\t').collect();

        assert_eq!(fields[0], "chr1");
        assert_eq!(fields[1].parse::<u64>().unwrap(), 248956422);
        assert_eq!(fields[2].parse::<u64>().unwrap(), 6);
        assert_eq!(fields[3].parse::<u64>().unwrap(), 50);
        assert_eq!(fields[4].parse::<u64>().unwrap(), 51);
    }

    // ===== FastaProvider Extended Tests =====

    #[test]
    fn test_fasta_provider_add_alias() {
        let mut provider = FastaProvider {
            path: PathBuf::new(),
            index: HashMap::new(),
            aliases: HashMap::new(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        provider.add_alias("1", "chr1");
        assert_eq!(provider.aliases.get("1"), Some(&"chr1".to_string()));
    }

    #[test]
    fn test_fasta_provider_has_sequence() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: {
                let mut idx = HashMap::new();
                idx.insert(
                    "chr1".to_string(),
                    FastaIndexEntry {
                        name: "chr1".to_string(),
                        length: 1000,
                        offset: 0,
                        line_bases: 50,
                        line_bytes: 51,
                    },
                );
                idx
            },
            aliases: build_default_aliases(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        assert!(provider.has_sequence("chr1"));
        assert!(provider.has_sequence("1")); // Alias
        assert!(!provider.has_sequence("chr99"));
    }

    #[test]
    fn test_fasta_provider_sequence_length() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: {
                let mut idx = HashMap::new();
                idx.insert(
                    "chr1".to_string(),
                    FastaIndexEntry {
                        name: "chr1".to_string(),
                        length: 248956422,
                        offset: 0,
                        line_bases: 50,
                        line_bytes: 51,
                    },
                );
                idx
            },
            aliases: build_default_aliases(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        assert_eq!(provider.sequence_length("chr1"), Some(248956422));
        assert_eq!(provider.sequence_length("1"), Some(248956422)); // Alias
        assert_eq!(provider.sequence_length("chr99"), None);
    }

    #[test]
    fn test_fasta_provider_sequence_names() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: {
                let mut idx = HashMap::new();
                idx.insert(
                    "chr1".to_string(),
                    FastaIndexEntry {
                        name: "chr1".to_string(),
                        length: 1000,
                        offset: 0,
                        line_bases: 50,
                        line_bytes: 51,
                    },
                );
                idx.insert(
                    "chr2".to_string(),
                    FastaIndexEntry {
                        name: "chr2".to_string(),
                        length: 2000,
                        offset: 1000,
                        line_bases: 50,
                        line_bytes: 51,
                    },
                );
                idx
            },
            aliases: HashMap::new(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        let names: Vec<_> = provider.sequence_names().collect();
        assert_eq!(names.len(), 2);
    }

    #[test]
    fn test_fasta_provider_add_transcript() {
        use crate::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand};
        use std::sync::OnceLock;

        let mut provider = FastaProvider {
            path: PathBuf::new(),
            index: HashMap::new(),
            aliases: HashMap::new(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        let transcript = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            sequence: Some("ATGCATGCATGC".to_string()),
            cds_start: Some(1),
            cds_end: Some(12),
            exons: vec![Exon::new(1, 1, 12)],
            chromosome: None,
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        provider.add_transcript(transcript);
        assert!(provider.transcripts.contains_key("NM_000088.3"));
    }

    #[test]
    fn test_fasta_provider_get_transcript() {
        use crate::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand};
        use std::sync::OnceLock;

        let mut provider = FastaProvider {
            path: PathBuf::new(),
            index: HashMap::new(),
            aliases: HashMap::new(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        let transcript = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            sequence: Some("ATGCATGCATGC".to_string()),
            cds_start: Some(1),
            cds_end: Some(12),
            exons: vec![Exon::new(1, 1, 12)],
            chromosome: None,
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        provider.add_transcript(transcript);

        let result = provider.get_transcript("NM_000088.3");
        assert!(result.is_ok());
        assert_eq!(result.unwrap().gene_symbol, Some("COL1A1".to_string()));

        let result = provider.get_transcript("NM_NONEXISTENT");
        assert!(result.is_err());
    }

    #[test]
    fn test_fasta_provider_get_sequence_from_transcript() {
        use crate::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand};
        use std::sync::OnceLock;

        let mut provider = FastaProvider {
            path: PathBuf::new(),
            index: HashMap::new(),
            aliases: HashMap::new(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        let transcript = Transcript {
            cds_start_incomplete: false,
            id: "NM_000088.3".to_string(),
            gene_symbol: Some("COL1A1".to_string()),
            strand: Strand::Plus,
            sequence: Some("ATGCATGCATGC".to_string()),
            cds_start: Some(1),
            cds_end: Some(12),
            exons: vec![Exon::new(1, 1, 12)],
            chromosome: None,
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };

        provider.add_transcript(transcript);

        let result = provider.get_sequence("NM_000088.3", 0, 4);
        assert!(result.is_ok());
        assert_eq!(result.unwrap(), "ATGC");
    }

    /// `start > end` on a cached transcript sequence used to slip past the
    /// bounds guard and panic on the slice; it must now return
    /// `InvalidCoordinates` like protein.rs and mock.rs already do.
    #[test]
    fn test_fasta_provider_get_sequence_rejects_inverted_range() {
        use crate::reference::transcript::{Exon, GenomeBuild, ManeStatus, Strand};
        use std::sync::OnceLock;

        let mut provider = FastaProvider {
            path: PathBuf::new(),
            index: HashMap::new(),
            aliases: HashMap::new(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };
        let transcript = Transcript {
            cds_start_incomplete: false,
            id: "NM_INV.1".to_string(),
            gene_symbol: None,
            strand: Strand::Plus,
            sequence: Some("ATGCATGC".to_string()),
            cds_start: None,
            cds_end: None,
            exons: vec![Exon::new(1, 1, 8)],
            chromosome: None,
            genomic_start: None,
            genomic_end: None,
            genome_build: GenomeBuild::GRCh38,
            mane_status: ManeStatus::default(),
            refseq_match: None,
            ensembl_match: None,
            protein_id: None,
            exon_cigars: Vec::new(),
            cached_introns: OnceLock::new(),
        };
        provider.add_transcript(transcript);

        match provider.get_sequence("NM_INV.1", 5, 2) {
            Err(FerroError::InvalidCoordinates { msg }) => {
                assert!(msg.contains("start must be <= end"), "msg={msg}");
            }
            other => panic!("expected InvalidCoordinates, got {other:?}"),
        }
    }

    // ===== resolve_name Extended Tests =====

    #[test]
    fn test_resolve_name_without_chr_prefix() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: {
                let mut idx = HashMap::new();
                idx.insert(
                    "1".to_string(),
                    FastaIndexEntry {
                        name: "1".to_string(),
                        length: 1000,
                        offset: 0,
                        line_bases: 50,
                        line_bytes: 51,
                    },
                );
                idx
            },
            aliases: build_default_aliases(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        // Request with chr prefix, index without
        assert_eq!(provider.resolve_name("chr1"), "1");
        // Direct match
        assert_eq!(provider.resolve_name("1"), "1");
    }

    #[test]
    fn test_resolve_name_no_match() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: HashMap::new(),
            aliases: HashMap::new(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        // No match should return original
        assert_eq!(provider.resolve_name("chrZ"), "chrZ");
    }

    #[test]
    fn test_resolve_name_refseq_alias() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: {
                let mut idx = HashMap::new();
                idx.insert(
                    "chr1".to_string(),
                    FastaIndexEntry {
                        name: "chr1".to_string(),
                        length: 1000,
                        offset: 0,
                        line_bases: 50,
                        line_bytes: 51,
                    },
                );
                idx
            },
            aliases: build_default_aliases(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        // RefSeq accession should resolve to chr1
        assert_eq!(provider.resolve_name("NC_000001"), "chr1");
    }

    // ===== build_default_aliases Tests =====

    #[test]
    fn test_build_default_aliases_chromosomes() {
        let aliases = build_default_aliases();

        // Test RefSeq mappings
        assert_eq!(aliases.get("NC_000001"), Some(&"chr1".to_string()));
        assert_eq!(aliases.get("NC_000023"), Some(&"chrX".to_string()));
        assert_eq!(aliases.get("NC_000024"), Some(&"chrY".to_string()));
        assert_eq!(aliases.get("NC_012920"), Some(&"chrM".to_string()));

        // Test bare chromosome mappings
        assert_eq!(aliases.get("1"), Some(&"chr1".to_string()));
        assert_eq!(aliases.get("X"), Some(&"chrX".to_string()));
        assert_eq!(aliases.get("MT"), Some(&"chrM".to_string()));
    }

    // ===== FastaIndexEntry Tests =====

    #[test]
    fn test_fasta_index_entry_debug() {
        let entry = FastaIndexEntry {
            name: "chr1".to_string(),
            length: 248956422,
            offset: 6,
            line_bases: 50,
            line_bytes: 51,
        };

        let debug_str = format!("{:?}", entry);
        assert!(debug_str.contains("chr1"));
        assert!(debug_str.contains("248956422"));
    }

    // ===== I/O Tests with Temporary Files =====

    #[test]
    fn test_build_fasta_index() {
        use std::io::Write;
        use tempfile::NamedTempFile;

        let mut fasta_file = NamedTempFile::new().unwrap();
        writeln!(fasta_file, ">chr1").unwrap();
        writeln!(
            fasta_file,
            "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCAT"
        )
        .unwrap();
        writeln!(
            fasta_file,
            "GCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC"
        )
        .unwrap();
        writeln!(fasta_file, ">chr2").unwrap();
        writeln!(
            fasta_file,
            "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN"
        )
        .unwrap();
        fasta_file.flush().unwrap();

        let index = build_fasta_index(fasta_file.path()).unwrap();

        assert!(index.contains_key("chr1"));
        assert!(index.contains_key("chr2"));

        let chr1 = index.get("chr1").unwrap();
        assert_eq!(chr1.length, 100); // 50 + 50 bases
        assert_eq!(chr1.line_bases, 50);
        assert_eq!(chr1.line_bytes, 51); // 50 + newline

        let chr2 = index.get("chr2").unwrap();
        assert_eq!(chr2.length, 50);
    }

    #[test]
    fn test_load_fai_index() {
        use std::io::Write;
        use tempfile::NamedTempFile;

        let mut fai_file = NamedTempFile::new().unwrap();
        writeln!(fai_file, "chr1\t248956422\t6\t50\t51").unwrap();
        writeln!(fai_file, "chr2\t242193529\t254235640\t50\t51").unwrap();
        fai_file.flush().unwrap();

        let index = load_fai_index(fai_file.path()).unwrap();

        assert!(index.contains_key("chr1"));
        assert!(index.contains_key("chr2"));

        let chr1 = index.get("chr1").unwrap();
        assert_eq!(chr1.length, 248956422);
        assert_eq!(chr1.offset, 6);
        assert_eq!(chr1.line_bases, 50);
        assert_eq!(chr1.line_bytes, 51);
    }

    #[test]
    fn test_load_fai_index_invalid_lines() {
        use std::io::Write;
        use tempfile::NamedTempFile;

        let mut fai_file = NamedTempFile::new().unwrap();
        writeln!(fai_file, "chr1\t248956422\t6\t50\t51").unwrap();
        writeln!(fai_file, "invalid_line_too_few_fields").unwrap();
        writeln!(fai_file, "chr2\t100\t200\t50\t51").unwrap();
        fai_file.flush().unwrap();

        let error = load_fai_index(fai_file.path()).unwrap_err();
        let FerroError::Io { msg } = error else {
            panic!("a malformed named row must be a hard index error: {error:?}");
        };
        assert!(msg.contains("invalid_line_too_few_fields"));
        assert!(msg.contains(fai_file.path().to_string_lossy().as_ref()));
    }

    #[test]
    fn test_fasta_provider_new_with_fai() {
        use std::io::Write;
        use tempfile::tempdir;

        let dir = tempdir().unwrap();
        let fasta_path = dir.path().join("test.fa");
        let fai_path = dir.path().join("test.fa.fai");

        // Create FASTA file
        let mut fasta_file = File::create(&fasta_path).unwrap();
        writeln!(fasta_file, ">chr1").unwrap();
        writeln!(
            fasta_file,
            "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCAT"
        )
        .unwrap();

        // Create FAI file
        let mut fai_file = File::create(&fai_path).unwrap();
        writeln!(fai_file, "chr1\t50\t6\t50\t51").unwrap();

        let provider = FastaProvider::new(&fasta_path).unwrap();
        assert!(provider.has_sequence("chr1"));
        assert_eq!(provider.sequence_length("chr1"), Some(50));
    }

    #[test]
    fn test_fasta_provider_new_without_fai() {
        use std::io::Write;
        use tempfile::tempdir;

        let dir = tempdir().unwrap();
        let fasta_path = dir.path().join("test.fa");

        // Create FASTA file only (no FAI)
        let mut fasta_file = File::create(&fasta_path).unwrap();
        writeln!(fasta_file, ">chr1").unwrap();
        writeln!(
            fasta_file,
            "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCAT"
        )
        .unwrap();

        let provider = FastaProvider::new(&fasta_path).unwrap();
        assert!(provider.has_sequence("chr1"));
        assert_eq!(provider.sequence_length("chr1"), Some(50));
    }

    #[test]
    fn test_get_fasta_sequence() {
        use std::io::Write;
        use tempfile::tempdir;

        let dir = tempdir().unwrap();
        let fasta_path = dir.path().join("test.fa");
        let fai_path = dir.path().join("test.fa.fai");

        // Create FASTA file
        let mut fasta_file = File::create(&fasta_path).unwrap();
        writeln!(fasta_file, ">chr1").unwrap();
        writeln!(
            fasta_file,
            "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCAT"
        )
        .unwrap();
        writeln!(
            fasta_file,
            "GCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC"
        )
        .unwrap();

        // Create FAI file
        let mut fai_file = File::create(&fai_path).unwrap();
        writeln!(fai_file, "chr1\t100\t6\t50\t51").unwrap();

        let provider = FastaProvider::new(&fasta_path).unwrap();

        // Get first 10 bases
        let seq = provider.get_fasta_sequence("chr1", 0, 10).unwrap();
        assert_eq!(seq, "ATGCATGCAT");

        // Get bases spanning a line break
        let seq = provider.get_fasta_sequence("chr1", 45, 55).unwrap();
        assert_eq!(seq.len(), 10);

        // Get with alias
        let seq = provider.get_fasta_sequence("1", 0, 4).unwrap();
        assert_eq!(seq, "ATGC");
    }

    #[test]
    fn test_get_fasta_sequence_errors() {
        use std::io::Write;
        use tempfile::tempdir;

        let dir = tempdir().unwrap();
        let fasta_path = dir.path().join("test.fa");
        let fai_path = dir.path().join("test.fa.fai");

        // Create FASTA file
        let mut fasta_file = File::create(&fasta_path).unwrap();
        writeln!(fasta_file, ">chr1").unwrap();
        writeln!(fasta_file, "ATGCATGCAT").unwrap();

        // Create FAI file
        let mut fai_file = File::create(&fai_path).unwrap();
        writeln!(fai_file, "chr1\t10\t6\t10\t11").unwrap();

        let provider = FastaProvider::new(&fasta_path).unwrap();

        // Unknown sequence
        let result = provider.get_fasta_sequence("chrZ", 0, 10);
        assert!(result.is_err());

        // Start beyond length
        let result = provider.get_fasta_sequence("chr1", 100, 110);
        assert!(result.is_err());

        // Start >= end (empty result)
        let seq = provider.get_fasta_sequence("chr1", 5, 5).unwrap();
        assert!(seq.is_empty());
    }

    #[test]
    fn test_fasta_provider_get_sequence_from_fasta() {
        use std::io::Write;
        use tempfile::tempdir;

        let dir = tempdir().unwrap();
        let fasta_path = dir.path().join("test.fa");
        let fai_path = dir.path().join("test.fa.fai");

        // Create FASTA file
        let mut fasta_file = File::create(&fasta_path).unwrap();
        writeln!(fasta_file, ">chr1").unwrap();
        writeln!(fasta_file, "ATGCATGCAT").unwrap();

        // Create FAI file
        let mut fai_file = File::create(&fai_path).unwrap();
        writeln!(fai_file, "chr1\t10\t6\t10\t11").unwrap();

        let provider = FastaProvider::new(&fasta_path).unwrap();

        // Should fall through to FASTA since no transcript with this ID
        let seq = provider.get_sequence("chr1", 0, 4).unwrap();
        assert_eq!(seq, "ATGC");
    }

    #[test]
    fn test_fasta_provider_get_sequence_length_returns_length_for_known_contig() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: {
                let mut idx = HashMap::new();
                idx.insert(
                    "chrM".to_string(),
                    FastaIndexEntry {
                        name: "chrM".to_string(),
                        length: 16569,
                        offset: 0,
                        line_bases: 50,
                        line_bytes: 51,
                    },
                );
                idx
            },
            aliases: build_default_aliases(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        assert_eq!(provider.get_sequence_length("chrM").unwrap(), 16569);
        // NC_012920 aliases to chrM via build_default_aliases
        assert_eq!(provider.get_sequence_length("NC_012920").unwrap(), 16569);
        // The versioned RefSeq accession `NC_012920.1` must resolve via the
        // same alias by stripping the trailing `.\d+` suffix before lookup.
        assert_eq!(provider.get_sequence_length("NC_012920.1").unwrap(), 16569);
    }

    #[test]
    fn test_fasta_provider_get_sequence_length_errors_for_unknown_contig() {
        let provider = FastaProvider {
            path: PathBuf::new(),
            index: HashMap::new(),
            aliases: HashMap::new(),
            transcripts: HashMap::new(),
            exact_validation: RecordValidationCache::default(),
        };

        let err = provider.get_sequence_length("chrZ").unwrap_err();
        assert!(matches!(err, FerroError::ReferenceNotFound { .. }));
    }

    #[test]
    fn test_fasta_index_entry_clone() {
        let entry = FastaIndexEntry {
            name: "chr1".to_string(),
            length: 1000,
            offset: 0,
            line_bases: 50,
            line_bytes: 51,
        };

        let cloned = entry.clone();
        assert_eq!(cloned.name, entry.name);
        assert_eq!(cloned.length, entry.length);
    }
}
