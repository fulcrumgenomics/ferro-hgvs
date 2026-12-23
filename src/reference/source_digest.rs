//! Complete content digests of reference source files, with a persistent cache.
//!
//! The prepared sequence store (`sequence_store.pac`) is trusted only when its
//! fingerprint matches the FASTA and `.fai` files it was packed from. That
//! fingerprint folds a SHA-256 of each source file's **entire** contents, so a
//! store built for one reference can never be accepted for another, however
//! closely the two match in size, timestamps, names or sampled regions.
//!
//! Hashing a whole genome on every provider construction would cost seconds, so
//! each digest is cached beside the store (`<store>.digests`) under the file's
//! physical state: device, inode, size, mtime and ctime. A later start whose
//! files still have that exact state reuses the digest after a `stat`; anything
//! else (a copied or moved file, an edit, a timestamp reset) misses and the file
//! is hashed again once. ctime is part of the key because any write or timestamp
//! change updates it and ordinary programs cannot set it back, so an in-place,
//! same-size edit that restores the mtime still misses.
//!
//! A digest is cached only once the file had been unchanged for
//! [`SETTLE_WINDOW`] when the hash started: on a filesystem with coarse
//! timestamps, an edit made in the same clock tick as the hash would otherwise
//! leave the key unchanged (the same "racy clean" problem git handles for its
//! index). Platforms without inode numbers get no cache and always hash.
//! `ferro prepare --force` ignores cached digests and rehashes every file.

use std::fs::{File, Metadata};
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime};

use rustc_hash::FxHashMap;
use sha2::{Digest as _, Sha256};

/// SHA-256 of a file's full contents.
pub(crate) type ContentDigest = [u8; 32];

/// Suffix appended to a store path to name its digest cache.
const CACHE_SUFFIX: &str = ".digests";

/// First line of a digest-cache file; any other header discards the cache.
const CACHE_HEADER: &str = "ferro-source-digests v1";

/// How long a file must have been unchanged before its digest is cached.
pub(crate) const SETTLE_WINDOW: Duration = Duration::from_secs(2);

/// The physical state a cached digest is valid for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct FileState {
    dev: u64,
    ino: u64,
    size: u64,
    mtime: (i64, i64),
    ctime: (i64, i64),
}

impl FileState {
    #[cfg(unix)]
    fn of(meta: &Metadata) -> Option<Self> {
        use std::os::unix::fs::MetadataExt;
        Some(Self {
            dev: meta.dev(),
            ino: meta.ino(),
            size: meta.len(),
            mtime: (meta.mtime(), meta.mtime_nsec()),
            ctime: (meta.ctime(), meta.ctime_nsec()),
        })
    }

    #[cfg(not(unix))]
    fn of(_meta: &Metadata) -> Option<Self> {
        None
    }

    /// Whether the later of mtime and ctime is at least [`SETTLE_WINDOW`] before `now`.
    fn settled_at(&self, now: SystemTime) -> bool {
        let last_change = self.mtime.max(self.ctime);
        let Ok(now) = now.duration_since(SystemTime::UNIX_EPOCH) else {
            return false;
        };
        let Ok(secs) = u64::try_from(last_change.0) else {
            // A pre-epoch timestamp is not trustworthy enough to cache.
            return false;
        };
        let Ok(nanos) = u32::try_from(last_change.1) else {
            return false;
        };
        Duration::new(secs, 0).saturating_add(Duration::from_nanos(u64::from(nanos)))
            + SETTLE_WINDOW
            <= now
    }

    fn to_line(self, digest: &ContentDigest) -> String {
        let mut hex = String::with_capacity(64);
        for byte in digest {
            hex.push_str(&format!("{byte:02x}"));
        }
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{hex}",
            self.dev, self.ino, self.size, self.mtime.0, self.mtime.1, self.ctime.0, self.ctime.1
        )
    }

    fn from_line(line: &str) -> Option<(Self, ContentDigest)> {
        let fields: Vec<&str> = line.split('\t').collect();
        let [dev, ino, size, mtime_s, mtime_ns, ctime_s, ctime_ns, hex] = fields.as_slice() else {
            return None;
        };
        let state = Self {
            dev: dev.parse().ok()?,
            ino: ino.parse().ok()?,
            size: size.parse().ok()?,
            mtime: (mtime_s.parse().ok()?, mtime_ns.parse().ok()?),
            ctime: (ctime_s.parse().ok()?, ctime_ns.parse().ok()?),
        };
        if hex.len() != 64 || !hex.is_ascii() {
            return None;
        }
        let mut digest = [0u8; 32];
        for (i, byte) in digest.iter_mut().enumerate() {
            *byte = u8::from_str_radix(&hex[2 * i..2 * i + 2], 16).ok()?;
        }
        Some((state, digest))
    }
}

/// Digests known from a cache file, plus those used or computed this run.
#[derive(Debug, Default)]
pub(crate) struct DigestCache {
    /// Where the cache persists; `None` keeps it in memory only.
    path: Option<PathBuf>,
    /// Entries read from disk.
    known: FxHashMap<FileState, ContentDigest>,
    /// Entries looked up or computed this run; the only ones written back, so
    /// states that no longer describe a source file are dropped.
    used: FxHashMap<FileState, ContentDigest>,
    /// Replace the file on save even when nothing new was cached, so entries
    /// a forced rebuild ignored do not outlive it.
    discard_known: bool,
}

impl DigestCache {
    /// An in-memory cache that never reads or writes a file.
    #[cfg(test)]
    pub(crate) fn ephemeral() -> Self {
        Self::default()
    }

    /// A cache that persists beside the store at `store_path` but ignores the
    /// digests already there, so every file is hashed again. A forced rebuild
    /// uses it: its store must not be stamped with a digest it did not compute.
    pub(crate) fn rehash_for_store(store_path: &Path) -> Self {
        Self {
            known: FxHashMap::default(),
            discard_known: true,
            ..Self::for_store(store_path)
        }
    }

    /// Load the cache kept beside the store at `store_path`. A missing,
    /// unreadable or malformed cache is treated as empty, which only costs a rehash.
    pub(crate) fn for_store(store_path: &Path) -> Self {
        let mut path = store_path.as_os_str().to_owned();
        path.push(CACHE_SUFFIX);
        let path = PathBuf::from(path);
        let known = std::fs::read_to_string(&path)
            .ok()
            .and_then(|text| Self::parse(&text))
            .unwrap_or_default();
        Self {
            path: Some(path),
            known,
            used: FxHashMap::default(),
            discard_known: false,
        }
    }

    fn parse(text: &str) -> Option<FxHashMap<FileState, ContentDigest>> {
        let mut lines = text.lines();
        if lines.next()? != CACHE_HEADER {
            return None;
        }
        lines.map(FileState::from_line).collect()
    }

    /// SHA-256 of the full contents of `path`, or `None` if it cannot be read
    /// or changed while being hashed.
    pub(crate) fn digest(&mut self, path: &Path) -> Option<ContentDigest> {
        self.digest_at(path, SystemTime::now)
    }

    /// [`Self::digest`] with the clock supplied, so tests can mark a fresh file
    /// settled. The clock is read once, before hashing starts.
    pub(crate) fn digest_at(
        &mut self,
        path: &Path,
        now: impl FnOnce() -> SystemTime,
    ) -> Option<ContentDigest> {
        let mut file = File::open(path).ok()?;
        let before = file.metadata().ok()?;
        let state = FileState::of(&before);
        if let Some(state) = state {
            if let Some(digest) = self.used.get(&state).or_else(|| self.known.get(&state)) {
                let digest = *digest;
                self.used.insert(state, digest);
                return Some(digest);
            }
        }
        // Settling is measured from before the hash starts: an edit made during
        // a long hash in the same timestamp tick as the recorded state would
        // otherwise pass the check below and be cached under that state.
        let started = now();
        let digest = hash_whole(&mut file, before.len())?;
        // The file must be unchanged across the read, both through this handle
        // and at the path (it could have been replaced by a rename meanwhile).
        let after = file.metadata().ok()?;
        let at_path = std::fs::metadata(path).ok()?;
        let unchanged = after.len() == before.len()
            && after.modified().ok() == before.modified().ok()
            && FileState::of(&after) == state
            && FileState::of(&at_path) == state;
        if !unchanged {
            return None;
        }
        if let Some(state) = state {
            if state.settled_at(started) {
                self.used.insert(state, digest);
            }
        }
        Some(digest)
    }

    /// Write the entries used this run back to disk, if anything changed.
    /// Best effort: a read-only reference directory only means rehashing later.
    pub(crate) fn save(&self) {
        let Some(path) = &self.path else {
            return;
        };
        if !self.discard_known && (self.used.is_empty() || self.used == self.known) {
            return;
        }
        if let Err(error) = self.write(path) {
            log::debug!(
                "could not write source digest cache {}: {error}",
                path.display()
            );
        }
    }

    fn write(&self, path: &Path) -> io::Result<()> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);
        let mut tmp = path.as_os_str().to_owned();
        tmp.push(format!(
            ".tmp.{}.{}",
            std::process::id(),
            TMP_COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        let tmp = PathBuf::from(tmp);
        let mut lines: Vec<String> = self
            .used
            .iter()
            .map(|(state, digest)| state.to_line(digest))
            .collect();
        lines.sort_unstable();
        let result = (|| {
            let mut file = File::create(&tmp)?;
            writeln!(file, "{CACHE_HEADER}")?;
            for line in &lines {
                writeln!(file, "{line}")?;
            }
            file.sync_all()?;
            std::fs::rename(&tmp, path)
        })();
        if result.is_err() {
            let _ = std::fs::remove_file(&tmp);
        }
        result
    }
}

/// Stream `file` from its start into SHA-256, requiring exactly `expected_len` bytes.
fn hash_whole(file: &mut File, expected_len: u64) -> Option<ContentDigest> {
    let mut hasher = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut total = 0u64;
    loop {
        let n = match file.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => n,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            Err(_) => return None,
        };
        hasher.update(&buf[..n]);
        total += n as u64;
    }
    (total == expected_len).then(|| hasher.finalize().into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    fn far_future() -> SystemTime {
        SystemTime::now() + Duration::from_secs(3600)
    }

    #[test]
    fn digest_covers_every_byte_and_is_none_for_a_missing_file() {
        let dir = tempdir().unwrap();
        let mut cache = DigestCache::ephemeral();
        assert!(cache.digest(&dir.path().join("missing.fa")).is_none());

        // Two 1 MiB files that differ in one interior byte that no head/tail
        // or evenly spaced sample would cover.
        let a = dir.path().join("a.fa");
        let b = dir.path().join("b.fa");
        let mut bytes = vec![b'A'; 1 << 20];
        std::fs::write(&a, &bytes).unwrap();
        bytes[100_000] = b'C';
        std::fs::write(&b, &bytes).unwrap();
        let digest_a = cache.digest(&a).unwrap();
        let digest_b = cache.digest(&b).unwrap();
        assert_ne!(digest_a, digest_b);
        assert_eq!(
            digest_a,
            <[u8; 32]>::from(Sha256::digest(vec![b'A'; 1 << 20]))
        );
    }

    #[cfg(unix)]
    #[test]
    fn a_settled_cached_state_is_reused_without_reading_the_file() {
        let dir = tempdir().unwrap();
        let store = dir.path().join("sequence_store.pac");
        let source = dir.path().join("genome.fa");
        std::fs::write(&source, b">x\nACGT\n").unwrap();

        let mut first = DigestCache::for_store(&store);
        let real = first.digest_at(&source, far_future).unwrap();
        first.save();

        // Overwrite the cached digest on disk. A reload returning the planted
        // value proves the lookup was served from the cache, not a rehash.
        let cache_path = dir.path().join("sequence_store.pac.digests");
        let text = std::fs::read_to_string(&cache_path).unwrap();
        let planted = text.replace(
            &real.iter().map(|b| format!("{b:02x}")).collect::<String>(),
            &"07".repeat(32),
        );
        assert_ne!(planted, text, "the cache must hold the real digest");
        std::fs::write(&cache_path, planted).unwrap();
        let mut second = DigestCache::for_store(&store);
        assert_eq!(second.digest(&source), Some([7u8; 32]));

        // Any change of physical state misses the planted entry and rehashes.
        std::fs::write(&source, b">x\nACGTA\n").unwrap();
        let mut third = DigestCache::for_store(&store);
        let fresh = third.digest(&source).unwrap();
        assert_ne!(fresh, [7u8; 32]);
        assert_eq!(fresh, <[u8; 32]>::from(Sha256::digest(b">x\nACGTA\n")));
    }

    #[cfg(unix)]
    #[test]
    fn a_digest_of_a_recently_changed_file_is_not_cached() {
        let dir = tempdir().unwrap();
        let store = dir.path().join("sequence_store.pac");
        let source = dir.path().join("genome.fa");
        std::fs::write(&source, b">x\nACGT\n").unwrap();

        // A clock at the file's last change: unsettled however long the test
        // takes to get here.
        let state = FileState::of(&std::fs::metadata(&source).unwrap()).unwrap();
        let (secs, nanos) = state.mtime.max(state.ctime);
        let last_change = SystemTime::UNIX_EPOCH
            + Duration::new(u64::try_from(secs).unwrap(), u32::try_from(nanos).unwrap());
        let mut cache = DigestCache::for_store(&store);
        assert!(cache.digest_at(&source, || last_change).is_some());
        cache.save();
        assert!(
            !dir.path().join("sequence_store.pac.digests").exists(),
            "a file changed within the settle window must not be cached"
        );
    }

    /// The clock is read before the hash starts, so an edit made once the
    /// settle check has run is seen by the read, not cached under the old state.
    #[cfg(unix)]
    #[test]
    fn the_settle_clock_is_read_before_hashing() {
        let dir = tempdir().unwrap();
        let store = dir.path().join("sequence_store.pac");
        let source = dir.path().join("genome.fa");
        std::fs::write(&source, b">x\nACGT\n").unwrap();
        let mut cache = DigestCache::for_store(&store);
        let edit_then_tick = || {
            std::fs::OpenOptions::new()
                .append(true)
                .open(&source)
                .unwrap()
                .write_all(b"A")
                .unwrap();
            far_future()
        };
        assert_eq!(cache.digest_at(&source, edit_then_tick), None);
        cache.save();
        assert!(!dir.path().join("sequence_store.pac.digests").exists());
    }

    #[cfg(unix)]
    #[test]
    fn a_copied_cache_does_not_vouch_for_a_different_physical_file() {
        let dir = tempdir().unwrap();
        let original = dir.path().join("original");
        let foreign = dir.path().join("foreign");
        for root in [&original, &foreign] {
            std::fs::create_dir_all(root).unwrap();
        }
        std::fs::write(original.join("genome.fa"), b">x\nAAAA\n").unwrap();
        std::fs::write(foreign.join("genome.fa"), b">x\nAAAC\n").unwrap();
        // Same size and mtime, so only the physical identity tells them apart.
        let modified = std::fs::metadata(original.join("genome.fa"))
            .unwrap()
            .modified()
            .unwrap();
        for root in [&original, &foreign] {
            File::options()
                .write(true)
                .open(root.join("genome.fa"))
                .unwrap()
                .set_modified(modified)
                .unwrap();
        }
        let original_meta = std::fs::metadata(original.join("genome.fa")).unwrap();
        let foreign_meta = std::fs::metadata(foreign.join("genome.fa")).unwrap();
        assert_eq!(original_meta.len(), foreign_meta.len());
        assert_eq!(
            original_meta.modified().unwrap(),
            foreign_meta.modified().unwrap()
        );

        let mut cache = DigestCache::for_store(&original.join("sequence_store.pac"));
        let original_digest = cache
            .digest_at(&original.join("genome.fa"), far_future)
            .unwrap();
        cache.save();
        std::fs::copy(
            original.join("sequence_store.pac.digests"),
            foreign.join("sequence_store.pac.digests"),
        )
        .unwrap();

        let mut copied = DigestCache::for_store(&foreign.join("sequence_store.pac"));
        let foreign_digest = copied.digest(&foreign.join("genome.fa")).unwrap();
        assert_ne!(foreign_digest, original_digest);
    }

    #[cfg(unix)]
    #[test]
    fn a_same_size_edit_with_the_mtime_restored_misses_the_cache() {
        let dir = tempdir().unwrap();
        let store = dir.path().join("sequence_store.pac");
        let source = dir.path().join("genome.fa");
        std::fs::write(&source, b">x\nACGT\n").unwrap();
        let mut cache = DigestCache::for_store(&store);
        let before = cache.digest_at(&source, far_future).unwrap();
        cache.save();
        let state_before = FileState::of(&std::fs::metadata(&source).unwrap()).unwrap();
        let modified = std::fs::metadata(&source).unwrap().modified().unwrap();

        // Wait past the coarsest common timestamp granularity so the kernel
        // gives the edit a new ctime.
        std::thread::sleep(Duration::from_millis(1100));
        std::fs::write(&source, b">x\nTTTT\n").unwrap();
        File::options()
            .write(true)
            .open(&source)
            .unwrap()
            .set_modified(modified)
            .unwrap();
        let state_after = FileState::of(&std::fs::metadata(&source).unwrap()).unwrap();
        assert_eq!(
            (
                state_after.dev,
                state_after.ino,
                state_after.size,
                state_after.mtime
            ),
            (
                state_before.dev,
                state_before.ino,
                state_before.size,
                state_before.mtime
            ),
            "precondition: only ctime may differ"
        );
        assert_ne!(state_after.ctime, state_before.ctime);

        let mut reloaded = DigestCache::for_store(&store);
        let after = reloaded.digest(&source).unwrap();
        assert_ne!(after, before);
        assert_eq!(after, <[u8; 32]>::from(Sha256::digest(b">x\nTTTT\n")));
    }

    #[test]
    fn a_malformed_cache_is_ignored() {
        let dir = tempdir().unwrap();
        let store = dir.path().join("sequence_store.pac");
        let source = dir.path().join("genome.fa");
        std::fs::write(&source, b">x\nACGT\n").unwrap();
        for text in [
            "not a cache\n".to_string(),
            format!("{CACHE_HEADER}\n1\t2\tthree\n"),
            format!("{CACHE_HEADER}\n1\t2\t3\t4\t5\t6\t7\tzz\n"),
        ] {
            std::fs::write(dir.path().join("sequence_store.pac.digests"), text).unwrap();
            let mut cache = DigestCache::for_store(&store);
            assert_eq!(
                cache.digest(&source),
                Some(<[u8; 32]>::from(Sha256::digest(b">x\nACGT\n")))
            );
        }
    }

    #[cfg(unix)]
    #[test]
    fn saving_keeps_only_states_used_this_run() {
        let dir = tempdir().unwrap();
        let store = dir.path().join("sequence_store.pac");
        let a = dir.path().join("a.fa");
        let b = dir.path().join("b.fa");
        std::fs::write(&a, b"AAAA").unwrap();
        std::fs::write(&b, b"CCCC").unwrap();
        let cache_path = dir.path().join("sequence_store.pac.digests");

        let mut both = DigestCache::for_store(&store);
        both.digest_at(&a, far_future).unwrap();
        both.digest_at(&b, far_future).unwrap();
        both.save();
        assert_eq!(
            std::fs::read_to_string(&cache_path)
                .unwrap()
                .lines()
                .count(),
            3
        );

        let mut only_a = DigestCache::for_store(&store);
        only_a.digest_at(&a, far_future).unwrap();
        only_a.save();
        assert_eq!(
            std::fs::read_to_string(&cache_path)
                .unwrap()
                .lines()
                .count(),
            2
        );
    }
}
