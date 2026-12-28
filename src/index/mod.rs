//! Target index (in-memory or mmap-backed) and its on-disk format.
//!
//! Files start with a [`HEADER_LEN`]-byte header (magic + version) followed by
//! an rkyv archive, so incompatible files fail before rkyv validates the payload.
//!
//! Sequence layout: all forward strands `R(T) + sentinel`, then all reverse
//! strands `C(T) + sentinel`, delimited by one `N + 1` offset table `[0, ..., half]`.

mod sequence;

use sequence::SENTINEL;
pub(crate) use sequence::{IndexedSequence, IndexedSequenceView};

use std::fs::Permissions;
use std::io::{self, BufWriter, IsTerminal, Write};
use std::num::NonZeroUsize;
use std::ops::Range;
use std::os::unix::fs::{FileTypeExt, PermissionsExt};
use std::path::Path;

use fs_err::File;
use memmap2::Mmap;
use rayon::prelude::*;
use rkyv::api::high;
use rkyv::bytecheck::Verify;
use rkyv::rancor::{fail, BoxedError, Fallible, Source};
use rkyv::ser::writer::IoWriter;
use rkyv::{Archive, Serialize};
use tempfile::Builder;

use crate::error::{Error, Result};
use crate::seq::Sequence;
use crate::types::{Base, Strand, SYMBOL_COUNT};

// rkyv stores `ArchivedU64`/`ArchivedUsize` as 64-bit little-endian; we cast
// mapped slices directly to native `u64`/`usize` without byte-swapping.
#[cfg(not(all(target_endian = "little", target_pointer_width = "64")))]
compile_error!("risearch target indexes require a 64-bit little-endian target");

const _: () = {
    assert!(size_of::<rkyv::primitive::ArchivedUsize>() == size_of::<usize>());
    assert!(align_of::<rkyv::primitive::ArchivedUsize>() == align_of::<usize>());
};

/// A target index, either built in memory or mapped from disk.
pub struct TargetIndex {
    repr: Repr,
}

impl TargetIndex {
    /// Build a target index in memory from `(id, sequence)` pairs.
    ///
    /// `threads` sets the OpenMP thread count when built with the `openmp`
    /// feature (`None` uses the OpenMP default); ignored otherwise.
    pub fn build(targets: Vec<(String, Sequence)>, threads: Option<NonZeroUsize>) -> Result<Self> {
        if targets.is_empty() {
            return Err(Error::Input("No target sequences to index".into()));
        }
        if targets.len() > u32::MAX as usize {
            return Err(Error::Input(format!(
                "{} targets; at most {} are supported",
                targets.len(),
                u32::MAX
            )));
        }

        let half: usize = targets.iter().map(|(_, s)| s.len() + 1).sum();
        let mut ids = Vec::with_capacity(targets.len());
        let mut offsets = Vec::with_capacity(targets.len() + 1);
        let mut combined_symbols = Vec::with_capacity(2 * half);

        for (_, sequence) in &targets {
            offsets.push(combined_symbols.len());
            combined_symbols.extend(sequence.iter().rev().map(|b| b.as_u8()));
            combined_symbols.push(SENTINEL);
        }
        offsets.push(combined_symbols.len());

        for (id, sequence) in targets {
            ids.push(id);
            combined_symbols.extend(sequence.iter().map(|b| b.complement().as_u8()));
            combined_symbols.push(SENTINEL);
        }

        Ok(Self {
            repr: Repr::Owned(OwnedIndex {
                ids,
                offsets,
                data: IndexedSequence::build(combined_symbols, threads)?,
            }),
        })
    }

    /// Map an index file written by [`TargetIndex::write`] and validate it.
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path)?;
        // memmap2 drops the path that fs-err would have carried.
        let mmap = unsafe { Mmap::map(&file) }.map_err(|err| {
            std::io::Error::new(
                err.kind(),
                format!("failed to memory-map file `{}`: {err}", path.display()),
            )
        })?;

        validate_header(&mmap, path)?;
        rkyv::access::<ArchivedOwnedIndex, BoxedError>(&mmap[HEADER_LEN..]).map_err(|err| {
            Error::Index(format!(
                "Invalid target index archive: {}: {err}; rebuild the index",
                path.display()
            ))
        })?;
        Ok(Self {
            repr: Repr::Mapped(mmap),
        })
    }

    /// Write the index that `build` returns to `output`.
    ///
    /// `output` is opened before `build` runs, so a bad path doesn't cost a build.
    /// Regular paths are written atomically via a synced sibling temp file and
    /// rename. Character devices (e.g. `/dev/null`) are written directly.
    pub fn write(output: &Path, build: impl FnOnce() -> Result<Self>) -> Result<()> {
        let at_output = |err: io::Error| {
            io::Error::new(err.kind(), format!("{err} writing `{}`", output.display()))
        };

        let mut tmp = None;
        let mut dev;
        let file: &mut std::fs::File = match fs_err::metadata(output) {
            Ok(meta) if meta.is_dir() => {
                return Err(Error::Output(format!(
                    "Index output is a directory: {}",
                    output.display()
                )));
            }
            Ok(meta) if meta.file_type().is_char_device() => {
                dev = std::fs::File::create(output).map_err(at_output)?;
                if dev.is_terminal() {
                    return Err(Error::Output(format!(
                        "Index output is a terminal: {}",
                        output.display()
                    )));
                }
                &mut dev
            }
            _ => {
                let dir = output
                    .parent()
                    .filter(|p| !p.as_os_str().is_empty())
                    .unwrap_or(Path::new("."));
                // tempfile defaults to 0o600; 0o666 gives the umask-based mode `File::create` would.
                tmp.insert(
                    Builder::new()
                        .prefix(output.file_name().unwrap_or_default())
                        .suffix(".tmp")
                        .permissions(Permissions::from_mode(0o666))
                        .tempfile_in(dir)
                        .map_err(at_output)?,
                )
                .as_file_mut()
            }
        };

        match &build()?.repr {
            Repr::Owned(owned) => {
                let mut buf = BufWriter::new(&mut *file);
                buf.write_all(&header(FORMAT_VERSION)).map_err(at_output)?;
                // Only the writer can fail while serializing an `OwnedIndex`.
                let mut buf = high::to_bytes_in::<_, BoxedError>(owned, IoWriter::new(buf))
                    .map_err(|err| at_output(io::Error::other(err)))?
                    .into_inner();
                buf.flush().map_err(at_output)?;
            }
            Repr::Mapped(mmap) => {
                file.write_all(mmap).map_err(at_output)?;
            }
        }

        if let Some(tmp) = tmp {
            tmp.as_file().sync_all().map_err(at_output)?;
            tmp.persist(output).map_err(|err| at_output(err.error))?;
        }
        Ok(())
    }

    /// Number of indexed targets.
    #[inline]
    pub fn target_count(&self) -> usize {
        self.offsets().len() - 1
    }

    /// ID of the target at `idx`.
    #[inline]
    pub fn get_id(&self, idx: usize) -> &str {
        match &self.repr {
            Repr::Owned(owned) => owned.ids[idx].as_str(),
            Repr::Mapped(mmap) => Self::archived(mmap).ids[idx].as_str(),
        }
    }

    /// Borrow the concatenated target sequence and suffix array.
    ///
    /// Every target strand in `sequence()` is preceded by index `0` or
    /// `SENTINEL` (`0`) and terminated by `SENTINEL` (`0`).
    #[inline]
    pub(crate) fn view(&self) -> IndexedSequenceView<'_> {
        match &self.repr {
            Repr::Owned(owned) => owned.data.view(),
            Repr::Mapped(mmap) => Self::archived(mmap).data.view(),
        }
    }

    /// Resolve a stored range to its target, strand and FASTA range.
    ///
    /// # Panics
    ///
    /// Panics if the range is not inside one strand.
    pub(crate) fn locate(&self, stored: Range<usize>) -> (usize, Strand, Range<usize>) {
        let offsets = self.offsets();
        let half = offsets[offsets.len() - 1];
        let (strand, pos) = if stored.start < half {
            (Strand::Forward, stored.start)
        } else {
            (Strand::Reverse, stored.start - half)
        };
        let target_idx = offsets[1..].partition_point(|&next| next <= pos);
        let range = self.strand_range(target_idx, strand);
        assert!(stored.end <= range.end, "range is not inside one strand");
        let local = stored.start - range.start..stored.end - range.start;
        (target_idx, strand, mirror(strand, range.len(), local))
    }

    /// Up to `max_len` bases on either side of a FASTA range, read outward from it.
    ///
    /// Returns the 5' side, then the 3' side. Strands are stored 3'->5', so the
    /// 5' side is what follows the range.
    pub(crate) fn flanks(
        &self,
        target_idx: usize,
        strand: Strand,
        fasta: Range<usize>,
        max_len: usize,
    ) -> (
        impl Iterator<Item = Base> + '_,
        impl Iterator<Item = Base> + '_,
    ) {
        let range = self.strand_range(target_idx, strand);
        let local = mirror(strand, range.len(), fasta);
        let view = self.view();
        let five_prime = view.bases_from(range.start + local.end, max_len);
        let three_prime = view.bases_until(range.start + local.start, max_len);
        (
            five_prime.iter().copied(),
            three_prime.iter().rev().copied(),
        )
    }

    /// Stored range of one strand, without its trailing sentinel.
    #[inline]
    fn strand_range(&self, target_idx: usize, strand: Strand) -> Range<usize> {
        let offsets = self.offsets();
        let shift = match strand {
            Strand::Forward => 0,
            Strand::Reverse => offsets[offsets.len() - 1],
        };
        offsets[target_idx] + shift..offsets[target_idx + 1] - 1 + shift
    }

    /// `[0, ..., half]` (length `N + 1`), delimiting both strand halves.
    #[inline]
    fn offsets(&self) -> &[usize] {
        match &self.repr {
            Repr::Owned(owned) => &owned.offsets,
            Repr::Mapped(mmap) => {
                let raw = Self::archived(mmap).offsets.as_slice();
                // SAFETY: an aligned archived usize has the same layout as a native
                // `usize` on this target.
                unsafe { std::slice::from_raw_parts(raw.as_ptr().cast::<usize>(), raw.len()) }
            }
        }
    }

    #[inline(always)]
    fn archived(mmap: &Mmap) -> &ArchivedOwnedIndex {
        // SAFETY: `open` validates the archive before constructing `Repr::Mapped`.
        unsafe { rkyv::access_unchecked::<ArchivedOwnedIndex>(&mmap[HEADER_LEN..]) }
    }
}

/// Convert a range within one strand between stored and FASTA order.
///
/// Forward strands are stored reversed, and mirroring undoes itself.
#[inline]
fn mirror(strand: Strand, len: usize, range: Range<usize>) -> Range<usize> {
    match strand {
        Strand::Forward => len - range.end..len - range.start,
        Strand::Reverse => range,
    }
}

enum Repr {
    Owned(OwnedIndex),
    Mapped(Mmap),
}

#[derive(Archive, Serialize)]
#[rkyv(bytecheck(verify))]
struct OwnedIndex {
    ids: Vec<String>,
    offsets: Vec<usize>,
    data: IndexedSequence,
}

// SAFETY: checks the directory invariants `TargetIndex` assumes:
// non-empty target set within `u32` range, `N + 1` strictly increasing offsets
// `[0, ..., half]` with `2 * half == sequence.len()`, a trailing `SENTINEL` (0)
// after each strand, and only valid base ranks inside each strand.
unsafe impl<C> Verify<C> for ArchivedOwnedIndex
where
    C: Fallible + ?Sized,
    C::Error: Source,
{
    fn verify(&self, _: &mut C) -> std::result::Result<(), C::Error> {
        let n = self.ids.len();
        if n == 0 || n > u32::MAX as usize {
            fail!(Error::Index(format!(
                "target count {n} is outside 1..={}",
                u32::MAX
            )));
        }
        let offsets = self.offsets.as_slice();
        if offsets.len() != n + 1 {
            fail!(Error::Index(format!(
                "target index has {} offsets for {n} targets",
                offsets.len()
            )));
        }
        if offsets[0].to_native() != 0 {
            fail!(Error::Index(format!(
                "target offsets start at {}, expected 0",
                offsets[0].to_native()
            )));
        }

        let seq = self.data.view().sequence();
        let max_rank = seq
            .par_chunks(1 << 20)
            .map(|chunk| chunk.iter().copied().fold(0u8, u8::max))
            .max()
            .unwrap_or(0);
        if usize::from(max_rank) >= SYMBOL_COUNT {
            fail!(Error::Index("sequence holds an invalid symbol rank".into()));
        }
        let half = offsets[n].to_native() as usize;
        if half.checked_mul(2) != Some(seq.len()) {
            fail!(Error::Index(format!(
                "target halves end at {half}, expected half of {}-byte sequence",
                seq.len()
            )));
        }

        for window in offsets.windows(2) {
            let start = window[0].to_native() as usize;
            let end = window[1].to_native() as usize;
            if end <= start || end > half {
                fail!(Error::Index(
                    "target offsets are not strictly increasing within the half".into()
                ));
            }
            if seq[end - 1] != SENTINEL || seq[half + end - 1] != SENTINEL {
                fail!(Error::Index(
                    "target strand is missing a separator sentinel".into()
                ));
            }
            if seq[start..end - 1].contains(&SENTINEL)
                || seq[half + start..half + end - 1].contains(&SENTINEL)
            {
                fail!(Error::Index(
                    "target strand contains an interior sentinel".into()
                ));
            }
        }
        Ok(())
    }
}

/// Fixed header size before the rkyv payload (multiple of 16 to preserve mmap alignment).
const HEADER_LEN: usize = 32;

const MAGIC: [u8; 8] = *b"RIS3IDX\0";
const FORMAT_VERSION: u32 = 5;

/// Encode the fixed file header.
fn header(version: u32) -> [u8; HEADER_LEN] {
    let mut header = [0u8; HEADER_LEN];
    header[..MAGIC.len()].copy_from_slice(&MAGIC);
    header[8..12].copy_from_slice(&version.to_le_bytes());
    header
}

/// Check magic bytes and format version before parsing the archive.
fn validate_header(bytes: &[u8], path: &Path) -> Result<()> {
    let rebuild = || format!("{}; rebuild the index", path.display());

    if bytes.len() < HEADER_LEN {
        return Err(Error::Index(format!(
            "Target index is too small to hold a header: {}",
            rebuild()
        )));
    }
    if bytes[..MAGIC.len()] != MAGIC {
        return Err(Error::Index(format!(
            "Not a risearch target index: {}",
            rebuild()
        )));
    }

    let version = u32::from_le_bytes(bytes[8..12].try_into().expect("4 bytes"));
    if version != FORMAT_VERSION {
        return Err(Error::Index(format!(
            "Unsupported target index version {version} in {}",
            rebuild()
        )));
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use std::io::Write;
    use std::ops::Range;
    use std::os::unix::fs::FileTypeExt;
    use std::path::Path;

    use proptest::prelude::*;
    use rkyv::rancor;
    use rkyv::{Archive, Serialize};
    use rstest::{fixture, rstest};
    use tempfile::{tempdir, NamedTempFile};

    use crate::error::{Error, Result};
    use crate::seq::Sequence;
    use crate::types::{Base, Strand};

    use super::{header, TargetIndex, FORMAT_VERSION, HEADER_LEN, SENTINEL};

    #[fixture]
    fn target_index(#[default("t")] id: &str, #[default(1)] len: usize) -> TargetIndex {
        TargetIndex::build(vec![(id.into(), Sequence::from(vec![Base::A; len]))], None).unwrap()
    }

    /// Raw archive layout for forging invalid inputs that `TargetIndex` cannot construct.
    #[derive(Archive, Serialize)]
    struct RawTargetIndex {
        ids: Vec<String>,
        offsets: Vec<u64>,
        sequence: Vec<u8>,
        suffix_array: Vec<u64>,
    }

    /// `count` 1-base targets (`A + sentinel` per target in each strand half).
    #[fixture]
    fn raw_index(#[default(1)] count: usize) -> RawTargetIndex {
        let half = 2 * count;
        RawTargetIndex {
            ids: (1..=count).map(|i| format!("t{i}")).collect(),
            offsets: (0..=count).map(|i| (2 * i) as u64).collect(),
            sequence: [1, 0].repeat(half),
            suffix_array: (0..2 * half as u64).collect(),
        }
    }

    fn image_bytes(version: u32, payload: &[u8]) -> Vec<u8> {
        let mut bytes = header(version).to_vec();
        bytes.extend_from_slice(payload);
        bytes
    }

    fn forged_bytes(version: u32, raw: &RawTargetIndex) -> Vec<u8> {
        let payload = rkyv::to_bytes::<rancor::Error>(raw).unwrap();
        image_bytes(version, payload.as_slice())
    }

    fn open_bytes(bytes: &[u8]) -> Result<TargetIndex> {
        let mut file = NamedTempFile::new().unwrap();
        file.write_all(bytes).unwrap();
        TargetIndex::open(file.path())
    }

    fn open_err(bytes: &[u8]) -> String {
        let Err(err) = open_bytes(bytes) else {
            panic!("expected forged index to be rejected");
        };
        format!("{err:#}")
    }

    fn arbitrary_targets() -> impl Strategy<Value = Vec<(String, Sequence)>> {
        let base = prop_oneof![Just(Base::A), Just(Base::C), Just(Base::G), Just(Base::U)];
        prop::collection::vec(
            ("[a-z0-9_]{1,12}", prop::collection::vec(base, 1..32)),
            1..8,
        )
        .prop_map(|records| {
            records
                .into_iter()
                .map(|(id, bases)| (id, Sequence::from(bases)))
                .collect()
        })
    }

    #[cfg(not(miri))]
    proptest! {
        #![proptest_config(ProptestConfig::with_cases(32))]

        #[test]
        fn build_write_open_roundtrip_and_layout(records in arbitrary_targets()) {
            let index_path = NamedTempFile::new().unwrap().into_temp_path();
            let copy_path = NamedTempFile::new().unwrap().into_temp_path();

            TargetIndex::write(&index_path, || TargetIndex::build(records.clone(), None)).unwrap();
            TargetIndex::write(&copy_path, || TargetIndex::open(&index_path)).unwrap();
            let built = TargetIndex::build(records.clone(), None).unwrap();
            let mapped = TargetIndex::open(&index_path).unwrap();

            prop_assert_eq!(
                fs_err::read(&index_path).unwrap(),
                fs_err::read(&copy_path).unwrap()
            );

            let built_view = built.view();
            let mapped_view = mapped.view();
            prop_assert_eq!(built.target_count(), records.len());
            prop_assert_eq!(mapped.target_count(), records.len());
            prop_assert_eq!(built.offsets(), mapped.offsets());
            prop_assert_eq!(built_view.sequence(), mapped_view.sequence());
            let all = 0..built_view.len();
            prop_assert_eq!(
                built_view.suffix_positions(all.clone()),
                mapped_view.suffix_positions(all)
            );

            let half: usize = records.iter().map(|(_, seq)| seq.len() + 1).sum();
            let mut expected_offsets = vec![0];
            for (i, (id, seq)) in records.iter().enumerate() {
                let start = *expected_offsets.last().unwrap();
                expected_offsets.push(start + seq.len() + 1);
                prop_assert_eq!(built.get_id(i), id.as_str());
                prop_assert_eq!(mapped.get_id(i), id.as_str());

                let expected_fwd: Vec<Base> = seq.iter().rev().copied().collect();
                let expected_rev: Vec<Base> = seq.iter().copied().map(Base::complement).collect();
                prop_assert_eq!(mapped_view.bases_from(start, usize::MAX), expected_fwd);
                prop_assert_eq!(mapped_view.bases_from(half + start, usize::MAX), expected_rev);

                let (len, mid) = (seq.len(), seq.len() / 2);
                prop_assert_eq!(
                    mapped.locate(start + mid..start + len),
                    (i, Strand::Forward, 0..len - mid)
                );
                prop_assert_eq!(
                    mapped.locate(half + start + mid..half + start + len),
                    (i, Strand::Reverse, mid..len)
                );
            }
            prop_assert_eq!(mapped.offsets(), expected_offsets.as_slice());
        }
    }

    /// Two targets of lengths 5 and 3 (half = 10).
    /// Forward: t0 at 0..5 (sentinel 5), t1 at 6..9 (sentinel 9).
    /// Reverse: t0 at 10..15 (sentinel 15), t1 at 16..19 (sentinel 19).
    #[fixture]
    fn two_targets() -> TargetIndex {
        TargetIndex::build(
            vec![
                ("t0".into(), Sequence::from(vec![Base::A; 5])),
                ("t1".into(), Sequence::from(vec![Base::C; 3])),
            ],
            None,
        )
        .unwrap()
    }

    #[rstest]
    #[case::fwd_t0_start(0, (0, Strand::Forward, 3..5))]
    #[case::fwd_t0_last_fit(3, (0, Strand::Forward, 0..2))]
    #[case::fwd_t1_start(6, (1, Strand::Forward, 1..3))]
    #[case::fwd_t1_last_fit(7, (1, Strand::Forward, 0..2))]
    #[case::rev_t0_start(10, (0, Strand::Reverse, 0..2))]
    #[case::rev_t0_mid(12, (0, Strand::Reverse, 2..4))]
    #[case::rev_t1_start(16, (1, Strand::Reverse, 0..2))]
    #[case::rev_t1_last_fit(17, (1, Strand::Reverse, 1..3))]
    fn locate_resolves_split_strand_halves(
        two_targets: TargetIndex,
        #[case] start: usize,
        #[case] expected: (usize, Strand, Range<usize>),
    ) {
        assert_eq!(two_targets.locate(start..start + 2), expected);
    }

    #[rstest]
    #[should_panic(expected = "range is not inside one strand")]
    fn locate_rejects_ranges_outside_one_strand(
        two_targets: TargetIndex,
        #[values(4, 5, 8, 9, 14, 15, 18, 19)] start: usize,
    ) {
        two_targets.locate(start..start + 2);
    }

    // Around the G of AAGCU. The reverse strand reads the complement.
    #[rstest]
    #[case::forward(Strand::Forward, [Base::A, Base::A], [Base::C, Base::U])]
    #[case::reverse(Strand::Reverse, [Base::G, Base::A], [Base::U, Base::U])]
    fn flanks_read_outward_and_stay_inside_the_target(
        #[case] strand: Strand,
        #[case] five_prime: [Base; 2],
        #[case] three_prime: [Base; 2],
    ) {
        let filler = Sequence::from(vec![Base::N; 3]);
        let target = Sequence::try_from(b"AAGCU".as_slice()).unwrap();
        let index = TargetIndex::build(
            vec![
                ("before".into(), filler.clone()),
                ("t".into(), target),
                ("after".into(), filler),
            ],
            None,
        )
        .unwrap();

        for max_len in [1, 2, usize::MAX] {
            let (five, three) = index.flanks(1, strand, 2..3, max_len);
            let len = max_len.min(2);
            assert_eq!(five.collect::<Vec<_>>(), five_prime[..len]);
            assert_eq!(three.collect::<Vec<_>>(), three_prime[..len]);
        }
    }

    #[test]
    fn empty_targets_are_rejected() {
        assert!(matches!(
            TargetIndex::build(Vec::new(), None),
            Err(Error::Input(_))
        ));
    }

    /// Multi-page index: truncating in place would SIGBUS on read instead of failing an assertion.
    #[rstest]
    fn rebuilding_over_an_open_index_keeps_it_readable(
        #[from(target_index)]
        #[with("old", 4096)]
        old: TargetIndex,
        #[from(target_index)]
        #[with("new", 1)]
        new: TargetIndex,
    ) {
        let path = NamedTempFile::new().unwrap().into_temp_path();
        TargetIndex::write(&path, || Ok(old)).unwrap();
        let open = TargetIndex::open(&path).unwrap();

        TargetIndex::write(&path, || Ok(new)).unwrap();

        assert_eq!(open.get_id(0), "old");
        assert_eq!(open.view().bases_from(4097, usize::MAX).len(), 4096);
        assert_eq!(TargetIndex::open(&path).unwrap().get_id(0), "new");
    }

    /// `/dev` takes no sibling temp file, and Linux rejects fsync on `/dev/null`.
    #[rstest]
    fn device_output_is_written_directly(target_index: TargetIndex) {
        TargetIndex::write(Path::new("/dev/null"), || Ok(target_index)).unwrap();
        assert!(fs_err::metadata("/dev/null")
            .unwrap()
            .file_type()
            .is_char_device());
    }

    #[test]
    fn directory_output_is_rejected_without_leaving_temp_files() {
        let dir = tempdir().unwrap();
        let err = TargetIndex::write(dir.path(), || panic!("built for a bad output")).unwrap_err();
        assert!(matches!(err, Error::Output(_)), "{err}");
        assert_eq!(fs_err::read_dir(dir.path()).unwrap().count(), 0);
    }

    #[test]
    fn header_rejects_file_shorter_than_header() {
        assert!(open_err(&[0u8; HEADER_LEN - 1]).contains("too small to hold a header"));
    }

    /// Exactly `HEADER_LEN` bytes clears the size check and fails later on the empty payload.
    #[test]
    fn header_accepts_exact_header_length() {
        let err = open_err(&image_bytes(FORMAT_VERSION, &[]));
        assert!(!err.contains("too small to hold a header"), "{err}");
    }

    #[test]
    fn header_rejects_foreign_magic() {
        assert!(open_err(&[b'x'; HEADER_LEN * 2]).contains("Not a risearch target index"));
    }

    #[rstest]
    #[case(1)]
    #[case(2)]
    #[case(3)]
    #[case(4)]
    fn header_rejects_older_versions(raw_index: RawTargetIndex, #[case] version: u32) {
        let message = open_err(&forged_bytes(version, &raw_index));
        assert!(message.contains(&format!("Unsupported target index version {version}")));
        assert!(message.contains("rebuild the index"));
    }

    #[rstest]
    fn verify_accepts_valid_raw_index(raw_index: RawTargetIndex) {
        open_bytes(&forged_bytes(FORMAT_VERSION, &raw_index)).expect("raw_index is a valid index");
    }

    #[rstest]
    fn verify_rejects_truncated_archive(raw_index: RawTargetIndex) {
        let mut bytes = forged_bytes(FORMAT_VERSION, &raw_index);
        bytes.truncate(bytes.len() - 8);
        assert!(open_err(&bytes).contains("Invalid target index archive"));
    }

    #[test]
    fn verify_rejects_non_archive_payload() {
        let bytes = image_bytes(FORMAT_VERSION, b"not-a-valid-rkyv-archive");
        assert!(open_err(&bytes).contains("Invalid target index archive"));
    }

    #[rstest]
    fn verify_rejects_invalid_symbol_rank(mut raw_index: RawTargetIndex) {
        raw_index.sequence[0] = Base::U.as_u8() + 1;
        assert!(open_err(&forged_bytes(FORMAT_VERSION, &raw_index)).contains("invalid symbol rank"));
    }

    #[rstest]
    #[case::fwd_interior(0)]
    #[case::rev_interior(2)]
    fn verify_rejects_sentinel_inside_target_strand(
        mut raw_index: RawTargetIndex,
        #[case] corrupt_idx: usize,
    ) {
        raw_index.sequence[corrupt_idx] = SENTINEL;
        assert!(
            open_err(&forged_bytes(FORMAT_VERSION, &raw_index))
                .contains("contains an interior sentinel"),
            "byte {corrupt_idx} was accepted"
        );
    }

    #[rstest]
    fn verify_rejects_empty_target_directory(#[with(0)] raw_index: RawTargetIndex) {
        assert!(open_err(&forged_bytes(FORMAT_VERSION, &raw_index)).contains("target count 0"));
    }

    #[rstest]
    fn verify_rejects_offset_count_mismatch(mut raw_index: RawTargetIndex) {
        raw_index.offsets.push(4);
        assert!(
            open_err(&forged_bytes(FORMAT_VERSION, &raw_index)).contains("3 offsets for 1 targets")
        );
    }

    #[rstest]
    fn verify_rejects_nonzero_initial_offset(mut raw_index: RawTargetIndex) {
        raw_index.offsets[0] = 1;
        assert!(
            open_err(&forged_bytes(FORMAT_VERSION, &raw_index)).contains("start at 1, expected 0")
        );
    }

    #[rstest]
    #[case::odd_len(2, 5)]
    #[case::extra_bytes(2, 6)]
    #[case::mul_overflow((1_u64 << 63) + 2, 4)]
    fn verify_rejects_half_not_matching_sequence_length(
        mut raw_index: RawTargetIndex,
        #[case] half: u64,
        #[case] len: usize,
    ) {
        raw_index.offsets[1] = half;
        raw_index.sequence.resize(len, 0);
        raw_index.suffix_array.resize(len, 0);
        assert!(open_err(&forged_bytes(FORMAT_VERSION, &raw_index)).contains("expected half of"));
    }

    #[rstest]
    #[case::past_half(vec![0, 999, 2])]
    #[case::zero_len_first(vec![0, 0, 2])]
    #[case::zero_len_second(vec![0, 2, 2])]
    fn verify_rejects_non_increasing_or_out_of_half_offsets(
        #[with(2)] mut raw_index: RawTargetIndex,
        #[case] offsets: Vec<u64>,
    ) {
        raw_index.offsets = offsets;
        raw_index.sequence.truncate(4);
        raw_index.suffix_array.truncate(4);
        assert!(
            open_err(&forged_bytes(FORMAT_VERSION, &raw_index)).contains("not strictly increasing")
        );
    }

    #[rstest]
    #[case::fwd_interior(1)]
    #[case::fwd_end(3)]
    #[case::rev_interior(5)]
    #[case::rev_end(7)]
    fn verify_rejects_missing_separator_sentinel(
        #[with(2)] mut raw_index: RawTargetIndex,
        #[case] corrupt_idx: usize,
    ) {
        raw_index.sequence[corrupt_idx] = Base::A.as_u8();
        assert!(
            open_err(&forged_bytes(FORMAT_VERSION, &raw_index))
                .contains("missing a separator sentinel"),
            "byte {corrupt_idx} was accepted"
        );
    }

    /// Bounds are enforced at read time by bounded suffix access, so
    /// opening must not pay an O(n) scan of the suffix array.
    #[rstest]
    fn verify_tolerates_out_of_range_suffix_position(mut raw_index: RawTargetIndex) {
        let past_end = raw_index.sequence.len() as u64;
        raw_index.suffix_array[0] = past_end;

        let index = open_bytes(&forged_bytes(FORMAT_VERSION, &raw_index))
            .expect("open tolerates a stale position");
        let data = index.view();
        assert_eq!(data.suffix_positions(0..1), &[past_end]);
        // SAFETY: index 0 is inside the suffix array.
        assert_eq!(unsafe { data.base_unchecked(0, 0) }, None);
    }
}

#[cfg(kani)]
mod kani_proofs {
    use super::*;

    // One valid four-base target block: R(T) + sentinel + C(T) + sentinel for
    // T = AAGC. Distinct strand contents expose an offset/orientation mixup.
    // The suffix array is empty because these proofs exercise only
    // target geometry; no traversal method reads it.
    static SEQUENCE: [u8; 10] = [
        Base::C.as_u8(),
        Base::G.as_u8(),
        Base::A.as_u8(),
        Base::A.as_u8(),
        SENTINEL,
        Base::U.as_u8(),
        Base::U.as_u8(),
        Base::C.as_u8(),
        Base::G.as_u8(),
        SENTINEL,
    ];
    static OFFSETS: [usize; 2] = [0, 5];

    /// Every range inside a strand resolves to its FASTA range, and the flanks of
    /// that FASTA range are the stored bases right beside it.
    #[kani::proof]
    #[kani::unwind(4)]
    fn locate_and_flanks_agree_on_every_range_in_a_strand() {
        let index = TargetIndex {
            repr: Repr::Owned(OwnedIndex {
                ids: Vec::new(),
                offsets: OFFSETS.to_vec(),
                data: IndexedSequence::from_parts(SEQUENCE.to_vec(), Vec::new()),
            }),
        };
        let start: usize = kani::any();
        let end: usize = kani::any();
        kani::assume(start < end);
        kani::assume(end <= 4);
        let (strand, strand_start, bases, fasta) = if kani::any() {
            let bases = [Base::C, Base::G, Base::A, Base::A];
            (Strand::Forward, 0, bases, 4 - end..4 - start)
        } else {
            let bases = [Base::U, Base::U, Base::C, Base::G];
            (Strand::Reverse, 5, bases, start..end)
        };

        assert_eq!(
            index.locate(strand_start + start..strand_start + end),
            (0, strand, fasta.clone())
        );
        let (mut five_prime, mut three_prime) = index.flanks(0, strand, fasta, 1);
        assert_eq!(five_prime.next(), bases.get(end).copied());
        assert_eq!(three_prime.next(), start.checked_sub(1).map(|i| bases[i]));
    }
}
