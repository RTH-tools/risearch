//! Suffix-index construction and borrowed traversal views.
//!
//! A suffix index keeps an indexed sequence and its lexicographically ordered
//! suffix positions together. Consumers must not mix the positions from one
//! index with the sequence from another.

use std::mem::ManuallyDrop;
use std::num::NonZeroUsize;
use std::ops::Range;

use libsais::SuffixArrayConstruction;
use rkyv::bytecheck::Verify;
use rkyv::rancor::{fail, Fallible, Source};
use rkyv::{Archive, Serialize};

use crate::error::Error;
use crate::types::{Base, SYMBOL_COUNT};

/// Separates sequences and sorts before every payload symbol.
pub(super) const SENTINEL: u8 = 0;

const LINEAR_PARTITION_CUTOFF: usize = 128;

/// An owned sequence and its lexicographically ordered suffixes.
///
/// `suffix_array` may contain either every suffix or an order-preserving subset
/// selected for a particular search. Every retained position refers to
/// `sequence`; the two fields therefore form one logical value and must not be
/// separated.
///
/// The sequence is stored as bytes so it can be handed to the archive writer
/// and reinterpreted from a mapping without copying. Each byte is a symbol rank
/// or [`SENTINEL`].
///
/// The archived form always holds the complete suffix array; the subset case
/// below is never archived.
#[derive(Archive, Serialize)]
#[rkyv(bytecheck(verify))]
pub(crate) struct IndexedSequence {
    sequence: Vec<u8>,
    suffix_array: Vec<u64>,
}

impl IndexedSequence {
    /// Index a sequence of bases.
    ///
    /// `threads` is interpreted as in [`Self::build`].
    pub(crate) fn from_bases(bases: &[Base], threads: Option<NonZeroUsize>) -> Result<Self, Error> {
        Self::build(bases.iter().map(|base| base.as_u8()).collect(), threads)
    }

    /// Index a sequence of symbol ranks.
    ///
    /// With OpenMP, `None` uses the default thread count. Without OpenMP,
    /// `threads` is ignored.
    pub(super) fn build(sequence: Vec<u8>, threads: Option<NonZeroUsize>) -> Result<Self, Error> {
        let suffix_array = build_suffix_array(&sequence, threads)?;
        Ok(Self {
            sequence,
            suffix_array,
        })
    }

    /// Retain only suffixes that have at least `min_len` symbols.
    ///
    /// # Panics
    ///
    /// Panics if `min_len` is zero.
    #[must_use]
    pub(crate) fn with_min_suffix_len(mut self, min_len: usize) -> Self {
        assert!(min_len >= 1, "min_len must be at least 1");
        let len = self.sequence.len();
        self.suffix_array
            .retain(|&pos| len - (pos as usize) >= min_len);
        self
    }

    /// Borrow the sequence and its current suffix selection as one view.
    #[inline]
    pub(crate) fn view(&self) -> IndexedSequenceView<'_> {
        IndexedSequenceView::new(&self.sequence, &self.suffix_array)
    }

    #[cfg(kani)]
    pub(super) fn from_parts(sequence: Vec<u8>, suffix_array: Vec<u64>) -> Self {
        Self {
            sequence,
            suffix_array,
        }
    }
}

// SAFETY: accepts an archived suffix index only if `sequence` and
// `suffix_array` have matching lengths.
unsafe impl<C> Verify<C> for ArchivedIndexedSequence
where
    C: Fallible + ?Sized,
    C::Error: Source,
{
    fn verify(&self, _: &mut C) -> Result<(), C::Error> {
        if self.sequence.len() != self.suffix_array.len() {
            fail!(Error::Index(format!(
                "sequence/SA length mismatch (seq={}, sa={})",
                self.sequence.len(),
                self.suffix_array.len()
            )));
        }
        Ok(())
    }
}

const _: () = {
    assert!(cfg!(target_endian = "little"));
    assert!(size_of::<rkyv::primitive::ArchivedU64>() == size_of::<u64>());
    assert!(align_of::<rkyv::primitive::ArchivedU64>() == align_of::<u64>());
};

impl ArchivedIndexedSequence {
    /// Borrow the archived sequence and suffix array as one view.
    #[inline]
    pub(super) fn view(&self) -> IndexedSequenceView<'_> {
        let positions = self.suffix_array.as_slice();
        // SAFETY: an aligned little-endian archived u64 is a native u64 on this target.
        let sa = unsafe { std::slice::from_raw_parts(positions.as_ptr().cast(), positions.len()) };
        IndexedSequenceView::new(self.sequence.as_slice(), sa)
    }
}

/// A borrowed sequence paired with its lexicographically ordered suffixes.
///
/// This is the traversal-facing form of [`IndexedSequence`]. The suffix slice may be
/// an order-preserving subset of the complete suffix array. Every position must
/// still refer to the paired sequence.
#[derive(Clone, Copy)]
pub(crate) struct IndexedSequenceView<'a> {
    sequence: &'a [u8],
    suffix_array: &'a [u64],
}

impl<'a> IndexedSequenceView<'a> {
    fn new(sequence: &'a [u8], suffix_array: &'a [u64]) -> Self {
        Self {
            sequence,
            suffix_array,
        }
    }

    /// Indexed symbols, including separators.
    #[inline]
    pub(super) fn sequence(self) -> &'a [u8] {
        self.sequence
    }

    /// Return the number of retained suffixes.
    #[inline]
    pub(crate) fn len(self) -> usize {
        self.suffix_array.len()
    }

    /// Return whether the view contains no retained suffixes.
    #[inline]
    pub(crate) fn is_empty(self) -> bool {
        self.suffix_array.is_empty()
    }

    /// Return a range of positions in lexicographic suffix order.
    ///
    /// # Panics
    ///
    /// Panics if `interval` is not a valid range within `0..self.len()`.
    #[inline]
    pub(crate) fn suffix_positions(self, interval: Range<usize>) -> &'a [u64] {
        &self.suffix_array[interval]
    }

    /// Up to `max_len` bases starting at `pos`, cut at the next separator.
    #[inline]
    pub(crate) fn bases_from(self, pos: usize, max_len: usize) -> &'a [Base] {
        let ranks = self.sequence.get(pos..).unwrap_or_default();
        let ranks = &ranks[..max_len.min(ranks.len())];
        let separator = ranks.iter().position(|&rank| rank == SENTINEL);
        as_bases(&ranks[..separator.unwrap_or(ranks.len())])
    }

    /// Up to `max_len` bases ending right before `pos`, cut at the previous separator.
    #[inline]
    pub(crate) fn bases_until(self, pos: usize, max_len: usize) -> &'a [Base] {
        let ranks = self.sequence.get(..pos).unwrap_or_default();
        let ranks = &ranks[ranks.len().saturating_sub(max_len)..];
        let separator = ranks.iter().rposition(|&rank| rank == SENTINEL);
        as_bases(&ranks[separator.map_or(0, |i| i + 1)..])
    }

    /// Group the suffixes in `range` by their base at `depth`.
    ///
    /// The returned lookup gives the range of each base, including `Base::N`.
    #[inline]
    pub(crate) fn partition_by_base(
        self,
        range: &Range<usize>,
        depth: usize,
    ) -> impl Fn(Base) -> Range<usize> {
        let ends = self.partition::<SYMBOL_COUNT>(range, depth);
        move |base| {
            // Rank zero is SENTINEL, so every base has a preceding boundary.
            let rank = base.as_usize();
            ends[rank - 1]..ends[rank]
        }
    }

    /// Exclusive end of each symbol's group in suffix-array order.
    /// Suffixes share their first `depth` symbols. Rank zero includes suffixes
    /// that end here. For example, `[0, 1, 1, 3]` in `5..9` gives `[6, 8, 8, 9]`.
    #[inline(always)]
    fn partition<const N: usize>(self, range: &Range<usize>, depth: usize) -> [usize; N] {
        const { assert!(N > 0 && N <= 8 && LINEAR_PARTITION_CUTOFF < 256) }
        let suffixes = self.suffix_positions(range.clone());
        let symbols = self.sequence.get(depth..).unwrap_or_default();
        let symbol = |pos: u64| usize::from(symbols.get(pos as usize).copied().unwrap_or(SENTINEL));

        if suffixes.len() <= LINEAR_PARTITION_CUTOFF {
            // Each byte of `counts` counts one symbol.
            let counts: u64 = suffixes.iter().map(|&pos| 1 << (8 * symbol(pos))).sum();
            let mut end = range.start;
            return std::array::from_fn(|rank| {
                end += usize::from(counts.to_le_bytes()[rank]);
                end
            });
        }

        let mut ends = [range.end; N];
        let largest = suffixes.last().map_or(0, |&last| symbol(last));
        assert!(largest < N, "symbol outside partition alphabet");
        // The largest rank and every higher rank already end at range.end.
        for (rank, end) in ends[..largest].iter_mut().enumerate() {
            // Binary-search for the first symbol greater than each rank.
            *end = range.start + suffixes.partition_point(|&pos| symbol(pos) <= rank);
        }
        ends
    }

    /// Bases of one suffix from `depth` on, up to the next separator.
    ///
    /// # Panics
    ///
    /// Panics if `sa_idx` is out of bounds.
    #[inline(always)]
    pub(crate) fn suffix_bases(
        self,
        sa_idx: usize,
        depth: usize,
    ) -> impl Iterator<Item = Base> + 'a {
        let start = (self.suffix_array[sa_idx] as usize).saturating_add(depth);
        let symbols = self.sequence.get(start..).unwrap_or_default();
        symbols
            .iter()
            .map_while(|&symbol| (symbol != SENTINEL).then(|| Base::from_u8(symbol)))
    }

    /// Read a base at this depth. A separator or the end of the sequence
    /// yields `None`. An ambiguous nucleotide is still `Some(Base::N)`.
    ///
    /// # Safety
    ///
    /// `sa_idx` must be in bounds.
    #[inline(always)]
    pub(crate) unsafe fn base_unchecked(self, sa_idx: usize, depth: usize) -> Option<Base> {
        // SAFETY: the caller guarantees that the suffix index is in bounds.
        let suffix_pos = unsafe { *self.suffix_array.get_unchecked(sa_idx) as usize };
        let symbol = self
            .sequence
            .get(suffix_pos.saturating_add(depth))
            .copied()
            .unwrap_or(SENTINEL);
        (symbol != SENTINEL).then(|| Base::from_u8(symbol))
    }
}

/// View stored ranks without separators as bases.
#[inline]
fn as_bases(ranks: &[u8]) -> &[Base] {
    // SAFETY: both callers cut `ranks` at separators. Every other stored byte is
    // a `Base` rank: `build` receives only ranks and `ArchivedOwnedIndex::verify`
    // bounds a mapped file's bytes. `Base` has the layout of a u8.
    unsafe { std::slice::from_raw_parts(ranks.as_ptr().cast::<Base>(), ranks.len()) }
}

fn build_suffix_array(symbols: &[u8], threads: Option<NonZeroUsize>) -> Result<Vec<u64>, Error> {
    #[cfg(feature = "openmp")]
    let sa_raw = {
        // Cap at u16::MAX, the libsais count width.
        let thread_count = match threads {
            Some(n) => libsais::ThreadCount::fixed(n.get().min(u16::MAX as usize) as u16),
            None => libsais::ThreadCount::openmp_default(),
        };
        SuffixArrayConstruction::for_text(symbols)
            .in_owned_buffer()
            .multi_threaded(thread_count)
            .run()
            .map_err(|e| Error::Index(format!("{e:?}")))?
    };

    #[cfg(not(feature = "openmp"))]
    let sa_raw = {
        let _ = threads; // thread count only applies with the `openmp` feature
        SuffixArrayConstruction::for_text(symbols)
            .in_owned_buffer()
            .single_threaded()
            .run()
            .map_err(|e| Error::Index(format!("{e:?}")))?
    };

    let mut sa: ManuallyDrop<Vec<i64>> = ManuallyDrop::new(sa_raw.into_vec());
    // SAFETY: libsais positions are non-negative, and i64 and u64 share size and alignment.
    Ok(unsafe { Vec::from_raw_parts(sa.as_mut_ptr().cast::<u64>(), sa.len(), sa.capacity()) })
}

#[cfg(test)]
mod tests {
    use rkyv::rancor::{self, BoxedError};

    use super::*;

    #[test]
    fn partition_splits_by_symbol() {
        let index = IndexedSequence::build(vec![1, 3, 2, 5, SENTINEL], None).unwrap();
        let view = index.view();
        assert_eq!(view.partition::<6>(&(0..view.len()), 0), [1, 2, 3, 4, 4, 5]);
        assert_eq!(view.partition::<6>(&(2..2), 0), [2; 6]);
    }

    #[test]
    fn partition_matches_a_linear_scan_on_both_sides_of_the_cutoff() {
        let sequence: Vec<_> = (1u8..=3)
            .cycle()
            .take(LINEAR_PARTITION_CUTOFF + 1)
            .flat_map(|symbol| [2, symbol])
            .collect();
        let index = IndexedSequence::build(sequence, None).unwrap();
        let view = index.view();
        let ends = view.partition::<4>(&(0..view.len()), 0);
        assert!(ends[2] - ends[1] > LINEAR_PARTITION_CUTOFF);

        for len in [1, LINEAR_PARTITION_CUTOFF, LINEAR_PARTITION_CUTOFF + 1] {
            let range = ends[1]..ends[1] + len;
            let mut expected = [range.start; 4];
            for &pos in view.suffix_positions(range.clone()) {
                let symbol = view
                    .sequence()
                    .get(pos as usize + 1)
                    .copied()
                    .unwrap_or(SENTINEL);
                for end in &mut expected[usize::from(symbol)..] {
                    *end += 1;
                }
            }
            assert_eq!(view.partition::<4>(&range, 1), expected, "{len} suffixes");
        }
    }

    #[test]
    fn base_windows_stop_at_separators_and_at_their_length() {
        // AC | GUN |
        let view = IndexedSequenceView::new(&[1, 2, SENTINEL, 3, 5, 4, SENTINEL], &[]);
        assert_eq!(view.bases_from(3, usize::MAX), [Base::G, Base::U, Base::N]);
        assert_eq!(view.bases_from(3, 2), [Base::G, Base::U]);
        assert_eq!(view.bases_until(6, usize::MAX), [Base::G, Base::U, Base::N]);
        assert_eq!(view.bases_until(6, 2), [Base::U, Base::N]);
        assert_eq!(view.bases_until(2, 9), [Base::A, Base::C]);

        // On a separator, at the edges and past the end there is nothing to read.
        assert!(view.bases_from(2, 5).is_empty());
        assert!(view.bases_from(8, 1).is_empty());
        assert!(view.bases_until(3, 5).is_empty());
        assert!(view.bases_until(0, 1).is_empty());
        assert!(view.bases_until(8, 1).is_empty());
    }

    #[test]
    fn archived_verify_rejects_sequence_sa_length_mismatch() {
        let forged = IndexedSequence {
            sequence: vec![1, SENTINEL],
            suffix_array: vec![0],
        };
        let bytes = rkyv::to_bytes::<rancor::Error>(&forged).unwrap();
        let Err(err) = rkyv::access::<ArchivedIndexedSequence, BoxedError>(&bytes) else {
            panic!("accepted mismatched sequence and suffix array lengths");
        };
        assert!(err.to_string().contains("sequence/SA length mismatch"));
    }
}
