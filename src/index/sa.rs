//! Suffix-index construction and borrowed traversal views.
//!
//! A suffix index keeps an indexed sequence and its lexicographically ordered
//! suffix positions together. Consumers must not mix the positions from one
//! index with the sequence from another.

use std::mem::ManuallyDrop;
use std::num::NonZeroUsize;
use std::ops::Range;

use libsais::SuffixArrayConstruction;

use crate::error::Error;
use crate::types::Base;

/// Separates strands and sorts before every nucleotide.
pub(super) const SENTINEL: u8 = 0;

/// An owned sequence and the lexicographically ordered suffixes built over it.
///
/// `suffix_array` may contain either every suffix or an order-preserving subset
/// selected for a particular search. Every retained position refers to
/// `sequence`; the two fields therefore form one logical value and must not be
/// separated.
///
/// The sequence is stored as bytes so it can be handed to the archive writer
/// and reinterpreted from a mapping without copying. Each byte is a base rank
/// or [`SENTINEL`].
///
/// This is the in-memory form only. The persisted form lives in
/// [`crate::index::archive`] and always holds the complete suffix array; the
/// subset case below is never archived.
pub(crate) struct SuffixIndex {
    pub(super) sequence: Vec<u8>,
    pub(super) suffix_array: Vec<u64>,
}

/// A borrowed sequence paired with its lexicographically ordered suffixes.
///
/// This is the traversal-facing form of [`SuffixIndex`]. The suffix slice may be
/// an order-preserving subset of the complete suffix array. Every position must
/// still refer to the paired sequence.
#[derive(Clone, Copy)]
pub(crate) struct SuffixIndexView<'a> {
    sequence: &'a [u8],
    suffix_array: &'a [u64],
}

impl<'a> SuffixIndexView<'a> {
    pub(super) fn new(sequence: &'a [u8], suffix_array: &'a [u64]) -> Self {
        Self {
            sequence,
            suffix_array,
        }
    }

    /// Indexed symbols, including separators.
    #[inline]
    pub(crate) fn sequence(self) -> &'a [u8] {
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

    /// Read a base at this depth. A separator or the end of the sequence
    /// yields `None`. An ambiguous nucleotide is still `Some(Base::N)`.
    ///
    /// # Safety
    ///
    /// `sa_idx` must be in bounds.
    #[inline(always)]
    pub(crate) unsafe fn base_unchecked(self, sa_idx: usize, depth: usize) -> Option<Base> {
        // SAFETY: the caller guarantees that the suffix index is in bounds.
        Base::from_symbol(unsafe { self.symbol_unchecked(sa_idx, depth) })
    }

    /// Read the rank for suffix ordering, or [`SENTINEL`] past the end.
    ///
    /// # Safety
    ///
    /// `sa_idx` must be in bounds.
    #[inline(always)]
    pub(crate) unsafe fn symbol_unchecked(self, sa_idx: usize, depth: usize) -> u8 {
        let suffix_pos = unsafe { *self.suffix_array.get_unchecked(sa_idx) as usize };
        self.sequence
            .get(suffix_pos.saturating_add(depth))
            .copied()
            .unwrap_or(SENTINEL)
    }
}

impl SuffixIndex {
    /// Build the complete suffix array over exactly `sequence`.
    ///
    /// Callers supply any separators required by their layout.
    ///
    /// When the `openmp` feature is enabled, `threads` selects the libsais
    /// worker count and `None` uses the OpenMP default. Without that feature,
    /// `threads` is ignored.
    ///
    /// # Errors
    ///
    /// Returns an error if libsais cannot construct the suffix array.
    pub(super) fn build(sequence: Vec<u8>, threads: Option<NonZeroUsize>) -> Result<Self, Error> {
        let suffix_array = build_suffix_array(&sequence, threads)?;
        Ok(Self {
            sequence,
            suffix_array,
        })
    }

    /// Build the seed-traversal index over `seed`, terminated by [`SENTINEL`].
    ///
    /// Suffixes too short to reach `min_len` are dropped, which also drops the
    /// terminal sentinel suffix. `min_len` must be at least 1.
    ///
    /// # Errors
    ///
    /// Returns an error if libsais cannot construct the suffix array.
    pub(crate) fn build_for_seed(seed: &[Base], min_len: usize) -> Result<Self, Error> {
        let mut sequence = Vec::with_capacity(seed.len() + 1);
        sequence.extend(seed.iter().map(|base| base.as_u8()));
        sequence.push(SENTINEL);

        // A per-query seed is tens of bases; an OpenMP team would cost more than the sort.
        let mut index = Self::build(sequence, Some(NonZeroUsize::MIN))?;
        let max_valid_start = seed.len().saturating_sub(min_len) as u64;
        index
            .suffix_array
            .retain(|&position| position <= max_valid_start);
        Ok(index)
    }

    /// Borrow the sequence and its current suffix selection as one view.
    #[inline]
    pub(crate) fn view(&self) -> SuffixIndexView<'_> {
        SuffixIndexView::new(&self.sequence, &self.suffix_array)
    }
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
