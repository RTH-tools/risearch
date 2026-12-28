mod parallel_sa;

#[cfg(test)]
pub(crate) mod reference_tests;

use std::ops::Range;

use crate::config::SeedConfig;
use crate::error::Result;
use crate::index::{IndexedSequence, TargetIndex};
use crate::seq::Sequence;

use parallel_sa::traverse;

/// A candidate seed match found during suffix array search.
///
/// Query coordinates address the full query sequence. Target coordinates
/// address the stored sequence of the [`TargetIndex`], whose `locate` resolves
/// them to a target, strand and FASTA range. Both ranges are half-open and
/// always have the same non-zero length.
#[derive(Debug, Clone)]
pub struct SeedHit {
    pub(crate) query_start: usize,
    pub(crate) target_start: usize,
    pub(crate) len: usize,
}

impl SeedHit {
    /// Half-open range in the full query sequence.
    #[inline]
    pub(crate) fn query_range(&self) -> Range<usize> {
        self.query_start..self.query_start + self.len
    }

    /// Half-open range in the stored target sequence.
    #[inline]
    pub(crate) fn target_range(&self) -> Range<usize> {
        self.target_start..self.target_start + self.len
    }
}

/// Stream the seeds selected for extension for one query.
pub fn seed_query<F: FnMut(SeedHit)>(
    full_query: &Sequence,
    targets: &TargetIndex,
    config: &SeedConfig,
    mut on_seed: F,
) -> Result<()> {
    let (seed_interval, min_seed_len) = config.resolve(full_query.len())?;
    let query = IndexedSequence::from_bases(&full_query[seed_interval.clone()])?
        .with_min_suffix_len(min_seed_len);

    traverse(
        query.view(),
        targets.view(),
        seed_interval,
        min_seed_len,
        config,
        &mut on_seed,
    );
    Ok(())
}
