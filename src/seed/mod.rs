mod parallel_sa;

#[cfg(test)]
pub(crate) mod reference_tests;

use std::num::NonZeroUsize;
use std::ops::Range;

use crate::config::SeedConfig;
use crate::error::{Error, Result};
use crate::index::{IndexedSequence, IndexedSequenceView, TargetIndex};
use crate::seq::Sequence;
use crate::types::Base;

use parallel_sa::traverse;

/// A candidate seed match found during suffix array search.
///
/// Query coordinates address the full query sequence. Target coordinates
/// address the stored sequence of the [`TargetIndex`], whose `locate` resolves
/// them to a target, strand and FASTA range. Both ranges are half-open and
/// always have the same non-zero length.
#[derive(Debug, Clone)]
pub struct SeedHit {
    query_start: usize,
    target_start: usize,
    len: usize,
}

impl SeedHit {
    pub(crate) fn new(query_start: usize, target_start: usize, len: usize) -> Self {
        debug_assert!(len > 0, "seed matches must be non-empty");
        Self {
            query_start,
            target_start,
            len,
        }
    }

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

    /// Whether the match cannot be grown by one more pairing column on either
    /// side. A non-maximal seed is a shorter copy of a longer one, so extending
    /// it only rediscovers the same duplex.
    ///
    /// `query` and `target` are the same views seeding used; `seed_interval`
    /// bounds the query region seeds were drawn from.
    pub(crate) fn is_maximal(
        &self,
        query: &[Base],
        target: IndexedSequenceView<'_>,
        seed_interval: &Range<usize>,
        seed_wobble: bool,
    ) -> bool {
        // The neighbor is empty at the edge of a strand.
        let pairs = |qi: usize, neighbor: &[Base]| {
            neighbor
                .iter()
                .any(|&t| query[qi].pair_type(t).is_match(seed_wobble))
        };
        let query_range = self.query_range();
        let target_range = self.target_range();

        if query_range.start > seed_interval.start
            && pairs(
                query_range.start - 1,
                target.bases_until(target_range.start, 1),
            )
        {
            return false;
        }

        if query_range.end < seed_interval.end
            && pairs(query_range.end, target.bases_from(target_range.end, 1))
        {
            return false;
        }

        true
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
    let query = &full_query[seed_interval.clone()];
    let prepared_query = IndexedSequence::from_bases(query, Some(NonZeroUsize::MIN))
        .map_err(|err| Error::Index(format!("building query suffix array: {err}")))?
        .with_min_suffix_len(min_seed_len);
    let query_suffixes = prepared_query.view();
    let target_suffixes = targets.view();

    let mut emit = |m: parallel_sa::SeedMatch| {
        // Query SA positions are relative to the seed interval.
        for &query_sa_pos in query_suffixes.suffix_positions(m.query_interval.clone()) {
            let query_start = seed_interval.start + query_sa_pos as usize;

            for &target_sa_pos in target_suffixes.suffix_positions(m.target_interval.clone()) {
                let hit = SeedHit::new(query_start, target_sa_pos as usize, m.seed_len);
                if config.no_max_prune
                    || hit.is_maximal(
                        full_query,
                        target_suffixes,
                        &seed_interval,
                        config.seed_wobble,
                    )
                {
                    on_seed(hit);
                }
            }
        }
    };
    traverse(
        query_suffixes,
        target_suffixes,
        min_seed_len,
        query.len(),
        config,
        &mut emit,
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::fastx::read_sequences_from;
    use crate::types::Strand;

    use super::*;

    fn build_targets(fasta: &str) -> TargetIndex {
        TargetIndex::build(
            read_sequences_from(fasta.as_bytes(), "inline").unwrap(),
            None,
        )
        .unwrap()
    }

    fn collect(fasta: &str, targets: &TargetIndex, config: &SeedConfig) -> Vec<SeedHit> {
        let queries = read_sequences_from(fasta.as_bytes(), "inline").unwrap();
        let mut hits = Vec::new();
        seed_query(&queries[0].1, targets, config, |h| hits.push(h)).unwrap();
        hits
    }

    #[test]
    fn seed_query_maps_seed_interval_back_to_full_query_coordinates() {
        let config = SeedConfig {
            seed_start: Some(3),
            seed_end: Some(4),
            seed_length: Some(2),
            seed_wobble: false,
            no_max_prune: true,
            ..Default::default()
        };
        let targets = build_targets(">t1\nGU\n");

        let seeds = collect(">q1\nGGAC\n", &targets, &config);
        assert_eq!(seeds.len(), 1);

        let seed = &seeds[0];
        assert_eq!(seed.query_range(), 2..4);
        assert_eq!(
            targets.locate(seed.target_range()),
            (0, Strand::Forward, 0..2)
        );
    }

    #[test]
    fn seed_query_finds_a_palindromic_site_on_both_strands() {
        let config = SeedConfig {
            seed_length: Some(2),
            seed_wobble: false,
            no_max_prune: true,
            ..Default::default()
        };
        let targets = build_targets(">t1\nAACGU\n");

        let seeds = collect(">q1\nCG\n", &targets, &config);
        let mut sites: Vec<_> = seeds
            .iter()
            .map(|seed| targets.locate(seed.target_range()))
            .collect();
        sites.sort_by_key(|&(_, strand, _)| strand);
        assert_eq!(
            sites,
            [(0, Strand::Forward, 2..4), (0, Strand::Reverse, 2..4)]
        );
    }
}
