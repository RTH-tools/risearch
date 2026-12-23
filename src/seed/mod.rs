mod parallel_sa;

#[cfg(test)]
pub(crate) mod reference_tests;

use std::num::NonZeroUsize;
use std::ops::Range;

use crate::config::SeedConfig;
use crate::error::{Error, Result};
use crate::index::sa::IndexedSequence;
use crate::index::store::TargetRegistry;
use crate::seq::Sequence;
use crate::types::{Base, Strand};

use parallel_sa::traverse;

/// A candidate seed match found during suffix array search.
///
/// Query coordinates address the full query sequence. Target coordinates
/// address the strand-selected physical duplex view returned by
/// `TargetRegistry::target(target_idx, strand)`. Both ranges are half-open and
/// always have the same non-zero length.
#[derive(Debug, Clone)]
pub struct SeedHit {
    query_start: usize,
    target_idx: usize,
    target_start: usize,
    len: usize,
    strand: Strand,
}

impl SeedHit {
    pub(crate) fn new(
        query_start: usize,
        target_idx: usize,
        target_start: usize,
        len: usize,
        strand: Strand,
    ) -> Self {
        debug_assert!(len > 0, "seed matches must be non-empty");
        Self {
            query_start,
            target_idx,
            target_start,
            len,
            strand,
        }
    }

    /// Half-open range in the full query sequence.
    #[inline]
    pub(crate) fn query_range(&self) -> Range<usize> {
        self.query_start..self.query_start + self.len
    }

    /// Index of the target in its registry.
    #[inline]
    pub(crate) fn target_idx(&self) -> usize {
        self.target_idx
    }

    /// Half-open range in the strand-selected physical target view.
    #[inline]
    pub(crate) fn target_range(&self) -> Range<usize> {
        self.target_start..self.target_start + self.len
    }

    /// Strand used to select the physical target view containing the match.
    #[inline]
    pub fn strand(&self) -> Strand {
        self.strand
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
        target: &[Base],
        seed_interval: &Range<usize>,
        seed_wobble: bool,
    ) -> bool {
        let pairs = |qi: usize, ti: usize| query[qi].pair_type(target[ti]).is_match(seed_wobble);
        let query_range = self.query_range();
        let target_range = self.target_range();

        if query_range.start > seed_interval.start
            && target_range.start > 0
            && pairs(query_range.start - 1, target_range.start - 1)
        {
            return false;
        }

        if query_range.end < seed_interval.end
            && target_range.end < target.len()
            && pairs(query_range.end, target_range.end)
        {
            return false;
        }

        true
    }
}

/// Stream the seeds selected for extension for one query.
pub fn seed_query<F: FnMut(SeedHit)>(
    full_query: &Sequence,
    targets: &TargetRegistry,
    config: &SeedConfig,
    mut on_seed: F,
) -> Result<()> {
    let (seed_interval, min_seed_len) = config.resolve(full_query.len())?;
    let query = &full_query[seed_interval.clone()];
    let prepared_query = IndexedSequence::from_bases(query, Some(NonZeroUsize::MIN))
        .map_err(|err| Error::Index(format!("building query suffix array: {err}")))?
        .with_min_suffix_len(min_seed_len);
    let query_suffixes = prepared_query.view();
    let tview = targets.view();

    let mut emit = |m: parallel_sa::SeedMatch| {
        // Query SA positions are relative to the seed interval.
        for &query_sa_pos in query_suffixes.suffix_positions(m.query_interval.clone()) {
            let query_start = seed_interval.start + query_sa_pos as usize;

            for &target_sa_pos in tview.suffixes().suffix_positions(m.target_interval.clone()) {
                let Some((target_idx, strand, target_start)) =
                    tview.map_seed_pos(target_sa_pos as usize, m.seed_len)
                else {
                    continue;
                };

                let hit = SeedHit::new(query_start, target_idx, target_start, m.seed_len, strand);
                if config.no_max_prune
                    || hit.is_maximal(
                        full_query,
                        tview.target(target_idx, strand),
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
        tview.suffixes(),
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

    use super::*;

    fn build_targets(fasta: &str) -> TargetRegistry {
        TargetRegistry::build(
            read_sequences_from(fasta.as_bytes(), "inline").unwrap(),
            None,
        )
        .unwrap()
    }

    fn collect(fasta: &str, targets: &TargetRegistry, config: &SeedConfig) -> Vec<SeedHit> {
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
        assert_eq!(seed.target_idx(), 0);
        assert_eq!(seed.target_range(), 0..2);
        assert_eq!(seed.strand(), Strand::Forward);
    }

    #[test]
    fn seed_query_preserves_same_block_coordinates_on_both_strands() {
        let config = SeedConfig {
            seed_length: Some(2),
            seed_wobble: false,
            no_max_prune: true,
            ..Default::default()
        };
        let targets = build_targets(">t1\nAACGU\n");

        let seeds = collect(">q1\nCG\n", &targets, &config);
        assert_eq!(seeds.len(), 2);
        assert!(seeds
            .iter()
            .any(|seed| seed.strand() == Strand::Forward && seed.target_range() == (1..3)));
        assert!(seeds
            .iter()
            .any(|seed| seed.strand() == Strand::Reverse && seed.target_range() == (2..4)));
    }
}
