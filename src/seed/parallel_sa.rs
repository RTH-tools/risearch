//! Finds seeds by walking the query and target suffix arrays together.

use std::ops::Range;

use crate::config::SeedConfig;
use crate::index::IndexedSequenceView;
use crate::types::{Base, PairType};

use super::SeedHit;

/// Calls `on_match` for every seed selected for extension.
/// `query` is an index of just the `seed_interval`.
pub(super) fn traverse<F: FnMut(SeedHit)>(
    query: IndexedSequenceView<'_>,
    target: IndexedSequenceView<'_>,
    seed_interval: Range<usize>,
    min_len: usize,
    config: &SeedConfig,
    on_match: &mut F,
) {
    let (query_sa, target_sa) = (0..query.len(), 0..target.len());
    let mut traverser = ParallelSaTraverser {
        query,
        target,
        interval_start: seed_interval.start,
        min_len,
        max_len: seed_interval.len(),
        max_mismatches: config.max_mismatches,
        min_prefix: config.min_prefix_matches,
        min_suffix: config.min_suffix_matches,
        no_max_prune: config.no_max_prune,
        on_match,
    };
    if config.seed_wobble {
        traverser.recurse::<true>(query_sa, target_sa, 0, 0, 0);
    } else {
        traverser.recurse::<false>(query_sa, target_sa, 0, 0, 0);
    }
}

struct ParallelSaTraverser<'a, F: FnMut(SeedHit)> {
    query: IndexedSequenceView<'a>,
    target: IndexedSequenceView<'a>,
    interval_start: usize,
    min_len: usize,
    max_len: usize,
    max_mismatches: usize,
    min_prefix: usize,
    min_suffix: usize,
    no_max_prune: bool,
    on_match: &'a mut F,
}

impl<F: FnMut(SeedHit)> ParallelSaTraverser<'_, F> {
    fn recurse<const WOBBLE: bool>(
        &mut self,
        query_sa: Range<usize>,
        target_sa: Range<usize>,
        depth: usize,
        streak: usize,
        mismatches: usize,
    ) {
        if self.should_emit(depth, streak, mismatches) {
            self.report::<WOBBLE>(query_sa.clone(), target_sa.clone(), depth);
        }
        if query_sa.len() == 1 && target_sa.len() == 1 {
            self.scan::<WOBBLE>(query_sa, target_sa, depth, streak, mismatches);
            return;
        }

        let query_groups = self.query.partition(&query_sa, depth);
        let target_groups = self.target.partition(&target_sa, depth);
        for q in Base::CONCRETE {
            for t in Base::CONCRETE {
                let (query_sa, target_sa) = (query_groups(q), target_groups(t));
                if query_sa.is_empty() || target_sa.is_empty() {
                    continue;
                }
                let next = self.next_column::<WOBBLE>(q, t, depth, streak, mismatches);
                if let Some((streak, mismatches)) = next {
                    self.recurse::<WOBBLE>(query_sa, target_sa, depth + 1, streak, mismatches);
                }
            }
        }
    }

    /// Only one suffix left on each side, so compare them directly.
    #[inline(always)]
    fn scan<const WOBBLE: bool>(
        &mut self,
        query_sa: Range<usize>,
        target_sa: Range<usize>,
        mut depth: usize,
        mut streak: usize,
        mut mismatches: usize,
    ) {
        let query_bases = self.query.suffix_bases(query_sa.start, depth);
        let target_bases = self.target.suffix_bases(target_sa.start, depth);
        for (q, t) in query_bases.zip(target_bases) {
            let next = self.next_column::<WOBBLE>(q, t, depth, streak, mismatches);
            let Some(next) = next else { return };
            (streak, mismatches) = next;
            depth += 1;
            if self.should_emit(depth, streak, mismatches) {
                self.report::<WOBBLE>(query_sa.clone(), target_sa.clone(), depth);
            }
        }
    }

    /// The new streak and mismatch count, or `None` if this column can't be added.
    #[inline(always)]
    fn next_column<const WOBBLE: bool>(
        &self,
        query_base: Base,
        target_base: Base,
        depth: usize,
        streak: usize,
        mismatches: usize,
    ) -> Option<(usize, usize)> {
        match query_base.pair_type(target_base) {
            PairType::Ambiguous => None,
            pair if pair.is_match(WOBBLE) => self
                .can_match(streak, mismatches)
                .then_some((streak + 1, mismatches)),
            _ => self
                .can_mismatch(depth, streak, mismatches)
                .then_some((0, mismatches + 1)),
        }
    }

    /// After a mismatch, `min_len` pairs in a row would be a seed of their own.
    #[inline(always)]
    fn can_match(&self, streak: usize, mismatches: usize) -> bool {
        mismatches == 0 || streak + 1 < self.min_len
    }

    /// Not right after a perfect seed, and only if the suffix still fits.
    #[inline(always)]
    fn can_mismatch(&self, depth: usize, streak: usize, mismatches: usize) -> bool {
        mismatches < self.max_mismatches
            && depth >= self.min_prefix
            && streak < self.min_len
            && self.min_suffix < self.max_len - depth
    }

    #[inline(always)]
    fn should_emit(&self, depth: usize, streak: usize, mismatches: usize) -> bool {
        depth >= self.min_len && (mismatches == 0 || streak >= self.min_suffix)
    }

    /// Skips seeds that can still grow by a pair, unless `no_max_prune` is set.
    #[inline(never)]
    fn report<const WOBBLE: bool>(
        &mut self,
        query_sa: Range<usize>,
        target_sa: Range<usize>,
        len: usize,
    ) {
        // One bit per base that pairs with `base`.
        let partners = |base: Option<Base>| -> u8 {
            base.map_or(0, |q| {
                Base::CONCRETE
                    .into_iter()
                    .filter(|&t| q.pair_type(t).is_match(WOBBLE))
                    .map(|t| 1 << t.as_u8())
                    .sum()
            })
        };
        let pairs = |mask: u8, base: Option<Base>| base.is_some_and(|t| mask >> t.as_u8() & 1 != 0);

        for query_pos in self.query.suffix_positions(query_sa) {
            let query_start = self.interval_start + query_pos;
            let before = partners(self.query.base_before(query_pos));
            let after = partners(self.query.base_at(query_pos + len));
            let prune = !self.no_max_prune && before | after != 0;

            for target_start in self.target.suffix_positions(target_sa.clone()) {
                // `|` beats `||` on mismatch searches.
                let can_grow = || {
                    pairs(before, self.target.base_before(target_start))
                        | pairs(after, self.target.base_at(target_start + len))
                };
                if !(prune && can_grow()) {
                    (self.on_match)(SeedHit {
                        query_start,
                        target_start,
                        len,
                    });
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::index::IndexedSequence;
    use crate::seq::Sequence;
    use crate::types::Base;

    use super::*;

    #[test]
    fn rules_at_their_limits() {
        let seq = Sequence::from(vec![Base::A, Base::C]);
        let prepared = IndexedSequence::from_bases(&seq).unwrap();
        let view = prepared.view();
        let mut sink = |_: SeedHit| {};
        let traverser = ParallelSaTraverser {
            query: view,
            target: view,
            interval_start: 0,
            min_len: 4,
            max_len: 8,
            max_mismatches: 2,
            min_prefix: 1,
            min_suffix: 3,
            no_max_prune: false,
            on_match: &mut sink,
        };

        assert!(traverser.can_match(3, 0));
        assert!(traverser.can_match(2, 1));
        assert!(!traverser.can_match(3, 1), "completes a perfect seed");

        assert!(traverser.can_mismatch(1, 1, 0));
        assert!(!traverser.can_mismatch(0, 0, 0), "inside the prefix");
        assert!(traverser.can_mismatch(4, 3, 1));
        assert!(!traverser.can_mismatch(4, 3, 2), "over the budget");
        assert!(!traverser.can_mismatch(4, 4, 0), "follows a perfect seed");
        assert!(!traverser.can_mismatch(5, 3, 1), "no room for the suffix");

        assert!(traverser.should_emit(4, 4, 0));
        assert!(!traverser.should_emit(3, 3, 0), "too short");
        assert!(traverser.should_emit(5, 3, 1));
        assert!(!traverser.should_emit(5, 2, 1), "suffix not reached");
    }

    #[test]
    fn implicit_sentinel_stops_descent_at_sequence_end() {
        let len = 40;
        let query = vec![Base::A; len];
        let target = vec![Base::U; len];
        let prepared_query = IndexedSequence::from_bases(&query).unwrap();
        let prepared_target = IndexedSequence::from_bases(&target).unwrap();
        let query_suffixes = prepared_query.view();
        let target_suffixes = prepared_target.view();
        let mut emitted_lengths = Vec::new();

        // All suffixes are kept, so one of them ends at every depth.
        assert_eq!(query_suffixes.len(), len);
        traverse(
            query_suffixes,
            target_suffixes,
            0..len,
            len,
            &SeedConfig {
                min_suffix_matches: 0,
                ..Default::default()
            },
            &mut |seed| emitted_lengths.push(seed.len),
        );

        assert_eq!(emitted_lengths, [len]);
    }

    #[test]
    fn scan_does_not_repeat_a_seed() {
        // The first bases differ, so one suffix is left on each side after one column.
        let q_seq = Sequence::from(vec![Base::A, Base::C]);
        let t_seq = Sequence::from(vec![Base::U, Base::G]);
        let prepared_query = IndexedSequence::from_bases(&q_seq).unwrap();
        let prepared_target = IndexedSequence::from_bases(&t_seq).unwrap();

        let config = SeedConfig {
            seed_wobble: false,
            no_max_prune: true,
            ..Default::default()
        };
        let mut seen = std::collections::HashSet::new();
        traverse(
            prepared_query.view(),
            prepared_target.view(),
            0..2,
            1,
            &config,
            &mut |seed| {
                let place = (seed.query_start, seed.target_start, seed.len);
                assert!(seen.insert(place), "reported twice: {seed:?}");
            },
        );
        assert_eq!(seen.len(), 3);
    }
}
