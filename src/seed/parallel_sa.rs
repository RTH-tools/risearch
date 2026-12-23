//! Parallel suffix-array traversal kernel for seed search.

use std::ops::Range;

use crate::config::SeedConfig;
use crate::index::sa::IndexedSequenceView;
use crate::types::Base;

/// A raw seed candidate emitted by the parallel SA traversal.
#[derive(Debug, Clone)]
pub(super) struct SeedMatch {
    pub query_interval: Range<usize>,
    pub target_interval: Range<usize>,
    pub seed_len: usize,
}

pub(super) fn traverse<F: FnMut(SeedMatch)>(
    query: IndexedSequenceView<'_>,
    target: IndexedSequenceView<'_>,
    min_len: usize,
    max_len: usize,
    config: &SeedConfig,
    on_match: &mut F,
) {
    if min_len > max_len || query.is_empty() || target.is_empty() {
        return;
    }

    let mut traverser = ParallelSaTraverser {
        query,
        target,
        min_len,
        max_len,
        max_mm: config.max_mismatches,
        min_prefix: config.min_prefix_matches,
        min_suffix: config.min_suffix_matches,
        on_match,
    };
    let q_range = 0..traverser.query.len();
    let t_range = 0..traverser.target.len();

    if config.seed_wobble {
        traverser.recurse::<true>(&q_range, &t_range, 0, 0, 0);
    } else {
        traverser.recurse::<false>(&q_range, &t_range, 0, 0, 0);
    }
}

struct ParallelSaTraverser<'a, F: FnMut(SeedMatch)> {
    query: IndexedSequenceView<'a>,
    target: IndexedSequenceView<'a>,
    min_len: usize,
    max_len: usize,
    max_mm: usize,
    min_prefix: usize,
    min_suffix: usize,
    on_match: &'a mut F,
}

impl<F: FnMut(SeedMatch)> ParallelSaTraverser<'_, F> {
    #[inline(always)]
    fn should_emit(&self, depth: usize, match_streak: usize, mm_count: usize) -> bool {
        // Interrupted seeds must not contain a complete perfect sub-seed.
        // can_mismatch_next prevents crossing such a run internally; this
        // condition also excludes it at the trailing end.
        depth >= self.min_len
            && depth <= self.max_len
            && (mm_count == 0 || (match_streak >= self.min_suffix && match_streak < self.min_len))
    }

    #[inline(always)]
    fn can_mismatch_next(&self, depth: usize, match_streak: usize, mm_count: usize) -> bool {
        let next_depth = depth + 1;
        self.max_mm > 0
            && mm_count < self.max_mm
            && next_depth > self.min_prefix
            && match_streak < self.min_len
            && self.max_len - next_depth >= self.min_suffix
    }
    #[inline(always)]
    fn recurse<const WOBBLE: bool>(
        &mut self,
        query_sa: &Range<usize>,
        target_sa: &Range<usize>,
        depth: usize,
        match_streak: usize,
        mm_count: usize,
    ) {
        if self.should_emit(depth, match_streak, mm_count) {
            (self.on_match)(SeedMatch {
                query_interval: query_sa.start..query_sa.end,
                target_interval: target_sa.start..target_sa.end,
                seed_len: depth,
            });
        }

        if depth >= self.max_len {
            return;
        }

        if query_sa.len() == 1 && target_sa.len() == 1 {
            self.recurse_singleton::<WOBBLE>(
                query_sa.start,
                target_sa.start,
                depth,
                match_streak,
                mm_count,
            );
            return;
        }
        if query_sa.len() == 1 {
            self.recurse_half_singleton::<WOBBLE, true>(
                query_sa.start,
                target_sa,
                depth,
                match_streak,
                mm_count,
            );
            return;
        }
        if target_sa.len() == 1 {
            self.recurse_half_singleton::<WOBBLE, false>(
                target_sa.start,
                query_sa,
                depth,
                match_streak,
                mm_count,
            );
            return;
        }

        let query_groups = self.query.partition_by_base(query_sa, depth);
        let target_groups = self.target.partition_by_base(target_sa, depth);

        let next_depth = depth + 1;
        let ms = match_streak + 1;
        let can_mm = self.can_mismatch_next(depth, match_streak, mm_count);

        for query_base in Base::CONCRETE {
            let q = query_groups(query_base);
            if q.is_empty() {
                continue;
            }

            for target_base in Base::CONCRETE {
                let t = target_groups(target_base);
                if t.is_empty() {
                    continue;
                }

                if query_base.pair_type(target_base).is_match(WOBBLE) {
                    self.recurse::<WOBBLE>(&q, &t, next_depth, ms, mm_count);
                } else if can_mm {
                    self.recurse::<WOBBLE>(&q, &t, next_depth, 0, mm_count + 1);
                }
            }
        }
    }

    /// Half-singleton: one SA interval has a single entry, the other has multiple.
    /// `Q_SINGLETON=true` -> query is the single entry, partition target.
    /// `Q_SINGLETON=false` -> target is the single entry, partition query.
    #[inline(always)]
    fn recurse_half_singleton<const WOBBLE: bool, const Q_SINGLETON: bool>(
        &mut self,
        singleton_sa_idx: usize,
        multi_sa: &Range<usize>,
        depth: usize,
        match_streak: usize,
        mm_count: usize,
    ) {
        let (singleton, multi) = if Q_SINGLETON {
            (self.query, self.target)
        } else {
            (self.target, self.query)
        };

        // SAFETY: traversal intervals only contain valid SA indices.
        let Some(singleton_base) = (unsafe { singleton.base_unchecked(singleton_sa_idx, depth) })
        else {
            return;
        };
        if singleton_base == Base::N {
            return;
        }

        let groups = multi.partition_by_base(multi_sa, depth);
        let d1 = depth + 1;
        let can_mm = self.can_mismatch_next(depth, match_streak, mm_count);
        let singleton_range = singleton_sa_idx..singleton_sa_idx + 1;
        let ms = match_streak + 1;
        let mm1 = mm_count + 1;

        for multi_base in Base::CONCRETE {
            let multi_range = groups(multi_base);
            if multi_range.is_empty() {
                continue;
            }
            let (query_sa, target_sa) = if Q_SINGLETON {
                (&singleton_range, &multi_range)
            } else {
                (&multi_range, &singleton_range)
            };
            if singleton_base.pair_type(multi_base).is_match(WOBBLE) {
                self.recurse::<WOBBLE>(query_sa, target_sa, d1, ms, mm_count);
            } else if can_mm {
                self.recurse::<WOBBLE>(query_sa, target_sa, d1, 0, mm1);
            }
        }
    }

    /// Both-singleton fast path: tight linear scan when both SA intervals have one entry.
    ///
    /// Assumes the caller already handled emission at the current depth, then advances
    /// linearly and emits only for newly reached depths.
    #[inline(always)]
    fn recurse_singleton<const WOBBLE: bool>(
        &mut self,
        query_sa_idx: usize,
        target_sa_idx: usize,
        mut depth: usize,
        mut match_streak: usize,
        mut mm_count: usize,
    ) {
        loop {
            if depth >= self.max_len {
                return;
            }

            let d1 = depth + 1;
            let can_mm = self.can_mismatch_next(depth, match_streak, mm_count);

            // SAFETY: traversal intervals only contain valid SA indices.
            let q = unsafe { self.query.base_unchecked(query_sa_idx, depth) };
            let t = unsafe { self.target.base_unchecked(target_sa_idx, depth) };
            let (Some(query_base), Some(target_base)) = (q, t) else {
                return;
            };
            if query_base == Base::N || target_base == Base::N {
                return;
            }

            if query_base.pair_type(target_base).is_match(WOBBLE) {
                depth = d1;
                match_streak += 1;
            } else if can_mm {
                depth = d1;
                mm_count += 1;
                match_streak = 0;
            } else {
                return;
            }

            if self.should_emit(depth, match_streak, mm_count) {
                (self.on_match)(SeedMatch {
                    query_interval: query_sa_idx..query_sa_idx + 1,
                    target_interval: target_sa_idx..target_sa_idx + 1,
                    seed_len: depth,
                });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::index::sa::IndexedSequence;
    use crate::seq::Sequence;
    use crate::types::Base;

    use super::*;

    #[test]
    fn pruning_predicates_respect_the_suffix_and_mismatch_bounds() {
        let seq = Sequence::from(vec![Base::A, Base::C]);
        let prepared = IndexedSequence::from_bases(&seq, None).unwrap();
        let view = prepared.view();
        let mut sink = |_: SeedMatch| {};
        let traverser = ParallelSaTraverser {
            query: view,
            target: view,
            min_len: 4,
            max_len: 8,
            max_mm: 2,
            min_prefix: 1,
            min_suffix: 3,
            on_match: &mut sink,
        };

        assert!(traverser.can_mismatch_next(2, 0, 0));
        // max_len - next_depth = 1, short of min_suffix.
        assert!(!traverser.can_mismatch_next(6, 0, 0));
    }

    #[test]
    fn implicit_sentinel_stops_descent_at_sequence_end() {
        let len = 40;
        let query = vec![Base::A; len];
        let target = vec![Base::U; len];
        let prepared_query = IndexedSequence::from_bases(&query, None).unwrap();
        let prepared_target = IndexedSequence::from_bases(&target, None).unwrap();
        let query_suffixes = prepared_query.view();
        let target_suffixes = prepared_target.view();
        let mut emitted_lengths = Vec::new();

        // Every suffix is retained, so each depth partitions a multi-suffix
        // interval in which one suffix ends at the current depth.
        assert_eq!(query_suffixes.len(), len);
        traverse(
            query_suffixes,
            target_suffixes,
            len,
            len + 1,
            &SeedConfig {
                min_suffix_matches: 0,
                ..Default::default()
            },
            &mut |seed| emitted_lengths.push(seed.seed_len),
        );

        assert_eq!(emitted_lengths, [len]);
    }

    #[test]
    fn singleton_handoff_does_not_double_emit() {
        // Distinct first symbols force singleton intervals at depth=1 in both
        // query and target branches, exercising the singleton fast-path handoff.
        let q_seq = Sequence::from(vec![Base::A, Base::C]);
        let t_seq = Sequence::from(vec![Base::U, Base::G]);
        let prepared_query = IndexedSequence::from_bases(&q_seq, None).unwrap();
        let prepared_target = IndexedSequence::from_bases(&t_seq, None).unwrap();
        let query = prepared_query.view();
        let target = prepared_target.view();

        let cfg = SeedConfig {
            seed_start: None,
            seed_end: None,
            seed_length: Some(1),
            seed_wobble: false,
            no_max_prune: false,
            max_mismatches: 0,
            min_prefix_matches: 1,
            min_suffix_matches: 0,
        };
        let mut seen = std::collections::HashSet::new();
        let mut ctx = ParallelSaTraverser {
            query,
            target,
            min_len: 1,
            max_len: 2,
            max_mm: cfg.max_mismatches,
            min_prefix: cfg.min_prefix_matches,
            min_suffix: cfg.min_suffix_matches,
            on_match: &mut |m| {
                assert!(
                    seen.insert((
                        m.query_interval.start,
                        m.query_interval.end,
                        m.target_interval.start,
                        m.target_interval.end,
                        m.seed_len
                    )),
                    "duplicate seed match emitted: {:?}",
                    m
                );
            },
        };

        let q_range = 0..ctx.query.len();
        let t_range = 0..ctx.target.len();
        ctx.recurse::<false>(&q_range, &t_range, 0, 0, 0);
    }
}
