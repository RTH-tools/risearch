use std::ops::Range;

use crate::adapter::gotoh::GotohModel;
use crate::alignment::{self, AlignColumn};
use crate::dp::gotoh::Gotoh;
use crate::dsm::ScoringModel;
use crate::index::IndexedSequenceView;
use crate::seed::SeedHit;
use crate::types::{Base, Energy};

/// Most bases a seed can grow by on each side.
pub const MAX_EXTENSION: usize = GotohModel::MAX_EXT;

/// Target range addresses the stored sequence; FASTA conversion is the caller's job.
pub(super) struct SeedExtension {
    pub(super) query_range: Range<usize>,
    pub(super) target_range: Range<usize>,
    pub(super) energy: Energy,
}

/// One side's DP input: the seed's end base, then the flank read outward from it.
fn window<'a>(
    seed_end: Option<&'a Base>,
    flank: impl Iterator<Item = &'a Base> + 'a,
) -> impl Iterator<Item = u8> + 'a {
    seed_end.into_iter().chain(flank).map(|base| base.as_u8())
}

/// Per-worker extension engine.
pub(super) struct ExtensionEngine {
    left: GotohModel,
    right: GotohModel,
    max_extension: Option<usize>,
}

impl ExtensionEngine {
    /// `max_extension` bounds the bases added on each side. With `None`, a side
    /// reads as many target bases as it has query bases. Neither may exceed
    /// [`MAX_EXTENSION`].
    pub(super) fn new(max_extension: Option<usize>, model: &ScoringModel) -> Self {
        Self {
            left: Gotoh::new(&model.transpose()),
            right: Gotoh::new(model),
            max_extension,
        }
    }

    /// Extend a seed to both sides and score the whole duplex.
    ///
    /// Left is the query's 5' side and the target's 3' side. It is read
    /// backward, so it is scored with the transposed model.
    pub(super) fn extend_seed(
        &mut self,
        query: &[Base],
        target: IndexedSequenceView<'_>,
        seed: &SeedHit,
    ) -> SeedExtension {
        let (query_range, target_range) = (seed.query_range(), seed.target_range());
        let query_seed = &query[query_range.clone()];
        let target_seed = target.bases_from(target_range.start, target_range.len());

        let query_left = &query[..query_range.start];
        let limit = self.max_extension.unwrap_or(query_left.len());
        let target_left = target.bases_until(target_range.start, limit);
        let left = self.left.extend(
            window(query_seed.first(), query_left.iter().rev().take(limit)),
            window(target_seed.first(), target_left.iter().rev()),
        );

        let query_right = &query[query_range.end..];
        let limit = self.max_extension.unwrap_or(query_right.len());
        let target_right = target.bases_from(target_range.end, limit);
        let right = self.right.extend(
            window(query_seed.last(), query_right.iter().take(limit)),
            window(target_seed.last(), target_right.iter()),
        );

        let scoring = &self.right.scoring;
        let score = scoring.ungapped_duplex_score(query_seed, target_seed)
            + Energy(left.score)
            + Energy(right.score);

        SeedExtension {
            query_range: query_range.start - left.q_idx..query_range.end + right.q_idx,
            target_range: target_range.start - left.t_idx..target_range.end + right.t_idx,
            energy: scoring.binding_energy(score),
        }
    }

    /// Traces the last `extend_seed`; call before the next one.
    pub(super) fn materialize_alignment(
        &mut self,
        query: &[Base],
        target: IndexedSequenceView<'_>,
        ext: &SeedExtension,
    ) -> Box<[AlignColumn]> {
        let query = &query[ext.query_range.clone()];
        let target = target.bases_from(ext.target_range.start, ext.target_range.len());
        let (left, right) = (self.left.trace(), self.right.trace());
        alignment::resolve(left, right, query, target)
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;
    use crate::index::IndexedSequence;
    use crate::seq::Sequence;

    /// A duplex whose GU/CA seed has a query bulge on its left and a target
    /// bulge on its right, so query and target grow by different lengths.
    fn duplex() -> Vec<(Option<Base>, Option<Base>)> {
        let base = |c: char| (c != '-').then(|| Base::try_from(c).unwrap());
        "ACAGUA-C"
            .chars()
            .map(base)
            .zip("UG-CAUGG".chars().map(base))
            .collect()
    }

    /// The duplex's two sequences and its seed. `N` keeps target positions off zero.
    fn inputs() -> (Sequence, IndexedSequence, SeedHit) {
        let query = Sequence::try_from(b"ACAGUAC".as_slice()).unwrap();
        let target = Sequence::try_from(b"NNNUGCAUGGNN".as_slice()).unwrap();
        let target = IndexedSequence::from_bases(&target, None).unwrap();
        (query, target, SeedHit::new(3, 5, 2))
    }

    /// Scores a stack of the duplex 100, a left end 11 and a right end 17, and
    /// rules out everything else.
    fn model() -> ScoringModel {
        let rank = |base: Option<Base>| base.map_or(0, Base::as_usize);
        let mut table = [[[[-100_000; 6]; 6]; 6]; 6];
        for stack in duplex().windows(2) {
            let ((q1, t1), (q2, t2)) = (stack[0], stack[1]);
            table[rank(q1)][rank(q2)][rank(t1)][rank(t2)] = 100;
        }
        for (q, t) in duplex() {
            if q.is_some() && t.is_some() {
                table[0][rank(q)][0][rank(t)] = 11;
                table[rank(q)][0][rank(t)][0] = 17;
            }
        }
        ScoringModel::new(&table, Energy(1000), Energy(0))
    }

    #[test]
    fn a_seed_grows_into_the_whole_duplex() {
        let (query, target, seed) = inputs();
        let mut engine = ExtensionEngine::new(Some(20), &model());

        let extension = engine.extend_seed(&query, target.view(), &seed);
        assert_eq!(extension.query_range, 0..7);
        assert_eq!(extension.target_range, 3..10);
        assert_eq!(extension.energy, Energy(1000 - 7 * 100 - 11 - 17));

        let alignment = engine.materialize_alignment(&query, target.view(), &extension);
        let columns: Vec<_> = alignment.iter().map(|c| (c.query(), c.target())).collect();
        assert_eq!(columns, duplex());
    }

    #[rstest]
    #[case::seed_only(Some(0), 3..5, 5..7)]
    #[case::one_base_cannot_cross_the_left_bulge(Some(1), 3..6, 5..8)]
    #[case::two_bases_stop_at_the_right_bulge(Some(2), 1..7, 4..9)]
    #[case::three_bases_reach_both_ends(Some(3), 0..7, 3..10)]
    #[case::unlimited_reads_no_more_target_than_query(None, 0..7, 3..9)]
    fn the_limit_counts_added_bases_on_each_strand(
        #[case] max_extension: Option<usize>,
        #[case] query_range: Range<usize>,
        #[case] target_range: Range<usize>,
    ) {
        let (query, target, seed) = inputs();
        let extension =
            ExtensionEngine::new(max_extension, &model()).extend_seed(&query, target.view(), &seed);
        assert_eq!(extension.query_range, query_range);
        assert_eq!(extension.target_range, target_range);
    }
}
