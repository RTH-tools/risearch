use std::ops::Range;

use crate::adapter::gotoh::GotohModel;
use crate::alignment::AlignColumn;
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

/// One side's window: the seed's end base, then the flank read outward from it.
fn window<'a>(
    seed_end: Option<&'a Base>,
    flank: impl Iterator<Item = &'a Base> + 'a,
) -> impl Iterator<Item = &'a Base> + 'a {
    seed_end.into_iter().chain(flank)
}

/// Per-worker extension engine.
pub(super) struct ExtensionEngine<'a> {
    left: GotohModel,
    right: GotohModel,
    scoring: &'a ScoringModel,
    max_extension: Option<usize>,
}

impl<'a> ExtensionEngine<'a> {
    /// `max_extension` bounds the bases added on each side. With `None`, a side
    /// reads as many target bases as it has query bases. Neither may exceed
    /// [`MAX_EXTENSION`].
    pub(super) fn new(max_extension: Option<usize>, model: &'a ScoringModel) -> Self {
        Self {
            left: GotohModel::new(&model.transpose()),
            right: GotohModel::new(model),
            scoring: model,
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
        let (left_score, q_left, t_left) = self.left.extend_bases(
            window(query_seed.first(), query_left.iter().rev().take(limit)),
            window(target_seed.first(), target_left.iter().rev()),
        );

        let query_right = &query[query_range.end..];
        let limit = self.max_extension.unwrap_or(query_right.len());
        let target_right = target.bases_from(target_range.end, limit);
        let (right_score, q_right, t_right) = self.right.extend_bases(
            window(query_seed.last(), query_right.iter().take(limit)),
            window(target_seed.last(), target_right.iter()),
        );

        let seed_score = self.scoring.ungapped_duplex_score(query_seed, target_seed);
        let score = seed_score + left_score + right_score;

        SeedExtension {
            query_range: query_range.start - q_left..query_range.end + q_right,
            target_range: target_range.start - t_left..target_range.end + t_right,
            energy: self.scoring.binding_energy(score),
        }
    }

    /// Traces the last `extend_seed`, given the same `seed`; call before the next one.
    pub(super) fn materialize_alignment(
        &mut self,
        query: &[Base],
        target: IndexedSequenceView<'_>,
        seed: &SeedHit,
    ) -> Box<[AlignColumn]> {
        let target_range = seed.target_range();
        let target_seed = target.bases_from(target_range.start, target_range.len());
        let seed = query[seed.query_range()]
            .iter()
            .zip(target_seed)
            .map(|(&query, &target)| AlignColumn::Pair(query, target));
        let (left, right) = (self.left.columns(), self.right.columns());
        left.chain(seed).chain(right.rev()).collect()
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;
    use crate::index::IndexedSequence;
    use crate::seq::Sequence;

    /// A GU/CA seed with a query bulge on its left and a target bulge on its
    /// right, so the strands grow by different lengths and neither side reads
    /// the same both ways.
    const QUERY: &str = "ACAGU-AC";
    const TARGET: &str = "UG-CAGUG";

    /// Scores each step along the duplex 100, a left end 11 and a right end 17,
    /// and rules out everything else.
    fn model() -> ScoringModel {
        let rank = |letter| Base::from_ascii(letter).map_or(0, Base::as_usize);
        let columns: Vec<_> = QUERY
            .bytes()
            .map(rank)
            .zip(TARGET.bytes().map(rank))
            .collect();

        let mut table = [[[[-100_000; 6]; 6]; 6]; 6];
        for step in columns.windows(2) {
            let ((q1, t1), (q2, t2)) = (step[0], step[1]);
            table[q1][q2][t1][t2] = 100;
        }
        for (q, t) in columns {
            if q != 0 && t != 0 {
                table[0][q][0][t] = 11;
                table[q][0][t][0] = 17;
            }
        }
        ScoringModel::new(&table, Energy(1000), Energy(0))
    }

    #[rstest]
    #[case::seed_only(Some(0), "GU", "CA")]
    #[case::one_base_cannot_cross_a_bulge(Some(1), "GU", "CA")]
    #[case::two_bases_cross_both_bulges(Some(2), "CAGU-A", "G-CAGU")]
    #[case::three_bases_reach_both_ends(Some(3), QUERY, TARGET)]
    #[case::a_larger_limit_adds_nothing(Some(20), QUERY, TARGET)]
    #[case::unlimited_reads_no_more_target_than_query(None, "ACAGU-A", "UG-CAGU")]
    fn a_seed_grows_along_the_duplex(
        #[case] max_extension: Option<usize>,
        #[case] query_row: &str,
        #[case] target_row: &str,
    ) {
        let bases = |text: &str| Sequence::try_from(text.as_bytes()).unwrap();
        let query = bases(QUERY);
        // `N` keeps target positions off zero.
        let target = bases(&format!("NNN{TARGET}NN"));
        let target = IndexedSequence::from_bases(&target).unwrap();
        let target = target.view();
        let seed = SeedHit {
            query_start: 3,
            target_start: 5,
            len: 2,
        };
        let model = model();
        let mut engine = ExtensionEngine::new(max_extension, &model);

        let extension = engine.extend_seed(&query, target, &seed);
        let target_range = extension.target_range;
        let target_site = target.bases_from(target_range.start, target_range.len());
        assert_eq!(query[extension.query_range], *bases(query_row));
        assert_eq!(*target_site, *bases(target_row));
        let steps = query_row.len() as i32 - 1;
        assert_eq!(extension.energy, Energy(1000 - 100 * steps - 11 - 17));

        let alignment = engine.materialize_alignment(&query, target, &seed);
        let row = |base: fn(AlignColumn) -> Option<Base>| -> String {
            let letter = |base: Base| char::from(base.to_ascii().to_ascii_uppercase());
            alignment
                .iter()
                .map(|&column| base(column).map_or('-', letter))
                .collect()
        };
        assert_eq!(row(AlignColumn::query), query_row);
        assert_eq!(row(AlignColumn::target), target_row);
    }
}
