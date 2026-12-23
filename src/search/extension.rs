use std::ops::Range;

use crate::adapter::gotoh::GotohModel;
use crate::alignment::{self, AlignColumn};
use crate::dp::gotoh::Gotoh;
use crate::dsm::ScoringModel;
use crate::index::IndexedSequenceView;
use crate::seed::SeedHit;
use crate::types::{Base, Energy};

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
    /// reads as many target bases as it has query bases.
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
    use super::*;
    use crate::index::IndexedSequence;
    use crate::types::DsmId;

    /// A single strand, so stored positions are positions in `bases`.
    fn stored(bases: &[Base]) -> IndexedSequence {
        IndexedSequence::from_bases(bases, None).unwrap()
    }

    fn test_model() -> ScoringModel {
        ScoringModel::load(&DsmId::from("t04"), 37, Energy::from_kcal(0.0)).unwrap()
    }

    #[test]
    fn penalty_changes_the_selected_endpoint_on_both_flanks() {
        for left in [false, true] {
            let (q, t, start) = if left {
                (
                    vec![Base::A, Base::G, Base::C],
                    vec![Base::U, Base::C, Base::G],
                    1,
                )
            } else {
                (
                    vec![Base::G, Base::C, Base::A],
                    vec![Base::C, Base::G, Base::U],
                    0,
                )
            };
            let mut table = [[[[-10000; 6]; 6]; 6]; 6];
            for (&qb, &tb) in q.iter().zip(&t) {
                table[0][qb.as_usize()][0][tb.as_usize()] = 0;
                table[qb.as_usize()][0][tb.as_usize()][0] = 0;
            }
            for i in 0..2 {
                table[q[i].as_usize()][q[i + 1].as_usize()][t[i].as_usize()][t[i + 1].as_usize()] =
                    if i == start { 1000 } else { 100 };
            }
            let seed = SeedHit::new(start, start, 2);
            let t = stored(&t);
            for penalty in [49, 50, 51] {
                let model = ScoringModel::new(&table, Energy(1000), Energy(penalty));
                let mut engine = ExtensionEngine::new(Some(2), &model);
                let hit = engine.extend_seed(&q, t.view(), &seed);
                let extended = hit.query_range.len() == 3;
                if penalty != 50 {
                    assert_eq!(extended, penalty == 49);
                }
                assert_eq!(
                    hit.energy,
                    Energy(if extended {
                        6 * penalty - 100
                    } else {
                        4 * penalty
                    })
                );
                assert_eq!(hit.query_range, hit.target_range);
                assert_eq!(
                    engine.materialize_alignment(&q, t.view(), &hit).len(),
                    hit.query_range.len()
                );
            }
        }
    }

    #[test]
    fn anchored_duplexes_have_explicit_columns_and_energy() {
        for (q_row, t_row, seed_column) in [
            ("ACGUAC", "UGCAUG", 0),
            ("ACGUAC", "UGCAUG", 4),
            ("ACGUAC", "UGCAUG", 2),
            ("ACGUAC", "UGAAUG", 0),
            ("ACAGUAC", "UG-CAUG", 0),
            ("ACAGUAC", "UG-CAUG", 5),
            ("AC-GUAC", "UGACAUG", 0),
            ("AC-GUAC", "UGACAUG", 5),
        ] {
            let parse_col = |c: char| (c != '-').then(|| Base::try_from(c).unwrap());
            let rank = |b: Option<Base>| b.map_or(0, Base::as_usize);
            let qcols: Vec<Option<Base>> = q_row.chars().map(parse_col).collect();
            let tcols: Vec<Option<Base>> = t_row.chars().map(parse_col).collect();
            let query: Vec<_> = qcols.iter().copied().flatten().collect();
            let target: Vec<_> = tcols.iter().copied().flatten().collect();
            let mut table = [[[[-100000; 6]; 6]; 6]; 6];
            for (&q, &t) in qcols.iter().zip(&tcols) {
                if let (Some(q), Some(t)) = (q, t) {
                    table[0][q.as_usize()][0][t.as_usize()] = 11;
                    table[q.as_usize()][0][t.as_usize()][0] = 17;
                }
            }
            for (q, t) in qcols.windows(2).zip(tcols.windows(2)) {
                table[rank(q[0])][rank(q[1])][rank(t[0])][rank(t[1])] =
                    100 + rank(q[0]) as i32 * 10 + rank(t[1]) as i32;
            }
            let score: i32 = qcols
                .windows(2)
                .zip(tcols.windows(2))
                .map(|(q, t)| 100 + rank(q[0]) as i32 * 10 + rank(t[1]) as i32)
                .sum();
            let qs = qcols[..seed_column].iter().flatten().count();
            let ts = tcols[..seed_column].iter().flatten().count();
            assert!(qcols[seed_column..seed_column + 2]
                .iter()
                .all(Option::is_some));
            assert!(tcols[seed_column..seed_column + 2]
                .iter()
                .all(Option::is_some));
            let seed = SeedHit::new(qs, ts, 2);
            let index = stored(&target);
            for penalty in [0, 7] {
                let model = ScoringModel::new(&table, Energy(1000), Energy(penalty));
                let mut engine = ExtensionEngine::new(Some(20), &model);
                let hit = engine.extend_seed(&query, index.view(), &seed);
                assert_eq!(
                    hit.query_range,
                    0..query.len(),
                    "{q_row}/{t_row} seed={seed_column}"
                );
                assert_eq!(hit.target_range, 0..target.len());
                let extension_penalty = penalty * (query.len() + target.len()) as i32;
                assert_eq!(
                    hit.energy,
                    Energy(1000 - score - 11 - 17 + extension_penalty)
                );
                let alignment = engine.materialize_alignment(&query, index.view(), &hit);
                assert_eq!(
                    alignment.iter().map(|c| c.query()).collect::<Vec<_>>(),
                    qcols
                );
                assert_eq!(
                    alignment.iter().map(|c| c.target()).collect::<Vec<_>>(),
                    tcols
                );

                let mut seed_only = ExtensionEngine::new(Some(0), &model);
                let hit = seed_only.extend_seed(&query, index.view(), &seed);
                assert_eq!(hit.query_range, qs..qs + 2);
                assert_eq!(hit.target_range, ts..ts + 2);
                let seed_score =
                    100 + query[qs].as_usize() as i32 * 10 + target[ts + 1].as_usize() as i32;
                assert_eq!(
                    hit.energy,
                    Energy(1000 - seed_score - 11 - 17 + 4 * penalty)
                );
            }
        }
    }

    #[test]
    fn unlimited_extension_matches_a_window_fixed_to_the_query_flank() {
        let model = test_model();
        let query = [Base::A, Base::U, Base::G, Base::C];
        let index = stored(&[Base::U; 200]);
        let target = index.view();
        let seed = SeedHit::new(1, 1, 2);

        let mut unlimited = ExtensionEngine::new(None, &model);
        let mut fixed = ExtensionEngine::new(Some(query.len()), &model);

        let free = unlimited.extend_seed(&query, target, &seed);
        let pinned = fixed.extend_seed(&query, target, &seed);
        assert_eq!(
            (
                free.energy,
                free.query_range.clone(),
                free.target_range.clone()
            ),
            (
                pinned.energy,
                pinned.query_range.clone(),
                pinned.target_range.clone()
            ),
            "unlimited must equal a window fixed to the query flank"
        );
        assert!(
            free.target_range.len() <= query.len(),
            "target extent {} escaped the {}-symbol query window",
            free.target_range.len(),
            query.len()
        );
        let free_cols = unlimited.materialize_alignment(&query, target, &free);
        let pinned_cols = fixed.materialize_alignment(&query, target, &pinned);
        assert_eq!(free_cols.len(), pinned_cols.len());
    }
}
