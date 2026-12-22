use std::ops::Range;

use crate::adapter::gotoh::GotohModel;
use crate::alignment::{self, AlignColumn};
use crate::dp::gotoh::Gotoh;
use crate::dsm::ScoringModel;
use crate::seed::SeedHit;
use crate::types::{Base, Energy};

/// Target range is in the physical duplex frame; FASTA conversion is the caller's job.
pub(super) struct SeedExtension {
    pub(super) query_range: Range<usize>,
    pub(super) target_range: Range<usize>,
    pub(super) energy: Energy,
}

/// One DP window: at most `cap` bases, as ranks.
fn ranks(bases: impl Iterator<Item = Base>, cap: usize) -> impl Iterator<Item = u8> {
    bases.take(cap).map(Base::as_u8)
}

/// Per-worker extension engine.
pub(super) struct ExtensionEngine {
    left: GotohModel,
    right: GotohModel,
    max_window: Option<usize>,
    build_alignment: bool,
}

impl ExtensionEngine {
    pub(super) fn new(
        max_window: Option<usize>,
        build_alignment: bool,
        model: &ScoringModel,
    ) -> Self {
        Self {
            left: Gotoh::new(&model.transpose()),
            right: Gotoh::new(model),
            max_window,
            build_alignment,
        }
    }

    /// Extend both flanks, score the whole duplex. Left flank reversed +
    /// transposed model; right flank forward + canonical model.
    /// Left = lower duplex index: query 5' side, target 3' side.
    /// Without a fixed window, both windows of a flank follow its query side.
    pub(super) fn extend_seed(
        &mut self,
        query: &[Base],
        target: &[Base],
        seed: &SeedHit,
    ) -> SeedExtension {
        let qr = seed.query_range();
        let tr = seed.target_range();

        let q_left = query[..=qr.start].iter().rev().copied();
        let t_left = target[..=tr.start].iter().rev().copied();
        let cap = self.max_window.unwrap_or(q_left.len());
        let left = self.left.extend(ranks(q_left, cap), ranks(t_left, cap));

        let q_right = query[qr.end - 1..].iter().copied();
        let t_right = target[tr.end - 1..].iter().copied();
        let cap = self.max_window.unwrap_or(q_right.len());
        let right = self.right.extend(ranks(q_right, cap), ranks(t_right, cap));

        debug_assert!(left.q_idx <= qr.start);
        debug_assert!(left.t_idx <= tr.start);
        let query_range = qr.start - left.q_idx..qr.end + right.q_idx;
        let target_range = tr.start - left.t_idx..tr.end + right.t_idx;
        let model = &self.right.scoring;
        let score = model.ungapped_duplex_score(&query[qr], &target[tr])
            + Energy(left.score)
            + Energy(right.score);
        let energy = model.binding_energy(score);

        SeedExtension {
            query_range,
            target_range,
            energy,
        }
    }

    /// Traces the last `extend_seed`; call before the next one.
    pub(super) fn materialize_alignment(
        &mut self,
        query: &[Base],
        target: &[Base],
        ext: &SeedExtension,
    ) -> Option<Box<[AlignColumn]>> {
        if !self.build_alignment {
            return None;
        }
        let query = &query[ext.query_range.clone()];
        let target = &target[ext.target_range.clone()];
        let (left, right) = (self.left.trace(), self.right.trace());
        Some(alignment::resolve(left, right, query, target))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::DsmId;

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
            let seed = SeedHit::new(start, 0, start, 2, crate::Strand::Forward);
            for penalty in [49, 50, 51] {
                let model = ScoringModel::new(&table, Energy(1000), Energy(penalty));
                let mut engine = ExtensionEngine::new(Some(3), true, &model);
                let hit = engine.extend_seed(&q, &t, &seed);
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
                    engine.materialize_alignment(&q, &t, &hit).unwrap().len(),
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
            let qcols: Vec<_> = q_row.chars().map(|b| Base::try_from(b).unwrap()).collect();
            let tcols: Vec<_> = t_row.chars().map(|b| Base::try_from(b).unwrap()).collect();
            let query: Vec<_> = qcols.iter().copied().filter(|b| *b != Base::Gap).collect();
            let target: Vec<_> = tcols.iter().copied().filter(|b| *b != Base::Gap).collect();
            let mut table = [[[[-100000; 6]; 6]; 6]; 6];
            for (&q, &t) in qcols.iter().zip(&tcols) {
                if q != Base::Gap && t != Base::Gap {
                    table[0][q.as_usize()][0][t.as_usize()] = 11;
                    table[q.as_usize()][0][t.as_usize()][0] = 17;
                }
            }
            for (q, t) in qcols.windows(2).zip(tcols.windows(2)) {
                table[q[0].as_usize()][q[1].as_usize()][t[0].as_usize()][t[1].as_usize()] =
                    100 + q[0].as_usize() as i32 * 10 + t[1].as_usize() as i32;
            }
            let score: i32 = qcols
                .windows(2)
                .zip(tcols.windows(2))
                .map(|(q, t)| 100 + q[0].as_usize() as i32 * 10 + t[1].as_usize() as i32)
                .sum();
            let qs = qcols[..seed_column]
                .iter()
                .filter(|b| **b != Base::Gap)
                .count();
            let ts = tcols[..seed_column]
                .iter()
                .filter(|b| **b != Base::Gap)
                .count();
            assert!(qcols[seed_column..seed_column + 2]
                .iter()
                .all(|b| *b != Base::Gap));
            assert!(tcols[seed_column..seed_column + 2]
                .iter()
                .all(|b| *b != Base::Gap));
            let seed = SeedHit::new(qs, 0, ts, 2, crate::Strand::Forward);
            for penalty in [0, 7] {
                let model = ScoringModel::new(&table, Energy(1000), Energy(penalty));
                let mut engine = ExtensionEngine::new(Some(20), true, &model);
                let hit = engine.extend_seed(&query, &target, &seed);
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
                let alignment = engine.materialize_alignment(&query, &target, &hit).unwrap();
                assert_eq!(
                    alignment.iter().map(|c| c.query()).collect::<Vec<_>>(),
                    qcols
                );
                assert_eq!(
                    alignment.iter().map(|c| c.target()).collect::<Vec<_>>(),
                    tcols
                );

                let mut seed_only = ExtensionEngine::new(Some(1), true, &model);
                let hit = seed_only.extend_seed(&query, &target, &seed);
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
        let target = [Base::U; 200];
        let seed = SeedHit::new(1, 0, 1, 2, crate::Strand::Forward);

        let mut unlimited = ExtensionEngine::new(None, true, &model);
        let mut fixed = ExtensionEngine::new(Some(query.len()), true, &model);

        let free = unlimited.extend_seed(&query, &target, &seed);
        let pinned = fixed.extend_seed(&query, &target, &seed);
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
        let free_cols = unlimited
            .materialize_alignment(&query, &target, &free)
            .unwrap();
        let pinned_cols = fixed
            .materialize_alignment(&query, &target, &pinned)
            .unwrap();
        assert_eq!(free_cols.len(), pinned_cols.len());
    }
}
