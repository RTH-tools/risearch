//! Seed extension: bridges physical thermodynamics ([`ScoringModel`]) and the
//! Gotoh DP engine ([`Gotoh`]).
//!
//! Translates stacks, mismatches, bulge edges, and terminal pairs — plus the
//! per-nucleotide search `penalty` — into left/right DP costs and seed energy.

use std::array::from_fn;
use std::ops::Range;

use crate::dp::{CellCosts, Costs, Gotoh, MAX_EXT, MAX_TRANSITION_COST};
use crate::dsm::{ScoringModel, MAX_ENERGY};
use crate::index::IndexedSequenceView;
use crate::seed::SeedHit;
use crate::types::{AlignColumn, Base, Energy};

const _: () = assert!(MAX_ENERGY.0 as i64 <= MAX_TRANSITION_COST);

/// Most bases a seed can grow by on each side.
pub const MAX_EXTENSION: usize = MAX_EXT;

/// Target range addresses the stored sequence; FASTA conversion is the caller's job.
pub(super) struct SeedExtension {
    pub(super) query_range: Range<usize>,
    pub(super) target_range: Range<usize>,
    pub(super) energy: Energy,
}

/// Per-worker extension engine.
pub struct ExtensionEngine<'a> {
    left: Gotoh,
    right: Gotoh,
    scoring: &'a ScoringModel,
    penalty: Energy,
    max_extension: Option<usize>,
}

impl<'a> ExtensionEngine<'a> {
    /// DP costs for extending right (`5'→3'` query over `3'→5'` target), or left with
    /// `reverse`, where both strands are read backward from the seed.
    ///
    /// Every transition adds `penalty` once per base it consumes.
    pub fn costs(model: &ScoringModel, penalty: Energy, reverse: bool) -> Costs {
        let p = penalty.0;
        let step = |qp: usize, qc: usize, tp: usize, tc: usize| match reverse {
            false => model.pair_step[qp][qc][tp][tc] + 2 * p,
            true => model.pair_step[qc][qp][tc][tp] + 2 * p,
        };
        let cell = |qp, qc, tc| CellCosts {
            pair: from_fn(|tp| step(qp, qc, tp, tc)),
            close_q: model.bulge_query_edge[qc][tc] + 2 * p,
            close_t: model.bulge_target_edge[qc][tc] + 2 * p,
            open_q: model.bulge_query_edge[qp][tc] + p,
            open_t: model.bulge_target_edge[qc][tc] + p,
            extend_q: model.bulge_query_ext + p,
            extend_t: model.bulge_target_ext + p,
            boundary: model.terminal_pair[qc][tc],
        };
        from_fn(|qp| from_fn(|qc| from_fn(|tc| cell(qp, qc, tc))))
    }

    /// `max_extension` bounds the bases added on each side. With `None`, a side
    /// reads as many target bases as it has query bases. Neither may exceed
    /// [`MAX_EXTENSION`].
    pub(super) fn new(
        max_extension: Option<usize>,
        model: &'a ScoringModel,
        penalty: Energy,
    ) -> Self {
        Self {
            left: Gotoh::new(Self::costs(model, penalty, true)),
            right: Gotoh::new(Self::costs(model, penalty, false)),
            scoring: model,
            penalty,
            max_extension,
        }
    }

    /// Extend a seed to both sides and score the whole duplex.
    ///
    /// Left is the query's 5' side and the target's 3' side. It is read
    /// backward, so it is scored with the reversed costs.
    pub(super) fn extend_seed(
        &mut self,
        query: &[Base],
        target: IndexedSequenceView<'_>,
        seed: &SeedHit,
    ) -> SeedExtension {
        let (query_range, target_range) = (seed.query_range(), seed.target_range());

        // Each window is the seed's end base, then the flank read outward from it.
        let q = &query[..=query_range.start];
        let len = self.max_extension.map_or(q.len(), |max| max + 1);
        let t = target.bases_until(target_range.start + 1, len);
        let (left_energy, q_left, t_left) =
            self.left.extend(q.iter().rev().take(len), t.iter().rev());

        let q = &query[query_range.end - 1..];
        let len = self.max_extension.map_or(q.len(), |max| max + 1);
        let t = target.bases_from(target_range.end - 1, len);
        let (right_energy, q_right, t_right) = self.right.extend(q.iter().take(len), t.iter());

        let query_seed = &query[query_range.clone()];
        let target_seed = target.bases_from(target_range.start, target_range.len());
        let seed_energy = self.scoring.ungapped_duplex_energy(query_seed, target_seed)
            + self.penalty * (2 * query_seed.len());

        SeedExtension {
            query_range: query_range.start - q_left..query_range.end + q_right,
            target_range: target_range.start - t_left..target_range.end + t_right,
            energy: seed_energy + Energy(left_energy) + Energy(right_energy),
        }
    }

    /// Traces the last `extend_seed`, given the same `seed`; call before the next one.
    pub(super) fn materialize_alignment(
        &self,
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
        let (left, right) = (self.left.trace(), self.right.trace());
        left.into_iter()
            .chain(seed)
            .chain(right.into_iter().rev())
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;
    use crate::dsm::ParamSet;
    use crate::fastx::parse_sequence;
    use crate::index::IndexedSequence;

    fn model() -> ScoringModel {
        ScoringModel::load(ParamSet::T04, None, 37).unwrap()
    }

    /// Each Gotoh transition charges `penalty` once per nucleotide it consumes,
    /// and reversing only reverses `pair_step` directionality.
    #[test]
    fn transitions_apply_penalty_per_base_and_reverse_pair_step() {
        let [a, c, g, u] = Base::CONCRETE.map(Base::as_usize);
        // Stands where the base must make no difference.
        let n = Base::N.as_usize();

        let mut model = model();
        model.pair_step[a][c][g][u] = -500;
        model.pair_step[c][a][u][g] = -300;
        model.bulge_query_edge[a][g] = 100;
        model.bulge_target_edge[c][u] = 200;
        model.terminal_pair[a][g] = 50;
        model.bulge_query_ext = 30;
        model.bulge_target_ext = 40;

        let p = 17;
        let [fwd, rev] =
            [false, true].map(|reverse| ExtensionEngine::costs(&model, Energy(p), reverse));

        assert_eq!(fwd[a][c][u].pair[g], -500 + 2 * p);
        assert_eq!(rev[a][c][u].pair[g], -300 + 2 * p);
        for costs in [fwd, rev] {
            assert_eq!(costs[a][n][g].open_q, 100 + p);
            assert_eq!(costs[n][a][g].close_q, 100 + 2 * p);
            assert_eq!(costs[n][c][u].open_t, 200 + p);
            assert_eq!(costs[n][c][u].close_t, 200 + 2 * p);
            assert_eq!(costs[n][n][n].extend_q, 30 + p);
            assert_eq!(costs[n][n][n].extend_t, 40 + p);
            assert_eq!(costs[n][a][g].boundary, 50);
        }
    }

    /// The seed is GU/CA in the duplex GCAGU-CC over CG-CAAGG. Two pairs behind a
    /// bulge pay for it, one does not.
    #[rstest]
    #[case::seed_only(Some(0), "GU", "CA")]
    #[case::one_pair_does_not_pay_for_a_bulge(Some(2), "GU", "CA")]
    #[case::two_pairs_do(Some(3), "GCAGUCC", "CGCAAGG")]
    #[case::a_larger_limit_adds_nothing(Some(20), "GCAGUCC", "CGCAAGG")]
    #[case::unlimited_reads_no_more_target_than_query(None, "GCAGU", "CGCA")]
    fn a_seed_grows_along_the_duplex(
        #[case] max_extension: Option<usize>,
        #[case] query_site: &str,
        #[case] target_site: &str,
    ) {
        let bases = |text: &str| parse_sequence(text.as_bytes()).unwrap();
        let query = bases("GCAGUCC");
        // `N` keeps target positions off zero.
        let target = IndexedSequence::from_bases(&bases("NNNCGCAAGGNN")).unwrap();
        let target = target.view();
        let seed = SeedHit {
            query_start: 3,
            target_start: 5,
            len: 2,
        };
        let model = model();
        let mut engine = ExtensionEngine::new(max_extension, &model, Energy(0));

        let hit = engine.extend_seed(&query, target, &seed);
        let site = target.bases_from(hit.target_range.start, hit.target_range.len());
        assert_eq!(query[hit.query_range], *bases(query_site));
        assert_eq!(*site, *bases(target_site));
    }
}
