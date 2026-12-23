//! Gotoh 3-state DP recurrence.
//!
//! DP engine for extension in one direction. Every transition score comes
//! from [`GotohScoring`]. The three states differ only in what they consume:
//! - `M`: consume one symbol from `q` and `t`
//! - `GapQ`: consume one symbol from `q`
//! - `GapT`: consume one symbol from `t`
//!
//! `M` covers every diagonal transition. The caller interprets the symbols and
//! the recovered state path.
//!
//! # Index safety
//!
//! Symbols must be valid indices for the scoring source. Callers hand
//! `Gotoh::extend()` each window as such indices.

use crate::dp::scoring::GotohScoring;
use log::trace;

use super::{is_valid_score, BestScore, Scratch, TraceOp, MAX_EXT, NEG_INF};

#[inline(always)]
fn is_transition(val: i32, pred: i32, score: i32) -> bool {
    is_valid_score(pred) && val == pred + score
}

/// A Gotoh 3-state DP engine with the work memory of its last pass.
///
/// Has no direction of its own: one instance per orientation of the scoring
/// source.
pub struct Gotoh<S: GotohScoring> {
    pub(crate) scoring: S,
    pub(super) scratch: Scratch,
    best: BestScore,
    steps: Vec<TraceOp>,
}

impl<S: GotohScoring> Gotoh<S> {
    /// Most symbols a window may hold past its anchor.
    pub(crate) const MAX_EXT: usize = MAX_EXT;

    /// Create a new Gotoh engine for the given scoring source.
    pub fn new(scoring: &S) -> Self
    where
        S: Clone,
    {
        Self {
            scoring: scoring.clone(),
            scratch: Scratch::default(),
            best: BestScore::new(0),
            steps: Vec::new(),
        }
    }

    /// DP forward pass over one extension window.
    ///
    /// `q` and `t` yield rank-indexed symbols in DP order: position 0 is the
    /// anchor column at the seed boundary. Neither may go more than `MAX_EXT`
    /// past it: the NEG_INF drift proof is only valid within that bound.
    #[cfg_attr(feature = "prof", inline(never))]
    pub fn extend(
        &mut self,
        q: impl Iterator<Item = u8>,
        t: impl Iterator<Item = u8>,
    ) -> BestScore {
        let (scoring, scratch) = (&self.scoring, &mut self.scratch);
        scratch.load(q, t);
        let (q_len, t_len) = (scratch.q.len(), scratch.t.len());
        trace!("q_len={q_len} t_len={t_len}");

        debug_assert!(
            q_len <= 1 + MAX_EXT && t_len <= 1 + MAX_EXT,
            "DP window exceeds MAX_EXT: {q_len}x{t_len}"
        );

        // A window of one scores only its anchor; an empty one has no anchor.
        // Checking this first also covers the raw reads below.
        self.best = if q_len <= 1 || t_len <= 1 {
            match (scratch.q.first(), scratch.t.first()) {
                (Some(&q0), Some(&t0)) => BestScore::new(scoring.boundary(q0, t0)),
                _ => BestScore::new(NEG_INF),
            }
        } else {
            // SAFETY: both windows hold at least 2 symbols per the check above.
            let q0 = unsafe { *scratch.q.as_ptr() };
            let t0 = unsafe { *scratch.t.as_ptr() };
            let mut best = BestScore::new(scoring.boundary(q0, t0));

            if Self::init_frontier(scoring, scratch, &mut best) {
                Self::main_loop(scoring, scratch, &mut best);
            }

            trace!(
                "dp result: score={} q_idx={} t_idx={}",
                best.score,
                best.q_idx,
                best.t_idx,
            );

            best
        };
        self.best
    }

    /// Walk the grid of the last pass backward from its best cell and return the
    /// state-transition path, endpoint first.
    pub(crate) fn trace(&mut self) -> &[TraceOp] {
        let (scoring, best) = (&self.scoring, self.best);
        let Scratch { grid, q, t } = &self.scratch;
        let steps = &mut self.steps;
        steps.clear();
        // The position is what is left of each window.
        let (Some(mut q), Some(mut t)) = (q.get(..=best.q_idx), t.get(..=best.t_idx)) else {
            return steps;
        };
        let mut state = TraceOp::Match;

        while q.len() > 1 || t.len() > 1 {
            let (i, j) = (q.len() - 1, t.len() - 1);
            state = match (state, q, t) {
                (TraceOp::Match, &[.., qi_prev, qi], &[.., tj_prev, tj]) => {
                    let c = grid.get(i, j);
                    let diag = grid.get(i - 1, j - 1);

                    steps.push(TraceOp::Match);

                    let r#match = scoring.r#match(qi_prev, qi, tj_prev, tj);
                    let close_query_gap = scoring.close_query_gap(qi_prev, qi, tj);
                    let close_target_gap = scoring.close_target_gap(qi, tj_prev, tj);

                    (q, t) = (&q[..i], &t[..j]);

                    if is_transition(c.m, diag.m, r#match) {
                        TraceOp::Match
                    } else if is_transition(c.m, diag.gap_q, close_query_gap) {
                        TraceOp::GapQ
                    } else if is_transition(c.m, diag.gap_t, close_target_gap) {
                        TraceOp::GapT
                    } else {
                        debug_assert!(
                            false,
                            "traceback: no valid predecessor at ({i},{j}) in Match state"
                        );
                        break;
                    }
                }
                (TraceOp::GapQ, &[.., qi_prev, qi], &[.., tj]) => {
                    let c = grid.get(i, j);
                    let up = grid.get(i - 1, j);

                    steps.push(TraceOp::GapQ);

                    let open_query_gap = scoring.open_query_gap(qi_prev, qi, tj);
                    let extend_query_gap = scoring.extend_query_gap(qi_prev, qi);

                    q = &q[..i];

                    if is_transition(c.gap_q, up.m, open_query_gap) {
                        TraceOp::Match
                    } else if is_transition(c.gap_q, up.gap_q, extend_query_gap) {
                        TraceOp::GapQ
                    } else {
                        debug_assert!(
                            false,
                            "traceback: no valid predecessor at ({i},{j}) in GapQ state"
                        );
                        break;
                    }
                }
                (TraceOp::GapT, &[.., qi], &[.., tj_prev, tj]) => {
                    let c = grid.get(i, j);
                    let left = grid.get(i, j - 1);

                    steps.push(TraceOp::GapT);

                    let open_target_gap = scoring.open_target_gap(qi, tj_prev, tj);
                    let extend_target_gap = scoring.extend_target_gap(tj_prev, tj);

                    t = &t[..j];

                    if is_transition(c.gap_t, left.m, open_target_gap) {
                        TraceOp::Match
                    } else if is_transition(c.gap_t, left.gap_t, extend_target_gap) {
                        TraceOp::GapT
                    } else {
                        debug_assert!(
                            false,
                            "traceback: no valid predecessor at ({i},{j}) in GapT state"
                        );
                        break;
                    }
                }
                _ => break,
            };
        }
        steps
    }
}

#[cfg(test)]
mod tests {
    // The DP is compared with a slow reference in `reference_tests.rs`.

    use super::is_transition;
    use crate::dp::NEG_INF;

    /// An unreachable predecessor (NEG_INF) must be rejected even when the sum
    /// matches by chance. Otherwise traceback could step into the NEG_INF
    /// region.
    ///
    /// Guards against `&&` turning into `||`, found by cargo-mutants.
    #[test]
    fn is_transition_rejects_invalid_pred_with_coincidental_arithmetic() {
        let score = 100;
        let val = NEG_INF + score;
        // pred is NEG_INF; val equals pred + score by chance.
        // `&&` gives false, `||` would give true.
        assert!(
            !is_transition(val, NEG_INF, score),
            "is_transition must reject invalid predecessor regardless of arithmetic"
        );
    }

    #[test]
    fn is_transition_accepts_valid_pred_with_matching_arithmetic() {
        // pred reachable, sum matches -> true
        assert!(is_transition(150, 50, 100));
    }

    #[test]
    fn is_transition_rejects_valid_pred_with_mismatched_arithmetic() {
        // pred reachable, sum differs -> false. Guards the `==` check.
        assert!(!is_transition(151, 50, 100));
    }

    #[test]
    fn is_transition_rejects_invalid_pred_with_mismatched_arithmetic() {
        // neither holds -> false
        assert!(!is_transition(0, NEG_INF, 100));
    }

    /// Shapes for Miri: early returns, both tiny frontiers, the 3x3 corner, the
    /// pointer interior, shrink and reuse. Running clean is the check; the
    /// exhaustive and generated tests compare these shapes with the reference.
    #[cfg(miri)]
    #[test]
    fn frontier_and_grid_reuse_safety() {
        use crate::dp::gotoh::Gotoh;
        use crate::dsm::{DsmTable, ScoringModel};
        use crate::types::Energy;

        let table: DsmTable = std::array::from_fn(|a| {
            std::array::from_fn(|b| {
                std::array::from_fn(|c| {
                    std::array::from_fn(|d| {
                        ((a * 71 + b * 47 + c * 19 + d * 11 + 7) % 29) as i32 - 18
                    })
                })
            })
        });
        let mut engine = Gotoh::new(&ScoringModel::new(&table, Energy(0), Energy(0)));
        let query = [1, 3, 2, 5, 4, 1];
        let target = [5, 2, 3, 1, 4, 3];
        for (qlen, tlen) in [
            (0, 0),
            (0, 1),
            (1, 0),
            (1, 1),
            (2, 6),
            (6, 2),
            (3, 3),
            (3, 6),
            (6, 3),
            (6, 6),
            (2, 2),
            (4, 5),
            (1, 6),
        ] {
            let (q, t) = (&query[..qlen], &target[..tlen]);
            engine.extend(q.iter().copied(), t.iter().copied());
            engine.trace();
        }
    }
}
