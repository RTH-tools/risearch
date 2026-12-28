//! Gotoh 3-state DP recurrence.
//!
//! DP engine for extension in one direction. Every transition score comes
//! from [`GotohScoring`]. The three states differ only in what they consume:
//! - `M`: consume one symbol from `q` and `t`
//! - `GapQ`: consume one symbol from `q`
//! - `GapT`: consume one symbol from `t`
//!
//! `M` covers every diagonal transition. The caller interprets the symbols; the
//! states stay in here.
//!
//! # Index safety
//!
//! Symbols must be valid indices for the scoring source. Callers hand
//! `Gotoh::extend()` each window as such indices.

use crate::dp::scoring::GotohScoring;
use log::trace;

use super::{is_valid_score, BestScore, Scratch, MAX_EXT, NEG_INF};

/// The state a traceback is in.
#[derive(Clone, Copy, Debug)]
enum State {
    Match,
    GapQ,
    GapT,
}

#[inline(always)]
fn is_transition(val: i32, pred: i32, score: i32) -> bool {
    is_valid_score(pred) && val == pred + score
}

/// The first state in `from` whose score and transition add up to `val`.
#[inline(always)]
fn predecessor<const N: usize>(val: i32, from: [(State, i32, i32); N]) -> Option<State> {
    from.into_iter()
        .find(|&(_, pred, score)| is_transition(val, pred, score))
        .map(|(state, ..)| state)
}

/// A Gotoh 3-state DP engine with the work memory of its last pass.
///
/// Has no direction of its own: one instance per orientation of the scoring
/// source.
pub struct Gotoh<S: GotohScoring> {
    pub(super) scoring: S,
    pub(super) scratch: Scratch,
    best: BestScore,
    columns: Vec<(Option<u8>, Option<u8>)>,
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
            columns: Vec::new(),
        }
    }

    /// DP forward pass over one extension window.
    ///
    /// `q` and `t` yield rank-indexed symbols in DP order: position 0 is the
    /// anchor column at the seed boundary. Neither may go more than `MAX_EXT`
    /// past it: the NEG_INF drift proof is only valid within that bound.
    ///
    /// Returns the best score and how far past the anchor it reaches in `q` and
    /// in `t`.
    #[cfg_attr(feature = "prof", inline(never))]
    pub(crate) fn extend(
        &mut self,
        q: impl Iterator<Item = u8>,
        t: impl Iterator<Item = u8>,
    ) -> (i32, usize, usize) {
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
        (self.best.score, self.best.q_idx, self.best.t_idx)
    }

    /// Walk the grid of the last pass backward from its best cell and return what
    /// it lined up, endpoint first and without the anchor.
    ///
    /// A column holds a `q` and a `t` symbol, or `None` on the side with a gap.
    pub(crate) fn trace(&mut self) -> &[(Option<u8>, Option<u8>)] {
        let (scoring, best) = (&self.scoring, self.best);
        let Scratch { grid, q, t } = &self.scratch;
        let columns = &mut self.columns;
        columns.clear();
        // The position is what is left of each window.
        let (Some(mut q), Some(mut t)) = (q.get(..=best.q_idx), t.get(..=best.t_idx)) else {
            return columns;
        };
        let mut state = State::Match;

        loop {
            let (i, j) = (q.len() - 1, t.len() - 1);
            let cell = grid.get(i, j);
            let (column, previous) = match (state, q, t) {
                (State::Match, &[.., qp, qc], &[.., tp, tc]) => {
                    let diag = grid.get(i - 1, j - 1);
                    (q, t) = (&q[..i], &t[..j]);
                    let from = [
                        (State::Match, diag.m, scoring.r#match(qp, qc, tp, tc)),
                        (State::GapQ, diag.gap_q, scoring.close_query_gap(qp, qc, tc)),
                        (
                            State::GapT,
                            diag.gap_t,
                            scoring.close_target_gap(qc, tp, tc),
                        ),
                    ];
                    ((Some(qc), Some(tc)), predecessor(cell.m, from))
                }
                (State::GapQ, &[.., qp, qc], &[.., tc]) => {
                    let up = grid.get(i - 1, j);
                    q = &q[..i];
                    let from = [
                        (State::Match, up.m, scoring.open_query_gap(qp, qc, tc)),
                        (State::GapQ, up.gap_q, scoring.extend_query_gap(qp, qc)),
                    ];
                    ((Some(qc), None), predecessor(cell.gap_q, from))
                }
                (State::GapT, &[.., qc], &[.., tp, tc]) => {
                    let left = grid.get(i, j - 1);
                    t = &t[..j];
                    let from = [
                        (State::Match, left.m, scoring.open_target_gap(qc, tp, tc)),
                        (State::GapT, left.gap_t, scoring.extend_target_gap(tp, tc)),
                    ];
                    ((None, Some(tc)), predecessor(cell.gap_t, from))
                }
                // Only the anchor is left.
                _ => break,
            };
            columns.push(column);
            let Some(previous) = previous else {
                debug_assert!(false, "no predecessor of {state:?} at ({i},{j})");
                break;
            };
            state = previous;
        }
        columns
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
