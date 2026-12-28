//! Gotoh 3-state DP over ranked symbol streams.
//!
//! A window arrives as dense `u8` ranks in DP order, every transition score
//! comes from a [`GotohScoring`] implementation, and results are plain `i32`.
//! What symbols mean is up to the caller.

mod core;
mod gotoh;
mod init;
#[cfg(test)]
mod reference_tests;
mod scoring;

pub(crate) use gotoh::Gotoh;
pub(crate) use scoring::{GotohRowProfile, GotohScoring};
use std::cmp::max;

/// Most symbols past the anchor, per side, that [`Gotoh::extend`] accepts.
///
/// The NEG_INF drift proof below is only valid within this bound.
const MAX_EXT: usize = 256;

/// Negative infinity for the (max, +) semiring over DP scores.
///
/// Must satisfy two invariants (enforced by compile-time assert below):
/// 1. Invalid scores can never drift into valid range through accumulated adds
/// 2. No i32 underflow from accumulated negative scores
const NEG_INF: i32 = -1_500_000_000;

#[inline(always)]
fn is_valid_score(score: i32) -> bool {
    score > NEG_INF
}

/// Conservative upper bound on |score| from a single scoring transition.
/// This is a DP arithmetic bound; implementations of [`GotohScoring`] must keep
/// individual transition scores within it to prevent overflow during DP
/// accumulation.
pub(crate) const MAX_TRANSITION_SCORE: i64 = 1_200_000;

// Compile-time proof that NEG_INF arithmetic is safe for MAX_EXT.
const _: () = {
    // Longest path: MAX_EXT steps on each side, then the boundary
    let max_drift = (2 * MAX_EXT as i64 + 1) * MAX_TRANSITION_SCORE;
    let neg_inf_abs = -(NEG_INF as i64);

    // Invalid scores must stay below valid range after max positive drift
    assert!(
        neg_inf_abs > 2 * max_drift,
        "NEG_INF too close to zero: invalid scores could enter valid range"
    );
    // NEG_INF minus max negative drift must not underflow i32
    assert!(
        neg_inf_abs + max_drift < (i32::MAX as i64 + 1),
        "NEG_INF too close to i32::MIN: arithmetic could overflow"
    );
};

/// Tracks the best scoring position found during DP extension.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct BestScore {
    score: i32,
    /// Query-side offset of the best cell, in DP order from the anchor column.
    q_idx: usize,
    /// Target-side offset of the best cell, in DP order from the anchor column.
    t_idx: usize,
}

impl BestScore {
    fn new(score: i32) -> Self {
        Self {
            score,
            q_idx: 0,
            t_idx: 0,
        }
    }

    /// Update if `val + term` exceeds current best.
    #[inline(always)]
    fn update_if_better(&mut self, val: i32, term: i32, q_idx: usize, t_idx: usize) {
        let curr = val + term;
        if curr > self.score {
            self.score = curr;
            self.q_idx = q_idx;
            self.t_idx = t_idx;
        }
    }
}

/// Maximum of three values.
#[inline(always)]
fn max3(a: i32, b: i32, c: i32) -> i32 {
    max(max(a, b), c)
}

/// Single DP cell: all three state scores packed together.
///
/// `repr(C)` guarantees field order and no padding (3 x i32 = 12 bytes).
/// The DP reads several states of one (i,j) together, so they sit side by
/// side in memory.
#[repr(C)]
#[derive(Clone, Copy)]
struct DpCell {
    m: i32,     // Diagonal state: consume q and t
    gap_q: i32, // Q-only state: consume q
    gap_t: i32, // T-only state: consume t
}

impl DpCell {
    const EMPTY: Self = Self {
        m: NEG_INF,
        gap_q: NEG_INF,
        gap_t: NEG_INF,
    };
}

/// Interleaved DP grid storing `DpCell` per position.
///
/// Row-major layout: cell (i, j) is at index `i * width + j`.
/// Reused across extensions: grows on demand, never cleared.
#[derive(Default)]
struct DpGrid {
    data: Vec<DpCell>,
    width: usize,
}

impl DpGrid {
    /// Resize without clearing. Caller must ensure all accessed cells are initialized.
    /// Clearing would cost O(n^2) per extension.
    #[inline]
    fn resize(&mut self, width: usize, height: usize) {
        let new_len = width * height;
        if self.data.len() < new_len {
            self.data.resize(new_len, DpCell::EMPTY);
        }
        self.width = width;
    }

    #[inline(always)]
    fn get(&self, i: usize, j: usize) -> DpCell {
        let idx = i * self.width + j;
        debug_assert!(
            idx < self.data.len(),
            "DpGrid::get out of bounds: ({}, {}) idx={} len={}",
            i,
            j,
            idx,
            self.data.len()
        );
        // SAFETY: Bounds verified by debug_assert above. In release, callers
        // (init, core, trace) only access indices within the grid allocation
        // established by Scratch::load().
        unsafe { *self.data.get_unchecked(idx) }
    }

    #[inline(always)]
    fn as_mut_ptr(&mut self) -> *mut DpCell {
        self.data.as_mut_ptr()
    }

    #[inline(always)]
    fn width(&self) -> usize {
        self.width
    }
}

/// Work memory of one pass: both windows in DP order and the grid sized for them.
#[derive(Default)]
struct Scratch {
    grid: DpGrid,
    q: Vec<u8>,
    t: Vec<u8>,
}

impl Scratch {
    /// The only writer of the windows, so the grid always fits them.
    fn load(&mut self, q: impl Iterator<Item = u8>, t: impl Iterator<Item = u8>) {
        self.q.clear();
        self.q.extend(q);
        self.t.clear();
        self.t.extend(t);
        self.grid.resize(self.t.len() + 1, self.q.len() + 1);
    }
}

#[cfg(test)]
mod tests {
    use super::BestScore;

    /// Only a strictly better cell may move the endpoint. Cells are visited in
    /// DP order, so accepting ties would move it to the last equal cell.
    #[test]
    fn best_score_keeps_the_first_endpoint_of_an_equal_score() {
        let mut best = BestScore::new(0);
        best.update_if_better(5, 5, 1, 1);
        best.update_if_better(4, 6, 2, 2);

        assert_eq!(best.score, 10);
        assert_eq!((best.q_idx, best.t_idx), (1, 1));
    }
}

#[cfg(kani)]
mod kani_proofs {
    use super::{BestScore, MAX_EXT, MAX_TRANSITION_SCORE};

    /// `BestScore` adds one bounded DP value to one bounded transition.  The
    /// bounds are the production DP contract: at most two `MAX_EXT`-sized axes
    /// contribute a transition at `MAX_TRANSITION_SCORE` per step.
    #[kani::proof]
    fn best_score_update_is_safe_and_selects_only_strict_improvements() {
        const MAX_PATH_SCORE: i32 = (2 * MAX_EXT as i64 * MAX_TRANSITION_SCORE) as i32;
        const MAX_TRANSITION: i32 = MAX_TRANSITION_SCORE as i32;

        let initial: i32 = kani::any();
        let value: i32 = kani::any();
        let term: i32 = kani::any();
        let q_idx: usize = kani::any();
        let t_idx: usize = kani::any();
        kani::assume(value >= -MAX_PATH_SCORE);
        kani::assume(value <= MAX_PATH_SCORE);
        kani::assume(term >= -MAX_TRANSITION);
        kani::assume(term <= MAX_TRANSITION);

        let mut best = BestScore {
            score: initial,
            q_idx: 0,
            t_idx: 0,
        };
        let candidate = value + term;
        best.update_if_better(value, term, q_idx, t_idx);

        if candidate > initial {
            assert_eq!(best.score, candidate);
            assert_eq!(best.q_idx, q_idx);
            assert_eq!(best.t_idx, t_idx);
        } else {
            assert_eq!(best.score, initial);
            assert_eq!(best.q_idx, 0);
            assert_eq!(best.t_idx, 0);
        }
    }
}
