//! Gotoh 3-state DP that extends a duplex in one direction.
//!
//! The states differ only in what they consume:
//! - `m`: one base of `q` and one of `t`
//! - `gap_q`: one base of `q`
//! - `gap_t`: one base of `t`
//!
//! The caller fills in the [`Costs`], and the lowest total wins.

use std::cmp::min;

use crate::types::{AlignColumn, Base, SYMBOL_COUNT};

/// Most bases past the anchor, per side, that [`Gotoh::extend`] accepts.
///
/// The INF drift proof below is only valid within this bound.
pub(crate) const MAX_EXT: usize = 256;

/// Infinity for the (min, +) semiring over DP costs.
///
/// Must satisfy two invariants (enforced by compile-time assert below):
/// 1. Unreachable costs can never drift into valid range through accumulated adds
/// 2. No i32 overflow from accumulated positive costs
const INF: i32 = 1_500_000_000;

/// Conservative upper bound on the |cost| of a single transition, so that adding
/// costs up cannot overflow. The caller must keep [`Costs`] within it.
pub(crate) const MAX_TRANSITION_COST: i64 = 1_200_000;

// Compile-time proof that INF arithmetic is safe for MAX_EXT.
const _: () = {
    // Longest path: MAX_EXT steps on each side, then the boundary
    let max_drift = (2 * MAX_EXT as i64 + 1) * MAX_TRANSITION_COST;
    let inf = INF as i64;

    // Unreachable costs must stay above valid range after max negative drift
    assert!(
        inf > 2 * max_drift,
        "INF too close to zero: unreachable costs could enter valid range"
    );
    // INF plus max positive drift must not overflow i32
    assert!(
        inf + max_drift <= i32::MAX as i64,
        "INF too close to i32::MAX: arithmetic could overflow"
    );
};

/// Costs of one cell, for a fixed `(qp, qc, tc)`. Lower is better.
///
/// `repr(C)` keeps costs that are read together side by side. An entry is padded
/// to `64 B` so that a shift finds it.
#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
pub struct CellCosts {
    /// `m <- m`, by `tp`.
    pub(crate) pair: [i32; SYMBOL_COUNT],
    /// `m <- gap_q`.
    pub(crate) close_q: i32,
    /// `m <- gap_t`.
    pub(crate) close_t: i32,
    /// `gap_q <- m`.
    pub(crate) open_q: i32,
    /// `gap_t <- m` after `tc`: the next cell in the row pays it.
    pub(crate) open_t: i32,
    /// `gap_q <- gap_q`, the same in every entry.
    pub(crate) extend_q: i32,
    /// `gap_t <- gap_t`, the same in every entry.
    pub(crate) extend_t: i32,
    /// Ending the duplex here.
    pub(crate) boundary: i32,
}

/// `[qp][qc][tc]` by base code; slot 0 is never read. What the anchor needs does not
/// depend on `qp`, so it uses its own base there.
pub(crate) type Costs = [[[CellCosts; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT];

/// Lowest cost of reaching a cell in each state.
#[derive(Clone, Copy)]
struct DpCell {
    m: i32,
    gap_q: i32,
    gap_t: i32,
}

impl DpCell {
    const EMPTY: Self = Self {
        m: INF,
        gap_q: INF,
        gap_t: INF,
    };
}

/// Lowest total cost, and how far past the anchor it reaches in `q` and in `t`.
type Best = (i32, usize, usize);

/// The state a traceback is in.
enum State {
    Match,
    GapQ,
    GapT,
}

/// DP engine with its costs and reusable work memory. One instance per direction.
pub struct Gotoh {
    costs: Box<Costs>,
    q: Vec<Base>,
    t: Vec<Base>,
    /// One row of `t.len()` cells per base of `q`. Grows on demand, never cleared.
    grid: Vec<DpCell>,
    best: Best,
}

impl Gotoh {
    /// Engine for the direction that `costs` describes.
    pub fn new(costs: Costs) -> Self {
        Self {
            costs: Box::new(costs),
            q: Vec::new(),
            t: Vec::new(),
            grid: Vec::new(),
            best: (0, 0, 0),
        }
    }

    /// Extend over one window per strand and return the best cell. Both windows start
    /// at the anchor and hold at most [`MAX_EXT`] bases past it.
    #[cfg_attr(feature = "prof", inline(never))]
    pub fn extend<'a>(
        &mut self,
        q: impl Iterator<Item = &'a Base>,
        t: impl Iterator<Item = &'a Base>,
    ) -> Best {
        self.q.clear();
        self.q.extend(q);
        self.t.clear();
        self.t.extend(t);
        debug_assert!(self.q.len().max(self.t.len()) <= 1 + MAX_EXT);
        self.fill();
        self.best
    }

    /// Fill the grid row by row and keep the best cell.
    #[inline(never)]
    fn fill(&mut self) {
        let (costs, q, t) = (&*self.costs, &self.q[..], &self.t[..]);
        let anchor = costs[q[0] as usize][q[0] as usize][t[0] as usize];
        self.best = (anchor.boundary, 0, 0);
        if q.len() == 1 || t.len() == 1 {
            return;
        }
        let best = &mut self.best;
        let cells = q.len() * t.len();
        if self.grid.len() < cells {
            self.grid.resize(cells, DpCell::EMPTY);
        }
        let (mut above, rows) = self.grid[..cells].split_at_mut(t.len());

        // Row 0: the anchor, then the target-gap chain
        above[0] = DpCell {
            m: 0,
            ..DpCell::EMPTY
        };
        let mut gap_t = anchor.open_t;
        for cell in &mut above[1..] {
            *cell = DpCell {
                gap_t,
                ..DpCell::EMPTY
            };
            gap_t += anchor.extend_t;
        }

        let last = q.len() - 1;
        let rows = rows.chunks_exact_mut(t.len()).zip(q.windows(2));
        for (i, (row, step)) in (1..).zip(rows) {
            let costs = &costs[step[0] as usize][step[1] as usize];
            match (i, i == last) {
                (1, false) => fill_row::<1, false>(costs, t, above, row, i, best),
                (1, true) => fill_row::<1, true>(costs, t, above, row, i, best),
                (2, false) => fill_row::<2, false>(costs, t, above, row, i, best),
                (2, true) => fill_row::<2, true>(costs, t, above, row, i, best),
                (_, false) => fill_row::<3, false>(costs, t, above, row, i, best),
                (_, true) => fill_row::<3, true>(costs, t, above, row, i, best),
            }
            above = row;
        }
    }

    /// Columns of the last pass, from its best cell back to the anchor, which is
    /// left out.
    pub(crate) fn trace(&self) -> Vec<AlignColumn> {
        let (q, t) = (&self.q, &self.t);
        let cell = |i: usize, j: usize| self.grid[i * t.len() + j];
        // `open_t` does not depend on `qp`, so row 0 can use any.
        let costs = |i: usize, j: usize| {
            &self.costs[q[i.max(1) - 1] as usize][q[i] as usize][t[j] as usize]
        };
        let (_, mut i, mut j) = self.best;
        let mut state = State::Match;
        let mut columns = Vec::with_capacity(i + j);
        while (i, j) != (0, 0) {
            let (here, at) = (cell(i, j), costs(i, j));
            match state {
                State::Match => {
                    columns.push(AlignColumn::Pair(q[i], t[j]));
                    (i, j) = (i - 1, j - 1);
                    let from = cell(i, j);
                    state = if here.m == from.m + at.pair[t[j] as usize] {
                        State::Match
                    } else if here.m == from.gap_q + at.close_q {
                        State::GapQ
                    } else {
                        State::GapT
                    };
                }
                State::GapQ => {
                    columns.push(AlignColumn::QueryBulge(q[i]));
                    i -= 1;
                    if here.gap_q == cell(i, j).m + at.open_q {
                        state = State::Match;
                    }
                }
                State::GapT => {
                    columns.push(AlignColumn::TargetBulge(t[j]));
                    j -= 1;
                    if here.gap_t == cell(i, j).m + costs(i, j).open_t {
                        state = State::Match;
                    }
                }
            }
        }
        columns
    }
}

/// Fill row `i`, skipping the states it cannot use.
///
/// `ROW` is 1 or 2 for those rows and 3 for every later one. Past column 0, the
/// row above holds only target gaps for 1, also pairs for 2, and every state for
/// 3. A gap in the `LAST` row can no longer close, so only pairs count there.
#[inline(always)]
fn fill_row<const ROW: usize, const LAST: bool>(
    costs: &[CellCosts; SYMBOL_COUNT],
    t: &[Base],
    above: &[DpCell],
    row: &mut [DpCell],
    i: usize,
    best: &mut Best,
) {
    let CellCosts {
        extend_q, extend_t, ..
    } = costs[t[1] as usize];
    let query_gap = |up: DpCell, open_q: i32| match ROW {
        1 => INF,
        2 => up.m + open_q,
        _ => min(up.m + open_q, up.gap_q + extend_q),
    };

    // Column 0 is a query gap. Column 1 closes it, or pairs next to the anchor.
    let (t0, t1) = (t[0] as usize, t[1] as usize);
    let at = &costs[t1];
    let gap = above[0].gap_q;
    let (gap_q, m) = match ROW {
        1 => (costs[t0].open_q, at.pair[t0]),
        _ => (gap + extend_q, gap + at.close_q),
    };
    row[0] = DpCell {
        gap_q,
        ..DpCell::EMPTY
    };
    let mut left = DpCell {
        m,
        gap_q: query_gap(above[1], at.open_q),
        gap_t: INF,
    };
    row[1] = left;
    if m + at.boundary < best.0 {
        *best = (m + at.boundary, i, 1);
    }

    let (mut diag, mut tp, mut open_t) = (above[1], t1, at.open_t);
    for j in 2..t.len() {
        let (up, tc) = (above[j], t[j] as usize);
        let at = &costs[tc];
        let mut m = diag.gap_t + at.close_t;
        if ROW >= 2 {
            m = min(m, diag.m + at.pair[tp]);
        }
        if ROW >= 3 {
            m = min(m, diag.gap_q + at.close_q);
        }
        if m + at.boundary < best.0 {
            *best = (m + at.boundary, i, j);
        }

        if LAST {
            row[j].m = m;
        } else {
            left = DpCell {
                m,
                gap_q: query_gap(up, at.open_q),
                gap_t: min(left.m + open_t, left.gap_t + extend_t),
            };
            row[j] = left;
            open_t = at.open_t;
        }
        (diag, tp) = (up, tc);
    }
}

/// The DP against a slow reference that shares only the cost table.
///
/// The reference fills every state of every cell with plain recurrences, keeps
/// unreachable states as `None` instead of `INF`, and stores where each cost came
/// from instead of working it out during the traceback.
#[cfg(test)]
mod reference_tests {
    use std::array::from_fn;

    use super::{CellCosts, Costs, Gotoh, MAX_EXT, MAX_TRANSITION_COST};
    use crate::types::{
        AlignColumn::{self, Pair, QueryBulge, TargetBulge},
        Base,
    };

    const BASES: [Base; 5] = [Base::A, Base::C, Base::G, Base::N, Base::U];

    const MATCH: usize = 0;
    const GAP_Q: usize = 1;
    const GAP_T: usize = 2;

    /// Total cost and the state it came from.
    type Entry = Option<(i64, usize)>;
    type Grid = Vec<Vec<[Entry; 3]>>;

    /// A table with `pair(qp, qc, tp, tc)`, and `other(k, q, t)` for the rest: `k` counts
    /// close_q, close_t, open_q, open_t and boundary.
    fn table(
        pair: impl Fn(usize, usize, usize, usize) -> i32,
        other: impl Fn(usize, usize, usize) -> i32,
        (extend_q, extend_t): (i32, i32),
    ) -> Costs {
        from_fn(|qp| {
            from_fn(|qc| {
                from_fn(|tc| CellCosts {
                    pair: from_fn(|tp| pair(qp, qc, tp, tc)),
                    close_q: other(0, qc, tc),
                    close_t: other(1, qc, tc),
                    open_q: other(2, qp, tc),
                    open_t: other(3, qc, tc),
                    extend_q,
                    extend_t,
                    boundary: other(4, qc, tc),
                })
            })
        })
    }

    /// Mixed signs, with other multipliers on each axis so that a swap shows.
    fn synthetic_costs() -> Costs {
        table(
            |a, b, c, d| ((a * 71 + b * 47 + c * 19 + d * 11 + 7) % 29) as i32 - 18,
            |k, a, b| ((a * 37 + b * 19 + [7, 17, 3, 11, 23][k]) % 29) as i32 - 18,
            (-5, 7),
        )
    }

    fn reference(q: &[Base], t: &[Base], costs: &Costs) -> (Grid, (i64, usize, usize)) {
        let mut grid = vec![vec![[None; 3]; t.len()]; q.len()];
        grid[0][0][MATCH] = Some((0, MATCH));
        let mut best = (i64::MAX, 0, 0);
        for i in 0..q.len() {
            for j in 0..t.len() {
                let from = |i: usize, j: usize, state: usize, cost: i32| {
                    let (total, _) = grid[i][j][state]?;
                    Some((total + i64::from(cost), state))
                };
                // The first of equal totals wins.
                let lowest =
                    |entries: &[Entry]| entries.iter().copied().flatten().min_by_key(|e| e.0);
                let qp = q[i.max(1) - 1].as_usize();
                let at = |j: usize| &costs[qp][q[i].as_usize()][t[j].as_usize()];

                let mut cell = grid[i][j];
                if i > 0 && j > 0 {
                    cell[MATCH] = lowest(&[
                        from(i - 1, j - 1, MATCH, at(j).pair[t[j - 1].as_usize()]),
                        from(i - 1, j - 1, GAP_Q, at(j).close_q),
                        from(i - 1, j - 1, GAP_T, at(j).close_t),
                    ]);
                }
                if i > 0 {
                    cell[GAP_Q] = lowest(&[
                        from(i - 1, j, MATCH, at(j).open_q),
                        from(i - 1, j, GAP_Q, at(j).extend_q),
                    ]);
                }
                if j > 0 {
                    cell[GAP_T] = lowest(&[
                        from(i, j - 1, MATCH, at(j - 1).open_t),
                        from(i, j - 1, GAP_T, at(j).extend_t),
                    ]);
                }
                if let Some((total, _)) = cell[MATCH] {
                    let total = total + i64::from(at(j).boundary);
                    if total < best.0 {
                        best = (total, i, j);
                    }
                }
                grid[i][j] = cell;
            }
        }
        (grid, best)
    }

    fn check(engine: &mut Gotoh, q: &[Base], t: &[Base]) {
        let (grid, best) = reference(q, t, &engine.costs);
        let (cost, i, j) = engine.extend(q.iter(), t.iter());
        assert_eq!((i64::from(cost), i, j), best, "q={q:?} t={t:?}");

        let (mut i, mut j, mut state) = (i, j, MATCH);
        let mut columns: Vec<AlignColumn> = Vec::new();
        while (i, j) != (0, 0) {
            let (_, previous) = grid[i][j][state].unwrap();
            columns.push(match state {
                MATCH => Pair(q[i], t[j]),
                GAP_Q => QueryBulge(q[i]),
                _ => TargetBulge(t[j]),
            });
            i -= usize::from(state != GAP_T);
            j -= usize::from(state != GAP_Q);
            state = previous;
        }
        assert_eq!(engine.trace(), columns, "q={q:?} t={t:?}");

        // A window of one needs no grid.
        if q.len() == 1 || t.len() == 1 {
            return;
        }
        for (index, (expected, cell)) in grid.iter().flatten().zip(&engine.grid).enumerate() {
            let last_row = index / t.len() + 1 == q.len();
            for (state, value) in [cell.m, cell.gap_q, cell.gap_t].into_iter().enumerate() {
                let value = i64::from(value);
                match expected[state] {
                    // Gaps in the last row are not filled.
                    _ if last_row && state != MATCH => {}
                    Some((total, _)) => {
                        assert_eq!(value, total, "{index}/{state} q={q:?} t={t:?}");
                    }
                    None => assert!(value > 2 * MAX_EXT as i64 * MAX_TRANSITION_COST),
                }
            }
        }
    }

    #[test]
    fn every_short_window_matches_the_reference() {
        let longest = if cfg!(debug_assertions) { 3 } else { 5 };
        let mut windows: Vec<Vec<Base>> = vec![Vec::new()];
        let mut shorter = 0..1;
        for _ in 0..longest {
            let start = windows.len();
            for index in shorter {
                windows.extend(BASES.map(|base| [&windows[index][..], &[base]].concat()));
            }
            shorter = start..windows.len();
        }

        let mut engine = Gotoh::new(synthetic_costs());
        for q in &windows[1..] {
            for t in &windows[1..] {
                check(&mut engine, q, t);
            }
        }
    }

    #[test]
    fn the_longest_windows_and_highest_costs_match_the_reference() {
        let mut engine = Gotoh::new(synthetic_costs());
        for scale in [1, MAX_TRANSITION_COST as i32] {
            *engine.costs = table(
                |a, b, c, d| ((a * 13 + b * 7 + c * 5 + d) % 3) as i32 * scale - scale,
                |k, a, b| ((a * 7 + b * 5 + [2, 4, 1, 3, 5][k]) % 3) as i32 * scale - scale,
                (scale, -scale),
            );
            for q_len in [257, 1, 3, 256, 2, 4] {
                for t_len in [257, 2, 256, 1, 4, 3] {
                    let q: Vec<_> = BASES.into_iter().cycle().take(q_len).collect();
                    let t: Vec<_> = BASES.into_iter().rev().cycle().take(t_len).collect();
                    check(&mut engine, &q, &t);
                }
            }
        }
    }

    #[cfg(not(miri))]
    mod generated {
        use super::*;
        use proptest::prelude::*;

        proptest! {
            #[test]
            fn random_tables_and_reused_grids_match_the_reference(
                costs in prop::collection::vec(prop_oneof![
                    4 => Just(0i32),
                    4 => -1000i32..=1000,
                    1 => Just(MAX_TRANSITION_COST as i32),
                    1 => Just(-MAX_TRANSITION_COST as i32),
                ], 1296 + 5 * 36 + 2),
                windows in prop::collection::vec((prop::collection::vec(0usize..5, 1..20),
                    prop::collection::vec(0usize..5, 1..20)), 1..8),
            ) {
                let mut engine = Gotoh::new(table(
                    |a, b, c, d| costs[((a * 6 + b) * 6 + c) * 6 + d],
                    |k, a, b| costs[1296 + (k * 6 + a) * 6 + b],
                    (costs[1476], costs[1477]),
                ));
                for (q, t) in windows {
                    let [q, t] = [q, t].map(|ranks| ranks.into_iter().map(|rank| BASES[rank]).collect::<Vec<_>>());
                    check(&mut engine, &q, &t);
                }
            }
        }
    }
}
