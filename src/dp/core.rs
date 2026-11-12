use std::cmp::max;

use crate::dp::gotoh::Gotoh;
use crate::dp::scoring::{GotohRowProfile, GotohScoring};

use super::{is_valid_score, max3, BestScore, DpCell, Scratch};

impl<S: GotohScoring> Gotoh<S> {
    #[inline(never)]
    pub(super) fn main_loop(scoring: &S, scratch: &mut Scratch, best: &mut BestScore) {
        let (q_ptr, t_ptr) = (scratch.q.as_ptr(), scratch.t.as_ptr());
        let (q_len, t_len) = (scratch.q.len(), scratch.t.len());
        // SAFETY: The entire block relies on these invariants:
        // - q_ptr valid for reads [0, q_len), t_ptr for [0, t_len), and grid
        //   allocated as (q_len+1) x (t_len+1), all from Scratch::load(), so
        //   all (i,j) with i in 0..q_len, j in 0..t_len are in-bounds
        // - symbols in symbol index range: precondition of Gotoh::extend()
        unsafe {
            let ptr = scratch.grid.as_mut_ptr();
            let width = scratch.grid.width();

            for i in 3..q_len {
                let prev_row_offset = (i - 1) * width;
                let curr_row_offset = i * width;

                let row = scoring.row_profile(*q_ptr.add(i - 1), *q_ptr.add(i));
                let match_ptr = row.match_ptr();
                let close_qgap = row.close_query_gap_ptr();
                let open_qgap = row.open_query_gap_ptr();
                let close_tgap = row.close_target_gap_ptr();
                let open_tgap = row.open_target_gap_ptr();
                let extend_tgap = row.extend_target_gap_ptr();
                let boundary = row.boundary_ptr();
                let ext_qgap = row.ext_qgap();

                // Frontier columns (j < 3) for this row, visited before the
                // inner loop to maintain row-major best-score order.
                let row_base = ptr.add(curr_row_offset);
                for j in 0..3 {
                    let m = (*row_base.add(j)).m;
                    if is_valid_score(m) {
                        let tc = *t_ptr.add(j) as usize;
                        best.update_if_better(
                            m,
                            *boundary.add(tc * S::RowProfile::SYMBOL_COUNT),
                            i,
                            j,
                        );
                    }
                }

                // previous and current t symbol
                let mut tp = *t_ptr.add(2) as usize;
                let mut tc_ptr = t_ptr.add(3);

                // previous row: read only
                let mut diag = *ptr.add(prev_row_offset + 2);
                let mut up_ptr = ptr.add(prev_row_offset + 3);

                // current row: read and write
                let mut left = *ptr.add(curr_row_offset + 2);
                let mut curr_ptr = ptr.add(curr_row_offset + 3);

                for j in 3..t_len {
                    let up = *up_ptr;
                    let tc = *tc_ptr as usize;
                    let tt = tp * S::RowProfile::SYMBOL_COUNT + tc;

                    let m = max3(
                        diag.m + *match_ptr.add(tt),
                        diag.gap_q + *close_qgap.add(tc),
                        diag.gap_t + *close_tgap.add(tt),
                    );
                    let gap_q = max(
                        up.m + *open_qgap.add(tc * S::RowProfile::SYMBOL_COUNT),
                        up.gap_q + ext_qgap,
                    );
                    let gap_t = max(
                        left.m + *open_tgap.add(tt),
                        left.gap_t + *extend_tgap.add(tt),
                    );
                    let curr = DpCell { m, gap_q, gap_t };

                    best.update_if_better(m, *boundary.add(tc * S::RowProfile::SYMBOL_COUNT), i, j);
                    *curr_ptr = curr;

                    diag = up;
                    left = curr;
                    up_ptr = up_ptr.add(1);
                    curr_ptr = curr_ptr.add(1);
                    tc_ptr = tc_ptr.add(1);
                    tp = tc;
                }
            }
        }
    }
}
