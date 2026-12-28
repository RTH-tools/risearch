//! DP scoring interface.
//!
//! The [`GotohScoring`] trait keeps Gotoh's state transitions separate from
//! where costs come from. Lower is better.
//!
//! Two ways to read costs:
//!
//! - [`GotohRowProfile`]: row-local lookup lanes
//!   for the hot inner loop (fixed `(qp, qc)` per row, varying `(tp, tc)` per column).
//! - [`GotohScoring`]: Trait for point-lookup used in initialization and traceback.

/// Point-lookup interface for DP scoring.
///
/// Implementations must provide costs for all Gotoh 3-state transitions
/// given rank-indexed symbols.
pub trait GotohScoring {
    /// Row profile type used by the inner loop.
    type RowProfile: GotohRowProfile;

    /// Build a row-local lookup for the given previous/current `q` symbols.
    fn row_profile(&self, qp: u8, qc: u8) -> Self::RowProfile;

    /// M <- M transition cost: continue diagonally.
    fn r#match(&self, qp: u8, qc: u8, tp: u8, tc: u8) -> i32;

    /// M <- GapQ transition cost: leave the Q-only state diagonally.
    fn close_query_gap(&self, qp: u8, qc: u8, tc: u8) -> i32;

    /// M <- GapT transition cost: leave the T-only state diagonally.
    fn close_target_gap(&self, qc: u8, tp: u8, tc: u8) -> i32;

    /// GapQ <- M transition cost: enter the Q-only state.
    fn open_query_gap(&self, qp: u8, qc: u8, tc: u8) -> i32;

    /// GapQ <- GapQ transition cost: continue the Q-only state.
    fn extend_query_gap(&self, qp: u8, qc: u8) -> i32;

    /// GapT <- M transition cost: enter the T-only state.
    fn open_target_gap(&self, qc: u8, tp: u8, tc: u8) -> i32;

    /// GapT <- GapT transition cost: continue the T-only state.
    fn extend_target_gap(&self, tp: u8, tc: u8) -> i32;

    /// Boundary transition cost.
    fn boundary(&self, qc: u8, tc: u8) -> i32;
}

/// Row-local precomputed lookup for the hot inner loop.
pub trait GotohRowProfile {
    /// Number of rank-indexed symbols in each row-local lookup lane.
    const SYMBOL_COUNT: usize;

    fn match_ptr(&self) -> *const i32;
    fn close_query_gap_ptr(&self) -> *const i32;
    fn open_query_gap_ptr(&self) -> *const i32;
    fn close_target_gap_ptr(&self) -> *const i32;
    fn open_target_gap_ptr(&self) -> *const i32;
    fn extend_target_gap_ptr(&self) -> *const i32;
    fn boundary_ptr(&self) -> *const i32;
    fn ext_qgap(&self) -> i32;
}
