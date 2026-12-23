//! Kani harnesses for small arithmetic and coordinate invariants.
//!
//! This module is included only by the crate root under `cfg(kani)`.  The
//! harnesses intentionally use the production functions and representations;
//! they do not reimplement the properties being checked.

/// `flat_idx` must map every valid DSM coordinate into its six-by-six-by-six
/// by-six storage table.
#[kani::proof]
fn flat_idx_is_bounded_for_every_dsm_coordinate() {
    let q1: u8 = kani::any();
    let q2: u8 = kani::any();
    let t1: u8 = kani::any();
    let t2: u8 = kani::any();
    kani::assume(q1 < 6);
    kani::assume(q2 < 6);
    kani::assume(t1 < 6);
    kani::assume(t2 < 6);

    let index = crate::dsm::flat_idx(q1, q2, t1, t2);
    assert!(index < 6 * 6 * 6 * 6);
}
