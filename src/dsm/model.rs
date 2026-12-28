use crate::error::Result;

use crate::types::{Base, DsmId, Energy, SYMBOL_COUNT};

use super::{flat_idx, for_each_cell, DsmRegistry, DsmTable, DSM_FLAT_SIZE, GAP, MAX_ENERGY};

/// Penalty-adjusted flat table of free energies for one orientation.
#[derive(Clone, Debug)]
pub struct ScoringModel {
    table: [i32; DSM_FLAT_SIZE],
    /// Cost of joining the two strands, charged once per duplex.
    initiation: Energy,
}

impl ScoringModel {
    /// Load the bundled table for `id` at `temperature` and apply `penalty`.
    pub fn load(id: &DsmId, temperature: i32, penalty: Energy) -> Result<Self> {
        let (initiation, source_table) = DsmRegistry::load(id, temperature)?;
        Ok(Self::new(&source_table, initiation, penalty))
    }

    /// Create a new scoring model from a source table and initiation energy.
    pub fn new(source_table: &DsmTable, initiation: Energy, penalty: Energy) -> Self {
        let mut table = [0i32; DSM_FLAT_SIZE];
        for_each_cell(|q1, q2, t1, t2| {
            let energy = source_table[q1][q2][t1][t2];
            let [q1, q2, t1, t2] = [q1, q2, t1, t2].map(|rank| rank as u8);
            let added = i32::from(q2 != GAP) + i32::from(t2 != GAP);
            table[flat_idx(q1, q2, t1, t2)] = energy + penalty.0 * added;
        });

        for (i, &val) in table.iter().enumerate() {
            assert!(
                val.unsigned_abs() <= MAX_ENERGY.0.unsigned_abs(),
                "table entry {i} = {val} is larger than {}",
                MAX_ENERGY.0,
            );
        }

        Self { table, initiation }
    }

    #[inline(always)]
    pub(crate) fn table_ptr(&self) -> *const i32 {
        self.table.as_ptr()
    }

    /// Produce a left-canonical (transposed) copy.
    pub fn transpose(&self) -> ScoringModel {
        let mut table = [0i32; DSM_FLAT_SIZE];
        for q1 in 0..SYMBOL_COUNT as u8 {
            for q2 in 0..SYMBOL_COUNT as u8 {
                for t1 in 0..SYMBOL_COUNT as u8 {
                    for t2 in 0..SYMBOL_COUNT as u8 {
                        let dst = flat_idx(q1, q2, t1, t2);
                        let src = flat_idx(q2, q1, t2, t1);
                        table[dst] = self.table[src];
                    }
                }
            }
        }
        Self {
            table,
            initiation: self.initiation,
        }
    }

    /// Point query for one table cell in the canonical 4-base tensor.
    #[inline(always)]
    pub(crate) fn cell(&self, q1: u8, q2: u8, t1: u8, t2: u8) -> i32 {
        debug_assert!(q1 < 6 && q2 < 6 && t1 < 6 && t2 < 6);
        let idx = flat_idx(q1, q2, t1, t2);
        // SAFETY: All args are in 0..6. Max idx = 1295 < 1296.
        unsafe { *self.table.get_unchecked(idx) }
    }

    /// Free energy of `q1` `q2` stacked over `t1` `t2`.
    #[inline(always)]
    pub(crate) fn stack(&self, q1: Base, q2: Base, t1: Base, t2: Base) -> Energy {
        Energy(self.cell(q1.as_u8(), q2.as_u8(), t1.as_u8(), t2.as_u8()))
    }

    /// Free energy of a continuous, ungapped anti-parallel duplex: initiation plus its stacks.
    ///
    /// Query and target are both in duplex-column order: query 5'→3' and the
    /// physical target 3'→5', so paired positions advance together.
    pub(crate) fn ungapped_duplex_energy(&self, query: &[Base], target: &[Base]) -> Energy {
        assert_eq!(query.len(), target.len(), "index is damaged; rebuild it");
        query
            .windows(2)
            .zip(target.windows(2))
            .map(|(q, t)| self.stack(q[0], q[1], t[0], t[1]))
            .fold(self.initiation, |total, stack| total + stack)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn empty_source() -> DsmTable {
        [[[[0; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT]
    }

    #[test]
    fn runtime_table_and_ungapped_energy_use_physical_target_order() {
        let mut source = empty_source();
        source[Base::A.as_usize()][Base::C.as_usize()][Base::U.as_usize()][Base::G.as_usize()] = 11;
        source[Base::C.as_usize()][Base::G.as_usize()][Base::G.as_usize()][Base::C.as_usize()] = 17;
        let model = ScoringModel::new(&source, Energy::from_kcal(0.0), Energy::from_kcal(0.0));

        assert_eq!(model.stack(Base::A, Base::C, Base::U, Base::G), Energy(11));
        assert_eq!(model.stack(Base::A, Base::C, Base::A, Base::C), Energy(0));
        assert_eq!(
            model
                .ungapped_duplex_energy(&[Base::A, Base::C, Base::G], &[Base::U, Base::G, Base::C]),
            Energy(28)
        );
    }

    #[test]
    #[should_panic(expected = "Energy addition overflowed i32")]
    fn ungapped_energy_overflow_panics() {
        let mut source = empty_source();
        source[Base::G.as_usize()][Base::G.as_usize()][Base::C.as_usize()][Base::C.as_usize()] =
            MAX_ENERGY.0;
        let model = ScoringModel::new(&source, Energy::from_kcal(0.0), Energy::from_kcal(0.0));

        model.ungapped_duplex_energy(&[Base::G; 1_800], &[Base::C; 1_800]);
    }

    /// Summed over a duplex, this charges every nucleotide once.
    #[test]
    fn a_column_pays_for_each_base_it_adds() {
        let unit = Energy::from_kcal(0.005);
        let charged = ScoringModel::new(&empty_source(), Energy::from_kcal(0.0), unit);

        for_each_cell(|q1, q2, t1, t2| {
            let [q1, q2, t1, t2] = [q1, q2, t1, t2].map(|rank| rank as u8);
            let added = i32::from(q2 != GAP) + i32::from(t2 != GAP);
            assert_eq!(charged.cell(q1, q2, t1, t2), unit.0 * added);
        });
    }
}
