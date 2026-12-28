//! Dinucleotide stacking energy matrices (DSM) for RNA and DNA duplexes
//!
//! Tables encode nearest-neighbor thermodynamic parameters for RNA/RNA, DNA/DNA and RNA/DNA
//! duplexes.
//! Table values are free energies in the integer units of [`Energy`].
//!
//! Indices: `[q1][q2][t1][t2]` = stacking energy for:
//! ```text
//! Query:  5'─ q1 ─ q2 ─ 3'
//!             |    |
//! Target: 3'─ t1 ─ t2 ─ 5'
//! ```
//!
//! # Initiation
//!
//! Joining two strands costs energy once per duplex, however long it is and
//! whatever its ends are: 4.09 kcal/mol for RNA at 37 °C in Turner 2004. Each
//! table comes with this value. The end cells, `X-/X-` and `-X/-X`, hold only
//! what an end adds to it, such as the penalty for ending on an A-U pair.

use std::path::Path;

use crate::error::{Error, Result};
use crate::types::{DsmId, Energy, SYMBOL_COUNT};

mod model;
mod parse;
mod tables;

pub use model::ScoringModel;

/// Rank used for a missing base or a boundary in scoring tables.
pub(crate) const GAP: u8 = 0;

/// No table entry may be larger than this, positive or negative.
///
/// Fits an unobserved step (20 kcal/mol) plus the highest penalty on two bases (50 each).
pub(crate) const MAX_ENERGY: Energy = Energy(1_200_000);

pub(crate) type DsmTable = [[[[i32; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT];

pub(crate) const DSM_FLAT_SIZE: usize = SYMBOL_COUNT.pow(4);

pub(crate) const DSM_HEADER: [&str; 5] = ["q1", "q2", "t1", "t2", "delta_g_kcal_per_mol"];

#[inline(always)]
pub(crate) const fn flat_idx(q1: u8, q2: u8, t1: u8, t2: u8) -> usize {
    (q1 as usize) * SYMBOL_COUNT.pow(3)
        + (q2 as usize) * SYMBOL_COUNT.pow(2)
        + (t1 as usize) * SYMBOL_COUNT
        + t2 as usize
}

fn for_each_cell(mut f: impl FnMut(usize, usize, usize, usize)) {
    for q1 in 0..SYMBOL_COUNT {
        for q2 in 0..SYMBOL_COUNT {
            for t1 in 0..SYMBOL_COUNT {
                for t2 in 0..SYMBOL_COUNT {
                    f(q1, q2, t1, t2);
                }
            }
        }
    }
}

const MODELS: [(&str, &str); 4] = [
    ("t04", "Turner 2004, RNA/RNA"),
    ("slh04", "SantaLucia & Hicks 2004, DNA/DNA"),
    ("s95-rna-dna", "Sugimoto 1995, RNA query / DNA target"),
    ("s95-dna-rna", "Sugimoto 1995, DNA query / RNA target"),
];

const NAMES: [&str; MODELS.len()] = {
    let mut names = [""; MODELS.len()];
    let mut i = 0;
    while i < names.len() {
        names[i] = MODELS[i].0;
        i += 1;
    }
    names
};

/// Service for managing and loading dinucleotide stacking models (DSM).
pub struct DsmRegistry;

impl DsmRegistry {
    /// List all available DSM string identifiers (for CLI/UI).
    pub const fn all_names() -> &'static [&'static str] {
        &NAMES
    }

    /// List the bundled parameter sets as `(identifier, description)` pairs (for CLI/UI).
    pub const fn all_models() -> &'static [(&'static str, &'static str)] {
        &MODELS
    }

    /// Accept a bundled identifier or a path to an existing TSV table.
    pub fn parse_id(s: &str) -> Result<DsmId> {
        if NAMES.contains(&s) || Path::new(s).is_file() {
            Ok(DsmId(s.to_string()))
        } else {
            Err(Error::Dsm(format!(
                "unknown energy parameter set '{s}': expected one of {} or a path to a TSV table",
                NAMES.join(", ")
            )))
        }
    }

    /// Load a bundled table, interpolating between bracket temperatures if needed,
    /// or parse the user TSV at `id`, which is used as-is whatever `temperature` is.
    ///
    /// Returns the initiation energy and the table.
    pub(crate) fn load(id: &DsmId, temperature: i32) -> Result<(Energy, DsmTable)> {
        match id.0.as_str() {
            "s95-rna-dna" => Self::load_canonical("s95", temperature),
            "s95-dna-rna" => {
                let (init, table) = Self::load_canonical("s95", temperature)?;
                Ok((init, transpose_table(&table)))
            }
            name if NAMES.contains(&name) => Self::load_canonical(name, temperature),
            path => parse::parse_tsv(&fs_err::read_to_string(path)?)
                .map_err(|e| Error::Dsm(format!("{path}: {e}"))),
        }
    }

    fn load_canonical(name: &str, temperature: i32) -> Result<(Energy, DsmTable)> {
        let entries = tables::TABLES.iter().filter(|e| e.0 == name);
        if let Some(&(_, _, init, table)) = entries.clone().find(|e| e.1 == temperature) {
            return Ok((init, *table));
        }
        let lo = entries
            .clone()
            .filter(|e| e.1 < temperature)
            .max_by_key(|e| e.1);
        let hi = entries.filter(|e| e.1 > temperature).min_by_key(|e| e.1);
        let (Some(&(_, lo_t, lo_init, lo_table)), Some(&(_, hi_t, hi_init, hi_table))) = (lo, hi)
        else {
            return Err(Error::Dsm(format!(
                "energy parameter set '{name}' has no bundled table bracketing {temperature}C"
            )));
        };
        Ok(interpolate_tables(
            lo_init,
            lo_table,
            hi_init,
            hi_table,
            [f64::from(temperature), f64::from(lo_t), f64::from(hi_t)],
        ))
    }
}

fn interpolate_tables(
    init_1: Energy,
    table_1: &DsmTable,
    init_2: Energy,
    table_2: &DsmTable,
    temps: [f64; 3],
) -> (Energy, DsmTable) {
    let mut table = [[[[0i32; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT];
    for_each_cell(|q1, q2, t1, t2| {
        table[q1][q2][t1][t2] = lerp(table_1[q1][q2][t1][t2], table_2[q1][q2][t1][t2], temps);
    });
    (Energy(lerp(init_1.0, init_2.0, temps)), table)
}

/// Swap query and target strands: `out[q1][q2][t1][t2] = table[t2][t1][q2][q1]`.
fn transpose_table(table: &DsmTable) -> DsmTable {
    let mut out = [[[[0i32; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT];
    for_each_cell(|q1, q2, t1, t2| {
        out[q1][q2][t1][t2] = table[t2][t1][q2][q1];
    });
    out
}

fn lerp(v1: i32, v2: i32, temps: [f64; 3]) -> i32 {
    let [t0, t1, t2] = temps;
    let diff = i64::from(v1) - i64::from(v2);
    ((t0 - t2) / (t1 - t2) * diff as f64 + f64::from(v2)).round() as i32
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::Base;

    #[test]
    fn pairing_policy_uses_physical_duplex_bases() {
        assert!(Base::A.pair_type(Base::U).is_match(false));
        assert!(Base::G.pair_type(Base::U).is_match(true));
        assert!(!Base::G.pair_type(Base::U).is_match(false));
        assert!(!Base::G.pair_type(Base::A).is_match(true));
    }

    #[test]
    fn score_returns_nonzero_for_valid_pairs() {
        let (init, source) = DsmRegistry::load(&DsmId::from("t04"), 37).unwrap();
        let model = ScoringModel::new(&source, init, Energy::from_kcal(0.0));
        let stack = model.stack(Base::A, Base::C, Base::U, Base::G);
        let gap = model.cell(GAP, Base::A.as_u8(), GAP, Base::U.as_u8());
        assert!(
            gap != 0 || stack != Energy(0),
            "At least one transition query should be non-zero"
        );
    }

    #[test]
    fn gg_cc_stack_is_strongest() {
        let (init, source) = DsmRegistry::load(&DsmId::from("t04"), 37).unwrap();
        let model = ScoringModel::new(&source, init, Energy::from_kcal(0.0));
        let actual = model.stack(Base::G, Base::G, Base::C, Base::C);
        assert_eq!(actual, Energy(-33016));
    }

    #[test]
    fn bundled_models_have_explicit_stack_and_initiation_energies() {
        // Values read from the generated tables/*.rs, as free energies.
        // An AC/UG stack is asymmetric in the mixed-strand model.
        for (name, init, ac_ug, gg_cc) in [
            ("t04", 41000, -21796, -33016),
            ("slh04", 19600, -14229, -18407),
            ("s95-rna-dna", 25500, -20478, -29009),
        ] {
            let (actual_init, table) = DsmRegistry::load(&DsmId::from(name), 37).unwrap();
            assert_eq!(actual_init, Energy(init), "{name}");
            assert_eq!(table[1][2][5][3], ac_ug, "{name}");
            assert_eq!(table[3][3][2][2], gg_cc, "{name}");
            assert_eq!(table[0][0][0][0], 200000, "omitted transition in {name}");
        }
        let (init, reversed) = DsmRegistry::load(&DsmId::from("s95-dna-rna"), 37).unwrap();
        assert_eq!(init, Energy(25500));
        // AC/UG (RNA/DNA) becomes GU/CA (DNA/RNA), not a plain transpose.
        assert_eq!(reversed[3][5][2][1], -20478);
    }

    #[test]
    fn temperature_interpolation_uses_bracketing_integer_energies() {
        let (init, table) = DsmRegistry::load(&DsmId::from("t04"), 31).unwrap();
        // Midpoint of 25C and 37C: initiation (40800 + 41000)/2;
        // AC/UG stack -(25372 + 21796)/2; GG/CC -(36919 + 33016)/2;
        // A-U end (6553 + 5176)/2.
        assert_eq!(init, Energy(40900));
        assert_eq!(table[1][2][5][3], -23584);
        assert_eq!(table[3][3][2][2], -34968);
        assert_eq!(table[1][0][5][0], 5865);
        assert!(DsmRegistry::load(&DsmId::from("missing"), 37).is_err());
        assert!(DsmRegistry::load(&DsmId::from("t04"), 51).is_err());
    }

    #[test]
    fn interpolation_rounds_exact_half_away_from_zero() {
        // temps: [target, v1's knot, v2's knot]; 31C sits exactly midway in 25..37.
        assert_eq!(lerp(1, 2, [31.0, 25.0, 37.0]), 2);
        assert_eq!(lerp(-1, -2, [31.0, 25.0, 37.0]), -2);
        assert_eq!(lerp(1_200_000, 1_200_001, [31.0, 25.0, 37.0]), 1_200_001);
    }

    #[test]
    fn energy_conversion_roundtrips() {
        let (init, source) = DsmRegistry::load(&DsmId::from("t04"), 37).unwrap();
        let model = ScoringModel::new(&source, init, Energy::from_kcal(0.0));
        let energy = model.ungapped_duplex_energy(&[Base::G; 2], &[Base::C; 2]);
        assert!((energy.to_kcal() - 0.7984).abs() < 0.001);
    }

    #[test]
    fn transpose_swaps_both_pairs() {
        let (init, source) = DsmRegistry::load(&DsmId::from("t04"), 37).unwrap();
        let right = ScoringModel::new(&source, init, Energy::from_kcal(0.005));
        let left = right.transpose();
        for q1 in 0u8..6 {
            for q2 in 0u8..6 {
                for t1 in 0u8..6 {
                    for t2 in 0u8..6 {
                        assert_eq!(
                            left.cell(q1, q2, t1, t2),
                            right.cell(q2, q1, t2, t1),
                            "transpose mismatch at ({},{},{},{})",
                            q1,
                            q2,
                            t1,
                            t2
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn user_tsv_path_loads_as_matrix() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("custom.tsv");
        fs_err::write(
            &path,
            "q1\tq2\tt1\tt2\tdelta_g_kcal_per_mol\n-\t-\t-\t-\t4.1\nA\tC\tU\tG\t-2.1805\n",
        )
        .unwrap();
        let id = DsmRegistry::parse_id(path.to_str().unwrap()).unwrap();
        let (init, table) = DsmRegistry::load(&id, 37).unwrap();
        assert_eq!(init, Energy(41000));
        assert_eq!(table[1][2][5][3], -21805);
        assert!(DsmRegistry::parse_id("no-such-model").is_err());
        assert!(DsmRegistry::load(&DsmId::from("/no/such/file.tsv"), 37).is_err());
    }

    fn table_hash(table: &DsmTable) -> u64 {
        table
            .iter()
            .flatten()
            .flatten()
            .flatten()
            .fold(0u64, |h, &v| {
                h.wrapping_mul(31).wrapping_add(v as u32 as u64)
            })
    }

    /// Pin every cell of every bundled model's 6^4 tensor at its default temperature.
    ///
    /// A single flipped cell changes the hash. After an intentional table update,
    /// take the new value from this assertion's failure output.
    #[test]
    fn bundled_model_tables_are_bitwise_stable() {
        for (name, expected) in [
            ("t04", 0xAE51_AFDF_14D8_967D_u64),
            ("slh04", 0x93E0_8599_A60D_2230),
            ("s95-rna-dna", 0x56AD_D4A0_752E_C63C),
            ("s95-dna-rna", 0x0D67_1F60_2BF0_8B4C),
        ] {
            let (_, table) = DsmRegistry::load(&DsmId::from(name), 37).unwrap();
            assert_eq!(
                table_hash(&table),
                expected,
                "{name} table changed — if intentional, update the hash",
            );
        }
    }
}
