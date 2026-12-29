//! Nearest-neighbor energies for RNA and DNA duplexes, and the TOML files they come from.
//!
//! Joining two strands costs energy once per duplex, however long it is and
//! whatever its ends are: 4.10 kcal/mol for RNA at 37 °C in Turner 2004. Each
//! model comes with this value. End entries hold only what an end adds to it,
//! such as the penalty for ending on an A-U pair.
//!
//! The bundled sets in `tables` and a user's `--params-file` share one format, with
//! the `5'→3'` query over the `3'→5'` target:
//!
//! ```toml
//! initiation = { dG37 = 4.1000, dH = 3.6000 }
//!
//! [stack]
//! "AA/UU" = { dG37 = -0.9000, dH = -6.8000 }
//! ```

use std::array::from_fn;
use std::collections::BTreeMap;
use std::fmt;
use std::path::Path;
use std::str::FromStr;

use serde::Deserialize;
use toml::{Spanned, Table};

use crate::error::Error;
use crate::types::{Base, Energy, SYMBOL_COUNT};

/// No table entry may be larger than this, positive or negative.
///
/// Fits an end without a pair (20 kcal/mol) plus the highest penalty on two bases (50 each).
pub(crate) const MAX_ENERGY: Energy = Energy(1_200_000);

/// Keeps a duplex from ending on two bases that do not pair. A rule, not an energy.
///
/// No energy may be higher.
const NO_PAIR: Energy = Energy(200_000);

/// Nearest-neighbor free energies at a chosen temperature.
///
/// Indexed by base code in canonical duplex order (`5'→3'` query over `3'→5'`
/// target). Holds pure thermodynamics — search penalties and Gotoh transition
/// layout live in [`crate::search`] and `crate::dp`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ScoringModel {
    /// Two-column transition `[q1][q2][t1][t2]`: stacks (pair→pair), and
    /// internal-loop closing (pair↔mismatch) and extension (mm→mm).
    pub(crate) pair_step: [[[[i32; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT],
    /// Duplex end energy `[q][t]`: `terminal_pair` on pairs, `NO_PAIR` on mismatches.
    pub(crate) terminal_pair: [[i32; SYMBOL_COUNT]; SYMBOL_COUNT],
    /// Query-bulge edge `[q][t]`: `bulge.closing.query` on pairs,
    /// `internal_loop.asymmetry.query` on mismatches.
    pub(crate) bulge_query_edge: [[i32; SYMBOL_COUNT]; SYMBOL_COUNT],
    /// Target-bulge edge `[q][t]`: `bulge.closing.target` on pairs,
    /// `internal_loop.asymmetry.target` on mismatches.
    pub(crate) bulge_target_edge: [[i32; SYMBOL_COUNT]; SYMBOL_COUNT],
    /// Per-nucleotide extension energy of a query bulge.
    pub(crate) bulge_query_ext: i32,
    /// Per-nucleotide extension energy of a target bulge.
    pub(crate) bulge_target_ext: i32,
    /// Cost of joining the two strands, charged once per duplex.
    pub(crate) initiation: Energy,
}

impl ScoringModel {
    /// Energies of `params` at `temperature` (°C), with those in `file` in their place.
    pub fn load(params: ParamSet, file: Option<&Path>, temperature: i32) -> Result<Self, Error> {
        let mut model = Self::default();
        mismatches().for_each(|(q, t)| model.terminal_pair[q][t] = NO_PAIR.0);

        apply(&mut model, params.text(), temperature)
            .map_err(|e| Error::Dsm(format!("{params}: {e}")))?;
        if let Some(path) = file {
            let text = fs_err::read_to_string(path)?;
            apply(&mut model, &text, temperature)
                .map_err(|e| Error::Dsm(format!("{}: {e}", path.display())))?;
        }

        let steps = model.pair_step.as_flattened_mut().as_flattened_mut();
        fill_n(steps.as_flattened_mut());
        fill_n(model.terminal_pair.as_flattened_mut());
        fill_n(model.bulge_query_edge.as_flattened_mut());
        fill_n(model.bulge_target_edge.as_flattened_mut());
        Ok(model)
    }

    /// Free energy of a duplex without bulges: initiation plus its stacks.
    ///
    /// Both strands are in duplex order, query 5'→3' and target 3'→5', so paired
    /// positions advance together.
    pub(crate) fn ungapped_duplex_energy(&self, query: &[Base], target: &[Base]) -> Energy {
        assert_eq!(query.len(), target.len(), "index is damaged; rebuild it");
        let steps = query.windows(2).zip(target.windows(2));
        steps.fold(self.initiation, |total, (q, t)| {
            let [q1, q2, t1, t2] = [q[0], q[1], t[0], t[1]].map(Base::as_usize);
            total + Energy(self.pair_step[q1][q2][t1][t2])
        })
    }
}

/// A bundled set of nearest-neighbor energies.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(
    feature = "cli",
    derive(clap::ValueEnum),
    clap(rename_all = "kebab-case")
)]
pub enum ParamSet {
    /// Turner 2004, RNA/RNA
    #[default]
    T04,
    /// SantaLucia & Hicks 2004, DNA/DNA
    Slh04,
    /// Sugimoto 1995, RNA query / DNA target
    S95RnaDna,
    /// Sugimoto 1995, DNA query / RNA target
    S95DnaRna,
}

impl ParamSet {
    /// Every bundled set.
    pub const ALL: [Self; 4] = [Self::T04, Self::Slh04, Self::S95RnaDna, Self::S95DnaRna];

    /// Name of the set, as given to `--params`.
    pub const fn name(self) -> &'static str {
        match self {
            Self::T04 => "t04",
            Self::Slh04 => "slh04",
            Self::S95RnaDna => "s95-rna-dna",
            Self::S95DnaRna => "s95-dna-rna",
        }
    }

    /// The set as a TOML parameter file, in the format `--params-file` reads.
    pub const fn text(self) -> &'static str {
        match self {
            Self::T04 => include_str!("tables/t04.toml"),
            Self::Slh04 => include_str!("tables/slh04.toml"),
            Self::S95RnaDna => include_str!("tables/s95_rna_dna.toml"),
            Self::S95DnaRna => include_str!("tables/s95_dna_rna.toml"),
        }
    }
}

impl fmt::Display for ParamSet {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

impl FromStr for ParamSet {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self, Error> {
        let set = Self::ALL.into_iter().find(|set| set.name() == name);
        set.ok_or_else(|| {
            Error::Config(format!(
                "unknown energy parameter set '{name}': expected one of {}",
                Self::ALL.map(Self::name).join(", ")
            ))
        })
    }
}

/// A parameter file. It can leave out any energy.
#[derive(Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct ParamFile {
    initiation: Option<Entry>,
    stack: BTreeMap<Columns<2, 2>, Entry>,
    terminal_pair: BTreeMap<Columns<1, 1>, Entry>,
    internal_loop: InternalLoop,
    bulge: Bulge,
}

#[derive(Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct InternalLoop {
    extension: Option<Entry>,
    asymmetry: Sides<Option<Entry>>,
    closing: BTreeMap<Columns<2, 1>, Entry>,
}

#[derive(Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct Bulge {
    extension: Sides<Option<Entry>>,
    closing: Sides<BTreeMap<Columns<1, 1>, Entry>>,
}

/// One value for extra query bases and one for extra target bases.
#[derive(Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct Sides<T> {
    query: T,
    target: T,
}

/// Base codes of a key of `LEN` columns, `PAIRS` of which pair: `AA/UC` is a `Columns<2, 1>`.
#[derive(PartialEq, Eq, PartialOrd, Ord, Deserialize)]
#[serde(try_from = "String")]
struct Columns<const LEN: usize, const PAIRS: usize>([(usize, usize); LEN]);

impl<const LEN: usize, const PAIRS: usize> Columns<LEN, PAIRS> {
    fn parse(key: &str) -> Option<Self> {
        let concrete = |b| Base::from_ascii(b).filter(|&base| base != Base::N);
        let strand = |s: &str| s.bytes().map(concrete).collect::<Option<Vec<_>>>();
        let (q, t) = key.split_once('/')?;
        let q: [Base; LEN] = strand(q)?.try_into().ok()?;
        let t: [Base; LEN] = strand(t)?.try_into().ok()?;
        let paired = (0..LEN).filter(|&i| q[i].pair_type(t[i]).is_match(true));
        (paired.count() == PAIRS).then(|| Self(from_fn(|i| (q[i] as usize, t[i] as usize))))
    }
}

impl<const LEN: usize, const PAIRS: usize> TryFrom<String> for Columns<LEN, PAIRS> {
    type Error = &'static str;

    fn try_from(key: String) -> Result<Self, Self::Error> {
        Self::parse(&key).ok_or(match (LEN, PAIRS) {
            (1, _) => "expected a pair, as in 'A/U'",
            (_, 2) => "expected two pairs, as in 'AA/UU'",
            _ => "expected a pair and a mismatch, as in 'AA/UC'",
        })
    }
}

/// One energy of a parameter file, in kcal/mol.
#[derive(Deserialize)]
#[serde(
    deny_unknown_fields,
    expecting = "an energy such as { dG37 = -0.90, dH = -6.80 }"
)]
struct Entry {
    /// Free energy at 37 °C.
    #[serde(rename = "dG37")]
    dg37: Spanned<f64>,
    /// Enthalpy, needed at any other temperature.
    #[serde(rename = "dH")]
    dh: Option<f64>,
}

impl Entry {
    /// Free energy at `temperature` (°C).
    fn at(&self, temperature: i32) -> Result<i32, String> {
        let dg37 = *self.dg37.get_ref();
        let kcal = match self.dh {
            Some(dh) => dh - (dh - dg37) * (f64::from(temperature) + 273.15) / 310.15,
            None if temperature == 37 => dg37,
            None => return Err("without 'dH', this energy holds only at 37 °C".into()),
        };
        if !(-MAX_ENERGY.to_kcal()..=NO_PAIR.to_kcal()).contains(&kcal) {
            return Err(format!(
                "{kcal:.2} kcal/mol at {temperature} °C is not between -{MAX_ENERGY} and {NO_PAIR}"
            ));
        }
        Ok(Energy::from_kcal(kcal).0)
    }
}

/// Base codes of every two concrete bases that do not pair.
fn mismatches() -> impl Iterator<Item = (usize, usize)> {
    Base::CONCRETE
        .into_iter()
        .flat_map(|q| Base::CONCRETE.map(|t| (q, t)))
        .filter(|(q, t)| !q.pair_type(*t).is_match(true))
        .map(|(q, t)| (q as usize, t as usize))
}

/// Write every energy of a parameter file into the model.
fn apply(model: &mut ScoringModel, text: &str, temperature: i32) -> Result<(), String> {
    let file: ParamFile = toml::from_str(text).map_err(|e| e.to_string())?;
    // `AA/TT` repeats `AA/UU`, which TOML only sees when both are spelled alike.
    toml::from_str::<Table>(&text.replace('T', "U")).map_err(|e| e.to_string())?;

    let (internal, bulge) = (file.internal_loop, file.bulge);
    let at = |entry: Entry| {
        let line = text[..entry.dg37.span().start].lines().count();
        let energy = entry.at(temperature);
        energy.map_err(|e| format!("line {line}: {e}"))
    };

    if let Some(entry) = file.initiation {
        model.initiation = Energy(at(entry)?);
    }
    for (Columns([(q1, t1), (q2, t2)]), entry) in file.stack {
        model.pair_step[q1][q2][t1][t2] = at(entry)?;
    }
    for (Columns([(q1, t1), (q2, t2)]), entry) in internal.closing {
        model.pair_step[q1][q2][t1][t2] = at(entry)?;
    }
    if let Some(entry) = internal.extension {
        let energy = at(entry)?;
        for (q1, t1) in mismatches() {
            mismatches().for_each(|(q2, t2)| model.pair_step[q1][q2][t1][t2] = energy);
        }
    }
    if let Some(entry) = bulge.extension.query {
        model.bulge_query_ext = at(entry)?;
    }
    if let Some(entry) = bulge.extension.target {
        model.bulge_target_ext = at(entry)?;
    }
    let (query, target) = (&mut model.bulge_query_edge, &mut model.bulge_target_edge);
    for (table, on_pairs, on_mismatches) in [
        (&mut model.terminal_pair, file.terminal_pair, None),
        (query, bulge.closing.query, internal.asymmetry.query),
        (target, bulge.closing.target, internal.asymmetry.target),
    ] {
        for (Columns([(q, t)]), entry) in on_pairs {
            table[q][t] = at(entry)?;
        }
        if let Some(entry) = on_mismatches {
            let energy = at(entry)?;
            mismatches().for_each(|(q, t)| table[q][t] = energy);
        }
    }
    Ok(())
}

/// `N` costs as much as the worst concrete base, on every axis of a table.
fn fill_n(cells: &mut [i32]) {
    let mut stride = 1;
    while stride < cells.len() {
        for i in 0..cells.len() {
            if i / stride % SYMBOL_COUNT == Base::N as usize {
                let start = i - Base::N as usize * stride;
                let worst = Base::CONCRETE.map(|base| cells[start + base as usize * stride]);
                cells[i] = worst.into_iter().max().unwrap();
            }
        }
        stride *= SYMBOL_COUNT;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    const A: usize = Base::A as usize;
    const C: usize = Base::C as usize;
    const G: usize = Base::G as usize;
    const N: usize = Base::N as usize;
    const U: usize = Base::U as usize;

    const TEMPERATURES: [i32; 5] = [0, 25, 37, 42, 50];

    fn load(set: ParamSet, temperature: i32) -> ScoringModel {
        ScoringModel::load(set, None, temperature).unwrap()
    }

    fn load_with(text: &str, temperature: i32) -> Result<ScoringModel, Error> {
        let file = tempfile::NamedTempFile::new().unwrap();
        fs_err::write(file.path(), text).unwrap();
        ScoringModel::load(ParamSet::T04, Some(file.path()), temperature)
    }

    #[test]
    fn names_select_their_set() {
        for set in ParamSet::ALL {
            assert_eq!(set.to_string().parse::<ParamSet>().unwrap(), set);
        }
        assert_eq!(
            "x".parse::<ParamSet>().unwrap_err().to_string(),
            "unknown energy parameter set 'x': \
             expected one of t04, slh04, s95-rna-dna, s95-dna-rna"
        );
    }

    /// 36 stacks, 120 loop closings, 3 × 6 pairs and 6 single energies.
    #[test]
    fn bundled_sets_are_complete() {
        for set in ParamSet::ALL {
            assert_eq!(set.text().matches("dG37 =").count(), 180, "{set}");
        }
    }

    /// ACG over UGC in Turner 2004: 4.1 to start, -2.2 for AC/UG and -2.4 for CG/GC.
    #[test]
    fn a_duplex_costs_its_start_and_its_stacks() {
        use Base::{A, C, G, U};
        let energy = load(ParamSet::T04, 37).ungapped_duplex_energy(&[A, C, G], &[U, G, C]);
        assert_eq!(energy, Energy::from_kcal(-0.5));
    }

    /// As published for 37 °C: the start, AC/UG, GU/CA, and an end on A-U, C-G and G-U.
    #[rstest]
    #[case(ParamSet::T04, [41_000, -22_000, -22_000, 5_000, 0, 5_000])]
    #[case(ParamSet::Slh04, [19_600, -14_400, -14_400, 500, 0, 500])]
    #[case(ParamSet::S95RnaDna, [25_500, -21_000, -11_000, 2_500, 0, 2_500])]
    #[case(ParamSet::S95DnaRna, [25_500, -11_000, -21_000, 2_500, 0, 2_500])]
    fn bundled_published_energies_reach_the_table(
        #[case] set: ParamSet,
        #[case] published: [i32; 6],
    ) {
        let model = load(set, 37);
        let loaded = [
            model.initiation.0,
            model.pair_step[A][C][U][G],
            model.pair_step[G][U][C][A],
            model.terminal_pair[A][U],
            model.terminal_pair[C][G],
            model.terminal_pair[G][U],
        ];
        assert_eq!(loaded, published);
    }

    /// By hand from Turner 2004: the start (4.10, dH 3.60) and AA/UU (-0.90, dH -6.80).
    #[test]
    fn energies_follow_van_t_hoff_temperature_scaling() {
        for (temperature, start, aa_uu) in [(0, 40_404, -16_039), (50, 41_210, -6_527)] {
            let model = load(ParamSet::T04, temperature);
            assert_eq!(model.initiation.0, start);
            assert_eq!(model.pair_step[A][A][U][U], aa_uu);
        }
    }

    /// Turning a duplex by 180° swaps the strands and reverses the columns. RNA/RNA and
    /// DNA/DNA stay the same, and the two hybrid sets turn into each other.
    #[test]
    fn bundled_models_obey_180_degree_strand_symmetry() {
        use ParamSet::{S95DnaRna, S95RnaDna, Slh04, T04};
        for (set, turned) in [(T04, T04), (Slh04, Slh04), (S95RnaDna, S95DnaRna)] {
            for temperature in TEMPERATURES {
                let m = load(set, temperature);
                let expected = ScoringModel {
                    pair_step: from_fn(|a| {
                        from_fn(|b| from_fn(|c| from_fn(|d| m.pair_step[d][c][b][a])))
                    }),
                    terminal_pair: from_fn(|q| from_fn(|t| m.terminal_pair[t][q])),
                    bulge_query_edge: from_fn(|q| from_fn(|t| m.bulge_target_edge[t][q])),
                    bulge_target_edge: from_fn(|q| from_fn(|t| m.bulge_query_edge[t][q])),
                    bulge_query_ext: m.bulge_target_ext,
                    bulge_target_ext: m.bulge_query_ext,
                    initiation: m.initiation,
                };
                assert!(
                    load(turned, temperature) == expected,
                    "{set} at {temperature} °C"
                );
            }
        }
    }

    /// Otherwise the DP could gain energy by stretching a loop or a bulge forever.
    #[test]
    fn loop_and_bulge_extensions_stay_positive_across_temperatures() {
        for set in ParamSet::ALL {
            for temperature in TEMPERATURES {
                let model = load(set, temperature);
                let energies = [
                    model.pair_step[A][A][A][A],
                    model.bulge_query_edge[A][A],
                    model.bulge_target_edge[A][A],
                    model.bulge_query_ext,
                    model.bulge_target_ext,
                ];
                assert!(energies.iter().all(|&e| e > 0), "{set}: {energies:?}");
            }
        }
    }

    /// The symmetry test cannot see query and target trading places.
    #[test]
    fn every_loop_energy_lands_on_its_own_side() {
        let text = "
            internal_loop.closing.'AC/UU'.dG37 = 1
            internal_loop.asymmetry.query.dG37 = 2
            internal_loop.asymmetry.target.dG37 = 3
            bulge.closing.query.'A/U'.dG37 = 4
            bulge.closing.target.'A/U'.dG37 = 5
            bulge.extension.query.dG37 = 6
            bulge.extension.target.dG37 = 7
        ";
        let model = load_with(text, 37).unwrap();
        let (query, target) = (model.bulge_query_edge, model.bulge_target_edge);
        assert_eq!(model.pair_step[A][C][U][U], 10_000);
        assert_eq!([query[A][A], target[A][A]], [20_000, 30_000]);
        assert_eq!([query[A][U], target[A][U]], [40_000, 50_000]);
        assert_eq!(model.bulge_query_ext, 60_000);
        assert_eq!(model.bulge_target_ext, 70_000);
    }

    #[test]
    fn ends_need_a_pair_and_n_costs_as_much_as_the_worst_base() {
        let model = load(ParamSet::T04, 37);
        assert_eq!(model.terminal_pair[A][A], NO_PAIR.0);
        assert_eq!(model.terminal_pair[N][U], NO_PAIR.0);
        let any = [A, C, G, U].map(|q| model.pair_step[q][A][U][U]);
        assert_eq!(Some(model.pair_step[N][A][U][U]), any.into_iter().max());
    }

    /// `T` counts as `U`, and UU/AA keeps its energy because every key has a direction.
    #[test]
    fn a_custom_file_changes_only_its_own_directed_entries() {
        let mut expected = load(ParamSet::T04, 25);
        expected.pair_step[A][A][U][U] = -20_000;
        let custom = load_with("stack.'AA/TT' = { dG37 = -2.0, dH = -2.0 }", 25).unwrap();
        assert_eq!(custom, expected);
    }

    #[rstest]
    #[case("stacks.'AA/UU'.dG37 = 1.0", "unknown field `stacks`")]
    #[case(
        "internal_loop.asymmetry_query.dG37 = 1.0",
        "unknown field `asymmetry_query`"
    )]
    #[case("bulge.extension_query.dG37 = 1.0", "unknown field `extension_query`")]
    #[case("bulge.extension.both.dG37 = 1.0", "unknown field `both`")]
    #[case("initiation = { dG37 = 4.0, dS = 1.0 }", "unknown field `dS`")]
    #[case("initiation = 4.0", "expected an energy such as { dG37")]
    #[case("stack.'AA/UU'.dG37 = 1\nstack.'AA/TT'.dG37 = 1", "duplicate key")]
    #[case("\nstack.'AA/UU'.dG37 = 21.0", "line 2: 21.00 kcal/mol at 37 °C")]
    #[case("stack.'AA/UU'.dG37 = -900.0", "not between -120.00 and 20.00")]
    #[case("stack.'AA/AA'.dG37 = 1.0", "expected two pairs")]
    #[case("internal_loop.closing.'AN/UU'.dG37 = 1.0", "a pair and a mismatch")]
    #[case("terminal_pair.'A/A'.dG37 = 1.0", "expected a pair")]
    fn a_mistake_in_a_custom_file_is_reported(#[case] text: &str, #[case] expected: &str) {
        let error = load_with(text, 37).unwrap_err().to_string();
        assert!(error.contains(expected), "got: {error}");
    }

    #[test]
    fn an_energy_without_enthalpy_holds_only_at_37_degrees() {
        let text = "stack.'AA/UU'.dG37 = -2.0";
        assert!(load_with(text, 37).is_ok());
        let error = load_with(text, 25).unwrap_err().to_string();
        assert!(error.contains("line 1: without 'dH'"), "got: {error}");
    }
}
