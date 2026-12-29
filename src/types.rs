//! Core domain types used across the codebase

/// RNA bases have codes `1..=5`. Zero is never a base.
#[repr(u8)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Base {
    /// Adenine.
    A = 1,
    /// Cytosine.
    C = 2,
    /// Guanine.
    G = 3,
    /// Ambiguous or unknown base.
    N = 4,
    /// Uracil. `T` parses to this variant as well.
    U = 5,
}

impl Base {
    /// Decode one ASCII nucleotide, folding case and treating T as U.
    #[inline]
    pub(crate) const fn from_ascii(b: u8) -> Option<Self> {
        match b.to_ascii_uppercase() {
            b'A' => Some(Self::A),
            b'C' => Some(Self::C),
            b'G' => Some(Self::G),
            b'U' | b'T' => Some(Self::U),
            b'N' => Some(Self::N),
            _ => None,
        }
    }

    /// Convert to array index (`1..=5`).
    #[inline]
    pub const fn as_usize(self) -> usize {
        self as usize
    }

    /// Decode a nucleotide code.
    ///
    /// # Panics
    ///
    /// Panics for any code outside `1..=5`, including zero.
    #[inline]
    pub fn from_u8(v: u8) -> Self {
        match v {
            1 => Base::A,
            2 => Base::C,
            3 => Base::G,
            4 => Base::N,
            5 => Base::U,
            _ => panic!("invalid base code {v}"),
        }
    }

    /// Convert to code byte (`1..=5`).
    #[inline]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }

    /// Convert `Base` to lowercase ASCII byte (`a`, `c`, `g`, `n`, `u`).
    #[inline]
    pub const fn to_ascii(self) -> u8 {
        match self {
            Base::A => b'a',
            Base::C => b'c',
            Base::G => b'g',
            Base::N => b'n',
            Base::U => b'u',
        }
    }

    /// Watson-Crick complement (A <-> U/T, G <-> C).
    #[inline(always)]
    pub const fn complement(self) -> Self {
        match self {
            Base::A => Base::U,
            Base::G => Base::C,
            Base::C => Base::G,
            Base::U => Base::A,
            Base::N => Base::N,
        }
    }

    /// Concrete (non-`N`) nucleotides in code order.
    pub(crate) const CONCRETE: [Self; 4] = [Self::A, Self::C, Self::G, Self::U];

    /// Classify pairing between two bases.
    ///
    /// Watson-Crick: A↔U, C↔G. Wobble: G↔U. Any pair with `N` is ambiguous;
    /// all other concrete pairs are mismatches.
    #[inline(always)]
    pub(crate) const fn pair_type(self, other: Base) -> PairType {
        match (self, other) {
            (Base::N, _) | (_, Base::N) => PairType::Ambiguous,
            (Base::A, Base::U) | (Base::U, Base::A) | (Base::C, Base::G) | (Base::G, Base::C) => {
                PairType::Canonical
            }
            (Base::G, Base::U) | (Base::U, Base::G) => PairType::Wobble,
            _ => PairType::Mismatch,
        }
    }
}

/// Chemistry of a base pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PairType {
    /// Watson-Crick: A↔U, C↔G.
    Canonical,
    /// G↔U wobble.
    Wobble,
    /// Two known bases that do not pair.
    Mismatch,
    /// At least one base is `Base::N`.
    Ambiguous,
}

impl PairType {
    /// Whether this pair type counts as a match under the given wobble mode.
    #[inline(always)]
    pub(crate) const fn is_match(self, wobble: bool) -> bool {
        match self {
            PairType::Canonical => true,
            PairType::Wobble => wobble,
            PairType::Mismatch | PairType::Ambiguous => false,
        }
    }
}

/// One alignment column. An alignment is a run of them in physical duplex order.
///
/// The order is arbitrary but fixed; deduplication settles exact ties with it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum AlignColumn {
    /// Both strands consumed a base.
    Pair(Base, Base),
    /// Query consumed a base opposite a gap on the target.
    QueryBulge(Base),
    /// Target consumed a base opposite a gap on the query.
    TargetBulge(Base),
}

const _: () = assert!(size_of::<AlignColumn>() == 2);

impl AlignColumn {
    /// Letter in the pairing string: `P` for a Watson-Crick pair, `W` for a G-U
    /// wobble, `U` for any other pair, `Q` for an extra query base and `T` for an
    /// extra target base.
    #[inline]
    pub const fn code(self) -> char {
        match self {
            Self::Pair(query, target) => match query.pair_type(target) {
                PairType::Canonical => 'P',
                PairType::Wobble => 'W',
                PairType::Mismatch | PairType::Ambiguous => 'U',
            },
            Self::QueryBulge(_) => 'Q',
            Self::TargetBulge(_) => 'T',
        }
    }

    /// Connector drawn between the two strands: `|` for a Watson-Crick pair, `:`
    /// for a G-U wobble, blank otherwise.
    #[inline]
    pub const fn connector(self) -> char {
        match self {
            Self::Pair(query, target) => match query.pair_type(target) {
                PairType::Canonical => '|',
                PairType::Wobble => ':',
                PairType::Mismatch | PairType::Ambiguous => ' ',
            },
            Self::QueryBulge(_) | Self::TargetBulge(_) => ' ',
        }
    }

    /// Query-side base, or `None` on a target bulge.
    #[inline]
    pub const fn query(self) -> Option<Base> {
        match self {
            Self::Pair(query, _) | Self::QueryBulge(query) => Some(query),
            Self::TargetBulge(_) => None,
        }
    }

    /// Target-side base, or `None` on a query bulge.
    #[inline]
    pub const fn target(self) -> Option<Base> {
        match self {
            Self::Pair(_, target) | Self::TargetBulge(target) => Some(target),
            Self::QueryBulge(_) => None,
        }
    }
}

/// Size of a table indexed by base code. Slot zero is not a base.
pub(crate) const SYMBOL_COUNT: usize = Base::U.as_usize() + 1;

/// Strand direction for search

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Strand {
    /// Reported as `+`.
    Forward,
    /// Reported as `-`.
    Reverse,
}

impl std::fmt::Display for Strand {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", char::from(*self))
    }
}

impl From<Strand> for char {
    fn from(s: Strand) -> char {
        match s {
            Strand::Forward => '+',
            Strand::Reverse => '-',
        }
    }
}

/// Free energy, negative is favourable. Stored as an integer (scaling kcal/mol by 10,000).
/// All conversions from floating-point values expect inputs in kcal/mol.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Default)]
pub struct Energy(pub(crate) i32);
impl Energy {
    pub(crate) const SCALE: f64 = 10000.0;

    /// Most-negative threshold. `energy <= Energy::MIN` is ~never true, so used
    /// as a filter bound it records nothing — the integer-domain stand-in for
    /// a `-inf` threshold (which `from_kcal` rightly rejects as non-finite).
    pub const MIN: Energy = Energy(i32::MIN);

    /// Create Energy from a value in kcal/mol. Panics if the value is non-finite or overflows.
    /// Use this for trusted internal constants and tests.
    pub fn from_kcal(kcal: f64) -> Self {
        Self::try_from(kcal).expect("invalid energy value")
    }

    /// Convert the internal integer representation back to kcal/mol.
    pub fn to_kcal(self) -> f64 {
        f64::from(self.0) / Self::SCALE
    }
}

impl TryFrom<f64> for Energy {
    type Error = String;

    /// Create Energy from a value in kcal/mol.
    /// Returns an error if the value is non-finite or would overflow the internal representation.
    fn try_from(kcal: f64) -> Result<Self, Self::Error> {
        if !kcal.is_finite() {
            return Err(format!("non-finite energy: {kcal}"));
        }
        let score = kcal * Self::SCALE;
        if score < f64::from(i32::MIN) || score > f64::from(i32::MAX) {
            return Err(format!("energy overflow: {kcal} kcal/mol"));
        }
        Ok(Energy(score.round() as i32))
    }
}

impl std::str::FromStr for Energy {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let kcal = s.parse::<f64>().map_err(|e| e.to_string())?;
        Self::try_from(kcal)
    }
}

impl std::ops::Add for Energy {
    type Output = Self;

    #[track_caller]
    fn add(self, rhs: Self) -> Self::Output {
        Self(
            self.0
                .checked_add(rhs.0)
                .expect("Energy addition overflowed i32"),
        )
    }
}

impl std::ops::Mul<usize> for Energy {
    type Output = Self;

    #[track_caller]
    fn mul(self, rhs: usize) -> Self::Output {
        let rhs_i32 = i32::try_from(rhs).expect("Energy multiplier overflows i32");
        Self(
            self.0
                .checked_mul(rhs_i32)
                .expect("Energy multiplication overflowed i32"),
        )
    }
}

/// kcal/mol with two decimals; exact halves go to the even digit.
impl std::fmt::Display for Energy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let hundredths = (self.to_kcal() * 100.0).round_ties_even() as i64;
        let sign = if hundredths < 0 { "-" } else { "" };
        let hundredths = hundredths.unsigned_abs();
        write!(f, "{sign}{}.{:02}", hundredths / 100, hundredths % 100)
    }
}

#[cfg(test)]
mod tests {
    use super::{AlignColumn, Base, Energy, PairType, Strand};

    const BASES: [Base; 5] = [Base::A, Base::C, Base::G, Base::N, Base::U];
    const CANONICAL: [(Base, Base); 4] = [
        (Base::A, Base::U),
        (Base::U, Base::A),
        (Base::C, Base::G),
        (Base::G, Base::C),
    ];
    const WOBBLE: [(Base, Base); 2] = [(Base::G, Base::U), (Base::U, Base::G)];

    #[test]
    fn base_discriminants_are_canonical_codes() {
        assert_eq!(Base::A.as_u8(), 1);
        assert_eq!(Base::C.as_u8(), 2);
        assert_eq!(Base::G.as_u8(), 3);
        assert_eq!(Base::N.as_u8(), 4);
        assert_eq!(Base::U.as_u8(), 5);
        assert_eq!(size_of::<Option<Base>>(), 1);
    }

    #[test]
    fn from_u8_round_trips_every_base() {
        for base in BASES {
            assert_eq!(Base::from_u8(base.as_u8()), base);
        }
    }

    #[test]
    #[should_panic(expected = "invalid base code 6")]
    fn from_u8_rejects_codes_beyond_the_alphabet() {
        Base::from_u8(6);
    }

    #[test]
    fn lower_bytes_are_the_output_alphabet() {
        assert_eq!(BASES.map(Base::to_ascii), *b"acgnu");
    }

    #[test]
    fn letters_parse_case_insensitively_with_t_as_u() {
        for (letter, base) in [
            (b'A', Base::A),
            (b'C', Base::C),
            (b'G', Base::G),
            (b'U', Base::U),
            (b'T', Base::U),
            (b'N', Base::N),
        ] {
            assert_eq!(Base::from_ascii(letter), Some(base));
            assert_eq!(Base::from_ascii(letter.to_ascii_lowercase()), Some(base));
        }
        assert_eq!(Base::from_ascii(b'-'), None);
        assert_eq!(Base::from_ascii(b'x'), None);
    }

    #[test]
    fn complement_swaps_watson_crick_partners_and_fixes_the_rest() {
        assert_eq!(
            BASES.map(Base::complement),
            [Base::U, Base::G, Base::C, Base::N, Base::A]
        );
    }

    #[test]
    fn every_pair_classifies_by_the_literal_pairing_table() {
        for q in BASES {
            for t in BASES {
                let expected = if q == Base::N || t == Base::N {
                    PairType::Ambiguous
                } else if CANONICAL.contains(&(q, t)) {
                    PairType::Canonical
                } else if WOBBLE.contains(&(q, t)) {
                    PairType::Wobble
                } else {
                    PairType::Mismatch
                };
                assert_eq!(q.pair_type(t), expected, "{q:?}-{t:?}");
            }
        }
    }

    #[test]
    fn wobble_counts_as_a_match_only_when_enabled() {
        assert!(PairType::Canonical.is_match(false));
        assert!(PairType::Canonical.is_match(true));
        assert!(!PairType::Wobble.is_match(false));
        assert!(PairType::Wobble.is_match(true));
        assert!(!PairType::Mismatch.is_match(false));
        assert!(!PairType::Mismatch.is_match(true));
        assert!(!PairType::Ambiguous.is_match(false));
        assert!(!PairType::Ambiguous.is_match(true));
    }

    #[test]
    fn strand_displays_its_symbol_and_orders_forward_first() {
        assert_eq!(Strand::Forward.to_string(), "+");
        assert_eq!(Strand::Reverse.to_string(), "-");
        assert!(Strand::Forward < Strand::Reverse);
    }

    #[test]
    fn energy_accepts_the_exact_i32_bounds_and_rejects_beyond() {
        assert!(Energy::try_from(f64::from(i32::MIN) / Energy::SCALE).is_ok());
        assert!(Energy::try_from(f64::from(i32::MAX) / Energy::SCALE).is_ok());
        assert!(Energy::try_from(-1e6).is_err());
        assert!(Energy::try_from(1e6).is_err());
    }

    #[test]
    fn energy_scales_kcal_by_ten_thousand_and_rounds_away_from_zero() {
        assert_eq!(Energy::try_from(-1.2345), Ok(Energy(-12345)));
        assert_eq!(Energy::try_from(0.00006), Ok(Energy(1)));
        assert_eq!(Energy::try_from(-0.00006), Ok(Energy(-1)));
        assert_eq!(Energy::try_from(0.00004), Ok(Energy(0)));
        assert_eq!(Energy::from_kcal(-1.2345).to_kcal(), -1.2345);
        assert_eq!(Energy(-12345).to_kcal(), -1.2345);
    }

    #[test]
    fn energy_rejects_non_finite_input() {
        assert_eq!(
            Energy::try_from(f64::NAN),
            Err("non-finite energy: NaN".to_string())
        );
        assert_eq!(
            Energy::try_from(f64::INFINITY),
            Err("non-finite energy: inf".to_string())
        );
        assert_eq!(
            "inf".parse::<Energy>(),
            Err("non-finite energy: inf".to_string())
        );
    }

    #[test]
    fn energy_parses_kcal_text() {
        assert_eq!("-1.5".parse::<Energy>(), Ok(Energy(-15000)));
        assert_eq!(
            "abc".parse::<Energy>(),
            Err("invalid float literal".to_string())
        );
    }

    #[test]
    fn energy_arithmetic_is_checked_integer_arithmetic() {
        assert_eq!(Energy(3) + Energy(4), Energy(7));
        assert_eq!(Energy(-3) * 4, Energy(-12));
        assert!(Energy(-1) < Energy(0));
        assert!(Energy::MIN < Energy(i32::MIN + 1));
        for overflow in [
            (|| Energy(i32::MAX) + Energy(1)) as fn() -> Energy,
            || Energy(i32::MAX) * 2,
            || Energy(1) * usize::MAX,
        ] {
            assert!(std::panic::catch_unwind(overflow).is_err());
        }
    }

    #[test]
    fn energy_displays_two_decimals_of_kcal() {
        assert_eq!(Energy(-12300).to_string(), "-1.23");
        assert_eq!(Energy(123456).to_string(), "12.35");
        assert_eq!(Energy(0).to_string(), "0.00");
        assert_eq!(Energy(-50).to_string(), "0.00");
        assert_eq!(Energy(-299550).to_string(), "-29.96");
        assert_eq!(Energy(-299450).to_string(), "-29.94");
    }

    #[test]
    fn a_column_gives_its_bases_letter_and_connector() {
        use AlignColumn::{Pair, QueryBulge, TargetBulge};
        use Base::{A, C, G, N, U};
        for (column, bases, code, connector) in [
            (Pair(A, U), (Some(A), Some(U)), 'P', '|'),
            (Pair(G, C), (Some(G), Some(C)), 'P', '|'),
            (Pair(G, U), (Some(G), Some(U)), 'W', ':'),
            (Pair(U, G), (Some(U), Some(G)), 'W', ':'),
            (Pair(A, G), (Some(A), Some(G)), 'U', ' '),
            (Pair(N, U), (Some(N), Some(U)), 'U', ' '),
            (QueryBulge(G), (Some(G), None), 'Q', ' '),
            (TargetBulge(U), (None, Some(U)), 'T', ' '),
        ] {
            assert_eq!((column.query(), column.target()), bases, "{column:?}");
            assert_eq!(column.code(), code, "{column:?}");
            assert_eq!(column.connector(), connector, "{column:?}");
        }
    }
}
