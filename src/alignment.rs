//! Duplex alignment columns and how each column is classified.
//!
//! Traceback steps resolve into a run of [`AlignColumn`]s in physical duplex
//! order, each carrying its [`PairClass`].

use crate::dp::TraceOp;
use crate::types::{Base, PairType};

/// How one duplex column pairs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairClass {
    /// Watson-Crick pair: A↔U or C↔G.
    Canonical,
    /// G↔U wobble pair.
    Wobble,
    /// Both sides consumed, neither canonical nor wobble.
    Mismatch,
    /// Target-side insertion: the query side is a gap.
    TargetBulge,
    /// Query-side insertion: the target side is a gap.
    QueryBulge,
}

impl PairClass {
    /// Single-character class code used by the detailed output format.
    pub const fn symbol(self) -> char {
        match self {
            Self::Canonical => 'P',
            Self::Wobble => 'W',
            Self::Mismatch => 'U',
            Self::TargetBulge => 'T',
            Self::QueryBulge => 'Q',
        }
    }

    /// Connector drawn between the two strands: `|` for canonical, `:` for
    /// wobble, blank otherwise.
    pub const fn alignment_symbol(self) -> char {
        match self {
            Self::Canonical => '|',
            Self::Wobble => ':',
            _ => ' ',
        }
    }
}

/// One resolved alignment column in physical duplex order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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
    /// How this column pairs.
    #[inline]
    pub const fn class(self) -> PairClass {
        match self {
            Self::Pair(query, target) => match query.pair_type(target) {
                PairType::Canonical => PairClass::Canonical,
                PairType::Wobble => PairClass::Wobble,
                PairType::Mismatch | PairType::Ambiguous => PairClass::Mismatch,
            },
            Self::QueryBulge(_) => PairClass::QueryBulge,
            Self::TargetBulge(_) => PairClass::TargetBulge,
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

/// The canonical fingerprint spelling and traversal order for an alignment.
///
/// Formatting and deduplication both consume this iterator,
/// so the visible fingerprint and its lexicographic order cannot drift apart.
#[inline]
pub fn fingerprint_symbols(columns: &[AlignColumn]) -> impl Iterator<Item = char> + '_ {
    columns.iter().map(|column| column.class().symbol())
}

/// Resolve a duplex from its two flank tracebacks and the spans they sit in.
///
/// Each flank's steps run from its outer end inward, as a traceback emits them.
/// What neither flank consumes is the ungapped seed between them.
pub(crate) fn resolve(
    left: &[TraceOp],
    right: &[TraceOp],
    query: &[Base],
    target: &[Base],
) -> Box<[AlignColumn]> {
    let in_query = |steps: &[TraceOp]| steps.iter().filter(|&&s| s != TraceOp::GapT).count();
    let seed_len = query.len() - in_query(left) - in_query(right);
    let seed = std::iter::repeat_n(&TraceOp::Match, seed_len);
    let (mut q, mut t) = (query.iter().copied(), target.iter().copied());
    left.iter()
        .chain(seed)
        .chain(right.iter().rev())
        .map(|step| match step {
            TraceOp::Match => AlignColumn::Pair(q.next().unwrap(), t.next().unwrap()),
            TraceOp::GapQ => AlignColumn::QueryBulge(q.next().unwrap()),
            TraceOp::GapT => AlignColumn::TargetBulge(t.next().unwrap()),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolve_places_each_flank_outside_the_seed() {
        use TraceOp::{GapQ, GapT, Match};
        // ACA GU -C
        // UG- CA GG
        let query = [Base::A, Base::C, Base::A, Base::G, Base::U, Base::C];
        let target = [Base::U, Base::G, Base::C, Base::A, Base::G, Base::G];
        let (left, right) = ([Match, Match, GapQ], [Match, GapT]);

        assert_eq!(
            *resolve(&left, &right, &query, &target),
            [
                AlignColumn::Pair(Base::A, Base::U),
                AlignColumn::Pair(Base::C, Base::G),
                AlignColumn::QueryBulge(Base::A),
                AlignColumn::Pair(Base::G, Base::C),
                AlignColumn::Pair(Base::U, Base::A),
                AlignColumn::TargetBulge(Base::G),
                AlignColumn::Pair(Base::C, Base::G),
            ]
        );
    }

    #[test]
    fn bulge_columns_expose_only_their_consumed_side() {
        let target_only = AlignColumn::TargetBulge(Base::U);
        assert_eq!(target_only.class(), PairClass::TargetBulge);
        assert_eq!(target_only.query(), None);
        assert_eq!(target_only.target(), Some(Base::U));

        let query_only = AlignColumn::QueryBulge(Base::G);
        assert_eq!(query_only.class(), PairClass::QueryBulge);
        assert_eq!(query_only.query(), Some(Base::G));
        assert_eq!(query_only.target(), None);
    }

    #[test]
    fn every_pair_column_classifies_by_pair_type() {
        const BASES: [Base; 5] = [Base::A, Base::C, Base::G, Base::N, Base::U];
        for q in BASES {
            for t in BASES {
                let expected = match q.pair_type(t) {
                    PairType::Canonical => PairClass::Canonical,
                    PairType::Wobble => PairClass::Wobble,
                    PairType::Mismatch | PairType::Ambiguous => PairClass::Mismatch,
                };
                let col = AlignColumn::Pair(q, t);
                assert_eq!(col.class(), expected, "{q:?}-{t:?}");
                assert_eq!(col.query(), Some(q));
                assert_eq!(col.target(), Some(t));
            }
        }
    }

    #[test]
    fn class_codes_and_connectors_are_literal() {
        let classes = [
            PairClass::Canonical,
            PairClass::Wobble,
            PairClass::Mismatch,
            PairClass::TargetBulge,
            PairClass::QueryBulge,
        ];
        assert_eq!(classes.map(PairClass::symbol), ['P', 'W', 'U', 'T', 'Q']);
        assert_eq!(
            classes.map(PairClass::alignment_symbol),
            ['|', ':', ' ', ' ', ' ']
        );
    }
}
