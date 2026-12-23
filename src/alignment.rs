//! Duplex alignment columns and the characters they are written with.
//!
//! An alignment is a run of [`AlignColumn`]s in physical duplex order.

use crate::types::{Base, PairType};

/// One alignment column in physical duplex order.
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

#[cfg(test)]
mod tests {
    use super::*;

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
