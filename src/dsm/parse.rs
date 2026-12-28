//! Parse a user-provided long-form DSM TSV into an initiation energy and table.

use super::{for_each_cell, DsmTable, DSM_HEADER, GAP, MAX_ENERGY};
use crate::error::{Error, Result};
use crate::types::{Base, Energy, SYMBOL_COUNT};

const UNOBSERVED_KCAL: f64 = 20.0;

/// Parse a `q1 q2 t1 t2 delta_g_kcal_per_mol` TSV into `(initiation, table)`.
///
/// Absent cells and cells with ΔG >= 20 kcal/mol are unobserved. The row
/// `- - - -` holds the initiation energy; a file without it is rejected.
pub(crate) fn parse_tsv(input: &str) -> Result<(Energy, DsmTable)> {
    let input = input.strip_prefix('\u{feff}').unwrap_or(input);
    let mut lines = input.lines().enumerate();
    let (_, header) = lines
        .next()
        .ok_or_else(|| Error::Dsm("empty energy parameter file".into()))?;
    if header.split('\t').ne(DSM_HEADER) {
        return Err(Error::Dsm(format!(
            "bad energy parameter file header '{header}', expected '{}'",
            DSM_HEADER.join("\t")
        )));
    }

    let mut cells = [[[[None::<f64>; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT];
    for (n, line) in lines {
        let row = n + 1;
        let fields: Vec<&str> = line.split('\t').collect();
        let &[q1, q2, t1, t2, dg] = fields.as_slice() else {
            return Err(Error::Dsm(format!(
                "line {row}: expected 5 tab-separated fields, found {}",
                fields.len()
            )));
        };
        let [q1, q2, t1, t2] = [q1, q2, t1, t2].map(|f| symbol(f, row));
        let (q1, q2, t1, t2) = (q1?, q2?, t1?, t2?);
        let dg: f64 = dg
            .parse()
            .map_err(|e| Error::Dsm(format!("line {row}: invalid energy '{dg}': {e}")))?;
        if dg < -MAX_ENERGY.to_kcal() {
            return Err(Error::Dsm(format!(
                "line {row}: energy {dg} is below the minimum of -{MAX_ENERGY} kcal/mol"
            )));
        }
        let cell = &mut cells[q1][q2][t1][t2];
        if cell.is_some() {
            return Err(Error::Dsm(format!(
                "line {row}: duplicate cell {}{}/{}{}",
                fields[0], fields[1], fields[2], fields[3]
            )));
        }
        *cell = Some(dg);
    }

    let gap = GAP as usize;
    let initiation = cells[gap][gap][gap][gap]
        .take()
        .filter(|&dg| dg < UNOBSERVED_KCAL)
        .ok_or_else(|| {
            Error::Dsm("energy parameter file has no initiation row (- - - -)".into())
        })?;

    let mut table = [[[[0i32; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT]; SYMBOL_COUNT];
    for_each_cell(|q1, q2, t1, t2| {
        let val = match cells[q1][q2][t1][t2] {
            Some(v) if v < UNOBSERVED_KCAL => v,
            _ => UNOBSERVED_KCAL,
        };
        table[q1][q2][t1][t2] = Energy::from_kcal(val).0;
    });
    Ok((Energy::from_kcal(initiation), table))
}

fn symbol(field: &str, row: usize) -> Result<usize> {
    let code = match *field.as_bytes() {
        [b'-'] => Some(GAP as usize),
        [letter] => Base::from_ascii(letter).map(Base::as_usize),
        _ => None,
    };
    code.ok_or_else(|| Error::Dsm(format!("line {row}: invalid base '{field}'")))
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "q1\tq2\tt1\tt2\tdelta_g_kcal_per_mol\n";

    #[test]
    fn parses_cells_and_initiation() {
        let tsv = format!(
            "{HEADER}-\t-\t-\t-\t4.1\nA\tC\tU\tG\t-2.1805\nA\t-\tU\t-\t0.5\n-\tA\t-\tU\t0.4\nG\tG\tC\tC\t25.0\n"
        );
        let (init, table) = parse_tsv(&tsv).unwrap();
        assert_eq!(init, Energy(41000));
        assert_eq!(table[1][2][5][3], -21805);
        assert_eq!(table[1][0][5][0], 5000);
        assert_eq!(table[0][1][0][5], 4000);
        assert_eq!(table[3][3][2][2], 200000);
        assert_eq!(table[0][0][0][0], 200000);
        assert_eq!(parse_tsv(&format!("\u{feff}{tsv}")).unwrap(), (init, table));
    }

    #[test]
    fn rejects_malformed_input() {
        let bad = [
            "",
            "q1\tq2\tt1\tt2\tdG\nA\tC\tU\tG\t-1.0\n",
            &format!("{HEADER}A\tC\tU\tG\t-1.0\n"),
            &format!("{HEADER}A\tC\tU\t-1.0\n"),
            &format!("{HEADER}A\tC\tU\tX\t-1.0\n"),
            &format!("{HEADER}AC\tC\tU\tG\t-1.0\n"),
            &format!("{HEADER}A\tC\tU\tG\tabc\n"),
            &format!("{HEADER}A\tC\tU\tG\t-1.0\nA\tC\tU\tG\t-2.0\n"),
            &format!("{HEADER}-\t-\t-\t-\t4.1\nA\tC\tU\tG\t-2180.5\n"),
            &format!("{HEADER}-\t-\t-\t-\t4.1\nA\tC\tU\tG\t-1e9\n"),
        ];
        for tsv in bad {
            assert!(matches!(parse_tsv(tsv), Err(Error::Dsm(_))), "{tsv:?}");
        }
    }
}
