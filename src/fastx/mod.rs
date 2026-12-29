//! FASTA/FASTQ reading and normalization into [`Base`] sequences.

use needletail::parse_fastx_reader;
use std::collections::HashSet;
use std::io::Read;
use std::path::Path;

use crate::error::{Error, Result};
use crate::types::Base;

/// Normalizes raw sequence text: case is folded, `T` reads as `U`, `-` and `.`
/// are dropped, any other letter becomes `N`, and any other byte is an error.
pub fn parse_sequence(raw: &[u8]) -> std::result::Result<Vec<Base>, String> {
    let mut sequence = Vec::with_capacity(raw.len());
    for &b in raw {
        let base = match Base::from_ascii(b) {
            Some(base) => base,
            None if matches!(b, b'-' | b'.') => continue,
            None if b.is_ascii_alphabetic() => Base::N,
            None => return Err(format!("byte=0x{b:02X} ('{}')", b as char)),
        };
        sequence.push(base);
    }
    Ok(sequence)
}

/// Read a FASTA/FASTQ file into normalized sequences.
///
/// Record ids must be non-empty and unique. Records that normalize to nothing
/// are dropped; an input where every record does is an error.
pub fn read_sequences(filename: impl AsRef<Path>) -> Result<Vec<(String, Vec<Base>)>> {
    let filename = filename.as_ref();

    if fs_err::metadata(filename)?.is_dir() {
        return Err(Error::Input(format!(
            "Input path is not a file: {}",
            filename.display()
        )));
    }

    let file = fs_err::File::open(filename)?;
    read_sequences_from(file, &filename.display().to_string())
}

/// [`read_sequences`] over an already open `reader`, such as stdin; `source`
/// names it in errors.
pub fn read_sequences_from(
    reader: impl Read + Send,
    source: &str,
) -> Result<Vec<(String, Vec<Base>)>> {
    let mut reader = parse_fastx_reader(reader)
        .map_err(|err| Error::Input(format!("Failed to read FASTA/FASTQ from {source}: {err}")))?;

    let mut sequences = Vec::new();
    let mut seen = HashSet::new();

    while let Some(record) = reader.next() {
        let rec = record.map_err(|err| {
            Error::Input(format!(
                "Failed to parse FASTA/FASTQ record from {source}: {err}"
            ))
        })?;

        let id = String::from_utf8_lossy(rec.id()).into_owned();
        if id.trim().is_empty() {
            return Err(Error::Input(format!(
                "Encountered empty FASTA record id in {source}"
            )));
        }
        if !seen.insert(id.clone()) {
            return Err(Error::Input(format!(
                "Duplicate FASTA record id '{id}' in {source}"
            )));
        }

        if let Some(sequence) = normalize_record(&id, &rec.seq())? {
            sequences.push((id, sequence));
        }
    }

    if sequences.is_empty() {
        return Err(Error::Input(format!(
            "All sequences were empty after normalization in {source}"
        )));
    }

    Ok(sequences)
}

/// Normalizes a raw sequence.
/// Returns `Ok(None)` if the sequence is entirely empty after normalization.
fn normalize_record(id: &str, raw_seq: &[u8]) -> Result<Option<Vec<Base>>> {
    let sequence = parse_sequence(raw_seq)
        .map_err(|err| Error::Input(format!("Invalid character in sequence '{id}': {err}")))?;

    if sequence.is_empty() {
        log::warn!("Skipping empty sequence after normalization: '{id}'");
        return Ok(None);
    }

    Ok(Some(sequence))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    #[test]
    fn normalize_folds_case_and_maps_t_to_u() {
        let seq = parse_sequence(b"aCgUtN").unwrap();
        assert_eq!(seq, [Base::A, Base::C, Base::G, Base::U, Base::U, Base::N]);
    }

    #[rstest]
    #[case::gaps_between_bases(b"AC-.GU", &[Base::A, Base::C, Base::G, Base::U])]
    #[case::only_gaps(b"-.", &[])]
    fn normalize_strips_gaps(#[case] raw: &[u8], #[case] expected: &[Base]) {
        assert_eq!(parse_sequence(raw).unwrap(), expected);
    }

    // Alphabetic ambiguity is deliberately accepted;
    // punctuation/non-ASCII bytes are rejected by a separate contract.
    #[rstest]
    #[case::single_code(b"ACRGU", &[Base::A, Base::C, Base::N, Base::G, Base::U])]
    #[case::every_code(b"RYSWKMBDHVXZJryswkmbdhvxzj", &[Base::N; 26])]
    fn normalize_converts_ambiguous_to_n(#[case] raw: &[u8], #[case] expected: &[Base]) {
        assert_eq!(parse_sequence(raw).unwrap(), expected);
    }

    #[rstest]
    #[case::punctuation(b'?')]
    #[case::digit(b'1')]
    #[case::nul(0)]
    #[case::high_byte(0xff)]
    fn rejects_non_base_bytes(#[case] byte: u8) {
        let message = parse_sequence(&[byte]).unwrap_err();
        assert!(message.contains(&format!("0x{byte:02X}")));
    }

    #[test]
    fn invalid_byte_error_names_the_record() {
        let message = normalize_record("bad-record", b"AC?")
            .unwrap_err()
            .to_string();
        assert!(message.contains("bad-record"));
        assert!(message.contains("0x3F"));
    }
}
