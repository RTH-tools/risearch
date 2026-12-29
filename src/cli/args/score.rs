use risearch::config::{
    ScoreConfig, MAX_PENALTY_KCAL, MAX_TEMPERATURE_C, MIN_PENALTY_KCAL, MIN_TEMPERATURE_C,
};
use risearch::types::Energy;
use risearch::ParamSet;
use std::path::PathBuf;

fn parse_penalty(s: &str) -> Result<Energy, String> {
    let v: f64 = s.parse().map_err(|e| format!("{e}"))?;
    if !(MIN_PENALTY_KCAL..=MAX_PENALTY_KCAL).contains(&v) {
        return Err(format!(
            "penalty must be between {} and {}, got {v}",
            MIN_PENALTY_KCAL, MAX_PENALTY_KCAL
        ));
    }
    Energy::try_from(v)
}

fn parse_temperature(s: &str) -> Result<i32, String> {
    let v: i32 = s.parse().map_err(|e| format!("{e}"))?;
    if !(MIN_TEMPERATURE_C..=MAX_TEMPERATURE_C).contains(&v) {
        return Err(format!(
            "temperature must be between {} and {}, got {v}",
            MIN_TEMPERATURE_C, MAX_TEMPERATURE_C
        ));
    }
    Ok(v)
}

fn parse_params_file(s: &str) -> Result<PathBuf, String> {
    let path = PathBuf::from(s);
    if !path.is_file() {
        return Err("not an existing file".into());
    }
    Ok(path)
}

/// Arguments for global scoring model
#[derive(clap::Args, Debug, Clone)]
pub(crate) struct ScoreArgs {
    /// Nearest-neighbor energy parameter set
    #[arg(
        short = 'P',
        long = "params",
        value_name = "NAME",
        value_enum,
        default_value_t = ScoreConfig::default().params
    )]
    pub(crate) params: ParamSet,

    /// Read energies from a TOML file and use them in place of those in --params
    ///
    /// Uses the same directed TOML schema that `risearch params t04` prints: each entry gives
    /// `{ dG37 = ..., dH = ... }` in kcal/mol (`dH` may be omitted at 37 °C), and sequence keys
    /// are query 5'→3' over target 3'→5' (e.g. `"AC/UG"`). Entries not listed keep their bundled
    /// energy. See the README for the full schema.
    #[arg(long = "params-file", value_name = "FILE", value_parser = parse_params_file)]
    pub(crate) params_file: Option<PathBuf>,

    #[arg(
        short = 'd',
        long = "penalty",
        value_name = "PENALTY",
        help = format!(
            "Penalty per duplex nucleotide, on both strands and including the seed, added to the reported binding energy (in kcal/mol, {MIN_PENALTY_KCAL}–{MAX_PENALTY_KCAL})"
        ),
        long_help = format!(
            "Penalty per duplex nucleotide, on both strands and including the seed, added to the reported binding energy (in kcal/mol, {MIN_PENALTY_KCAL}–{MAX_PENALTY_KCAL})\n\n\
             A rough stand-in for the cost of unfolding both RNAs before they bind. Leave it at 0 if you add accessibility energies yourself."
        ),
        default_value_t = ScoreConfig::default().penalty,
        value_parser = parse_penalty
    )]
    pub(crate) penalty: Energy,

    #[arg(
        short = 'T',
        long = "temperature",
        value_name = "TEMP",
        help = format!(
            "Temperature for energy calculations (degrees Celsius, {MIN_TEMPERATURE_C}–{MAX_TEMPERATURE_C})"
        ),
        default_value_t = ScoreConfig::default().temperature,
        value_parser = parse_temperature
    )]
    pub(crate) temperature: i32,
}

impl From<ScoreArgs> for ScoreConfig {
    fn from(value: ScoreArgs) -> Self {
        ScoreConfig {
            params: value.params,
            params_file: value.params_file,
            penalty: value.penalty,
            temperature: value.temperature,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::{Cli, Commands};
    use clap::error::ErrorKind;
    use clap::Parser;
    use rstest::rstest;

    #[test]
    fn penalty_parses_inside_the_range_and_is_rejected_outside() {
        assert_eq!(parse_penalty("5").unwrap(), Energy::try_from(5.0).unwrap());
        for bad in ["-1", "51", "abc"] {
            assert!(parse_penalty(bad).is_err(), "{bad}");
        }
    }

    fn config(args: &[&str]) -> Result<ScoreConfig, clap::Error> {
        let base = ["risearch", "search", "-q", "q.fa", "-t", "t.idx"];
        let Commands::Search(search) = Cli::try_parse_from([&base[..], args].concat())?.command
        else {
            unreachable!()
        };
        Ok(search.score.into())
    }

    #[test]
    fn score_args_carry_every_field_into_the_config() {
        let args = "-P slh04 --params-file Cargo.toml -d 7 -T 42";
        let config = config(&args.split(' ').collect::<Vec<_>>()).unwrap();

        assert_eq!(config.params, ParamSet::Slh04);
        assert_eq!(config.params_file, Some("Cargo.toml".into()));
        assert_eq!(config.penalty, Energy::try_from(7.0).unwrap());
        assert_eq!(config.temperature, 42);
    }

    #[test]
    fn omitted_score_args_fall_back_to_the_config_defaults() {
        let config = config(&[]).unwrap();

        // Also stated in bindings/python/risearch/_api.py.
        assert_eq!(config.params, ParamSet::T04);
        assert_eq!(config.params_file, None);
        assert_eq!(config.temperature, 37);
    }

    #[test]
    fn every_set_has_the_same_name_here_and_in_the_library() {
        for set in ParamSet::ALL {
            assert_eq!(config(&["-P", set.name()]).unwrap().params, set);
        }
    }

    #[rstest]
    #[case::missing_file(&["--params-file", "missing.toml"], ErrorKind::ValueValidation)]
    #[case::unknown_set(&["--params", "s95"], ErrorKind::InvalidValue)]
    fn invalid_selections_are_rejected(#[case] args: &[&str], #[case] kind: ErrorKind) {
        assert_eq!(config(args).unwrap_err().kind(), kind);
    }
}
