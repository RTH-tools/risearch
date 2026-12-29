# Energy parameter generator

Writes the bundled TOML parameter files in `src/dsm/tables/`.
Each file holds exact published helix energies (`initiation`, `stack`, `terminal_pair`) and least-squares fitted loop/bulge approximations (`internal_loop`, `bulge`) as free energies at 37 °C (`dG37`) and enthalpies (`dH`) in kcal/mol.
All four files share one directed TOML schema (`5'→3'` query / `3'→5'` target, 180 entries each).
The format is described in the main [README](../../README.md#custom-energies).

## Parameter sets

| File | Parameters | Strand letters (query / target) | Fit symmetry |
| --- | --- | --- | --- |
| `t04.toml` | Turner 2004 (RNA/RNA) | `U` / `U` | 180° rotation |
| `slh04.toml` | SantaLucia & Hicks 2004 (DNA/DNA) | `T` / `T` | 180° rotation |
| `s95_rna_dna.toml` | Sugimoto 1995 (RNA/DNA hybrid) | `U` / `T` | Directed |
| `s95_dna_rna.toml` | Sugimoto 1995 (DNA/RNA mirror of `s95_rna_dna`) | `T` / `U` | Directed |

The papers behind `slh04` and `s95` do not supply every loop/bulge value:

- `slh04` (`dna_santalucia2004.par`, overlaid on ViennaRNA's `DNA_Mathews2004`):
  - Watson-Crick stacks, initiation, terminal A-T, and purely entropic bulge enthalpies (`# bulge_enthalpies = 0`) follow SantaLucia & Hicks 2004. Overriding `DNA_Mathews2004`'s negative multi-base bulge enthalpies (`-14.10 kcal/mol`) keeps fitted `bulge.extension` positive down to 0 °C.
  - Single G-T stacks (`# stack` and `# stack_enthalpies`, plus the `NN` worst-case row/column) follow Allawi & SantaLucia 1997 (*Biochemistry* 36:10581-10594).
  - Tandem G-T stacks, bulge `dG37`, and internal loops come from `DNA_Mathews2004`.
- `s95` (`rna_dna_sugimoto1995.par`):
  - Watson-Crick stacks follow Sugimoto 1995.
  - G-T/U-G wobble stacks, initiation, terminal penalties, bulges (including positive `# bulge_enthalpies`), and loops are averages of the RNA (`t04`) and DNA (`slh04` / `DNA_Mathews2004`) sets.

## How it works

1. **Pin published helix physics** directly from ViennaRNA (`DuplexInit`, `TerminalAU`, and all 36 nearest-neighbor stacks at 37 °C and −273.15 °C) so ungapped helices and seeds match the published parameters exactly.
2. **Generate** 600,000 random query/target pairs.
3. **Fold** each pair at 37 °C with ViennaRNA's `duplexfold`, and evaluate the enthalpy of the same structure at −273.15 °C (where free energy equals enthalpy). Duplexes with an open end are discarded.
4. **Fit** the residual energy (total energy minus pinned initiation, stacks and terminal pairs) to the loop/bulge step counts by least squares:
   - `t04` and `slh04` enforce exact 180° strand symmetry during fitting (69 free parameters: 60 internal-loop closings, 1 internal-loop extension, 1 internal-loop asymmetry, 6 bulge closing pairs, 1 bulge extension).
   - `s95` fits all directed loop/bulge parameters (137 free parameters: 120 internal-loop closings, 1 internal-loop extension, 2 internal-loop asymmetries, 12 bulge closing pairs, 2 bulge extensions), then writes both `s95_rna_dna.toml` and its exact strand-swapped mirror `s95_dna_rna.toml`.
5. **Materialize** all 180 directed entries into valid TOML (verified with `tomllib`).

## Usage

Write all four files to `../../src/dsm/tables/`, or to another directory with `--output`:

```bash
uv run python pipeline.py
```

Evaluate any TOML file end-to-end with exact 3-state Gotoh DP:

```bash
# Tier 2: stratified motifs vs ViennaRNA across 0–50 °C (MAE, worst-case over-stabilization, F1, Spearman)
uv run python eval.py tier2 --params t04

# Tier 1: experimental wet-lab optical melting CSV
uv run python eval.py tier1 --toml-path ../../src/dsm/tables/t04.toml --dataset /path/to/melts.csv
```

## Files

- `pipeline.py` — helix energy extraction, training duplexes, least-squares fit, TOML output
- `eval.py` — Tier 1 (wet-lab CSV) and Tier 2 (ViennaRNA) end-to-end Gotoh DP evaluation harness
- `dna_santalucia2004.par` — SantaLucia & Hicks 2004 DNA helix + bulge enthalpy parameters and Allawi & SantaLucia 1997 single G-T stacks, loaded on top of ViennaRNA's `DNA_Mathews2004`
- `rna_dna_sugimoto1995.par` — Sugimoto 1995 RNA/DNA hybrid parameters with RNA/DNA-averaged wobble stacks and loop/bulge terms for ViennaRNA

## Notes

- The files are reproducible (seed 19328471) with the locked ViennaRNA version, and are checked in; regenerate them when the pipeline or a parameter set changes.
- Every fitted feature must be observed in the training corpus; any missing feature aborts the generator.
