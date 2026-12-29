# Guide

## Energy parameters

`search(params=...)` picks the nearest-neighbour energies that score each duplex.

| `params` | Parameters | Query / target |
| --- | --- | --- |
| `t04` | Turner 2004 | RNA / RNA |
| `slh04` | SantaLucia and Hicks 2004 | DNA / DNA |
| `s95-rna-dna` | Sugimoto 1995 | RNA / DNA |
| `s95-dna-rna` | Sugimoto 1995 | DNA / RNA |

Each set holds free energies at 37 °C and enthalpies, from which the energies at any `temperature` between 0 and 50 °C follow.

### Custom energies

`params_file` takes a TOML file.
Its energies replace those of the chosen set, and every entry it omits keeps its bundled energy.
The command line tool prints a bundled set in the same schema with `risearch params t04`, which starts like this:

```toml
initiation = { dG37 = 4.1000, dH = 3.6000 }

[stack]
"AA/UU" = { dG37 = -0.9000, dH = -6.8000 }
"AC/UG" = { dG37 = -2.2000, dH = -11.4000 }
```

Every sequence key is directed — query bases 5' to 3', a slash, and target bases 3' to 5' (`T` and `U` are accepted interchangeably).
For example, `"AC/UG"` is the query 5'-AC-3' on the target 3'-UG-5', which reads `GU` in the target's FASTA file.
`dG37` is the free energy at 37 °C and `dH` the enthalpy, both in kcal/mol; negative is favourable.
You can leave out `dH` if you only search at 37 °C.

| Section / key | Meaning | Example key |
| --- | --- | --- |
| `initiation` | Cost of joining two strands, added once per duplex | — |
| `[stack]` | Nearest-neighbor base-pair stack (36 entries) | `"AC/UG"` |
| `[terminal_pair]` | Helix-end base-pair penalty (6 entries) | `"A/U"` |
| `[internal_loop]` | Every further mismatch in an internal loop | `extension` |
| `[internal_loop.asymmetry]` | Step from a mismatch to extra bases on one strand | `query`, `target` |
| `[internal_loop.closing]` | Closing pair next to an internal-loop mismatch (120 entries) | `"AA/UC"` |
| `[bulge.extension]` | Every further base of a bulge | `query`, `target` |
| `[bulge.closing.query]` | Closing pair next to a query bulge (6 entries) | `"A/U"` |
| `[bulge.closing.target]` | Closing pair next to a target bulge (6 entries) | `"A/U"` |

Every key applies strictly to the query/target orientation it names — there is no hidden strand-swapping.
For symmetric RNA/RNA or DNA/DNA edits, update both orientations (e.g. both `"AC/UG"` and `"GU/CA"`).

## Logging

Log records go to Python's `logging` under the `risearch` logger:

```python
import logging

logging.basicConfig(level=logging.INFO)
```

Silence them with `logging.getLogger("risearch").setLevel(logging.ERROR)`.
Configure logging before the first call, since the level is read once per module on first use.
Release builds log at `INFO` and above.
