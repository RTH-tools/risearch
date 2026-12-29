#!/usr/bin/env python3
"""Fit loop/bulge energies to ViennaRNA and write the bundled TOML parameter files."""

from __future__ import annotations

import random
import tomllib
from collections import Counter
from collections.abc import Iterator
from enum import Enum, StrEnum, auto
from functools import partial
from itertools import batched
from multiprocessing import Pool
from pathlib import Path
from typing import Annotated, NamedTuple

import numpy as np
import RNA
import typer
from numpy.typing import NDArray

HERE = Path(__file__).parent
TABLES = HERE.parents[1] / "src" / "dsm" / "tables"
ABSOLUTE_ZERO = -273.15

BASES = ("A", "C", "G", "U")
PAIRS = (("A", "U"), ("C", "G"), ("G", "C"), ("G", "U"), ("U", "A"), ("U", "G"))
PAIR_SET = frozenset(PAIRS)
WATSON_CRICK = {"A": "U", "C": "G", "G": "C", "U": "A"}
WOBBLE = {"A": "U", "C": "G", "G": "CU", "U": "AG"}


class Section(StrEnum):
    """TOML sections in output order."""

    STACK = "stack"
    TERMINAL_PAIR = "terminal_pair"
    INTERNAL_LOOP = "internal_loop"
    INTERNAL_LOOP_ASYMMETRY = "internal_loop.asymmetry"
    INTERNAL_LOOP_CLOSING = "internal_loop.closing"
    BULGE_EXTENSION = "bulge.extension"
    BULGE_CLOSING_QUERY = "bulge.closing.query"
    BULGE_CLOSING_TARGET = "bulge.closing.target"


type Slot = tuple[Section, str]  # (section, key) using RNA alphabet (A, C, G, U)
type Array = NDArray[np.float64]


class Energy(NamedTuple):
    """Free energy at 37 °C and enthalpy, in kcal/mol."""

    dg37: float
    dh: float


class ParameterTable(NamedTuple):
    """Top-level initiation energy plus directed TOML section entries."""

    initiation: Energy
    entries: dict[Slot, Energy]


class ParamSet(StrEnum):
    """A bundled parameter set to fit."""

    T04 = auto()
    SLH04 = auto()
    S95 = auto()

    @property
    def description(self) -> str:
        match self:
            case ParamSet.T04:
                return "Turner 2004, RNA/RNA"
            case ParamSet.SLH04:
                return "SantaLucia & Hicks 2004, DNA/DNA"
            case ParamSet.S95:
                return "Sugimoto 1995, RNA query / DNA target"

    @property
    def is_symmetric(self) -> bool:
        """Whether 180-degree strand rotation is a physical symmetry during fitting."""
        return self is not ParamSet.S95

    @property
    def strand_t_letter(self) -> tuple[str, str]:
        """Letter used for uracil/thymine on (query, target) strands."""
        match self:
            case ParamSet.T04:
                return ("U", "U")
            case ParamSet.SLH04:
                return ("T", "T")
            case ParamSet.S95:
                return ("U", "T")

    def load_viennarna(self) -> None:
        """Make ViennaRNA use this set. Takes effect once per process."""
        match self:
            case ParamSet.T04:
                RNA.params_load_RNA_Turner2004()
            case ParamSet.SLH04:
                RNA.params_load_DNA_Mathews2004()
                RNA.params_load_from_string(
                    (HERE / "dna_santalucia2004.par").read_text()
                )
            case ParamSet.S95:
                RNA.params_load_from_string(
                    (HERE / "rna_dna_sugimoto1995.par").read_text()
                )
                RNA.update_fold_params()


class ColumnKind(Enum):
    PAIR = auto()
    MISMATCH = auto()
    QUERY_BULGE = auto()
    TARGET_BULGE = auto()
    OUTSIDE = auto()


def column_kind(q: str, t: str) -> ColumnKind:
    if q == "-" and t == "-":
        return ColumnKind.OUTSIDE
    if (q, t) in PAIR_SET:
        return ColumnKind.PAIR
    if t == "-":
        return ColumnKind.QUERY_BULGE
    if q == "-":
        return ColumnKind.TARGET_BULGE
    return ColumnKind.MISMATCH


def transition_slot(q1: str, q2: str, t1: str, t2: str) -> Slot | None:
    """Map one raw alignment transition to its directed TOML `(section, key)` slot."""
    match column_kind(q1, t1), column_kind(q2, t2):
        case ColumnKind.PAIR, ColumnKind.PAIR:
            return (Section.STACK, f"{q1}{q2}/{t1}{t2}")
        case ColumnKind.PAIR, ColumnKind.OUTSIDE:
            return (Section.TERMINAL_PAIR, f"{q1}/{t1}")
        case ColumnKind.OUTSIDE, ColumnKind.PAIR:
            return (Section.TERMINAL_PAIR, f"{q2}/{t2}")
        case (ColumnKind.PAIR, ColumnKind.MISMATCH) | (
            ColumnKind.MISMATCH,
            ColumnKind.PAIR,
        ):
            return (Section.INTERNAL_LOOP_CLOSING, f"{q1}{q2}/{t1}{t2}")
        case ColumnKind.MISMATCH, ColumnKind.MISMATCH:
            return (Section.INTERNAL_LOOP, "extension")
        case (ColumnKind.MISMATCH, ColumnKind.QUERY_BULGE) | (
            ColumnKind.QUERY_BULGE,
            ColumnKind.MISMATCH,
        ):
            return (Section.INTERNAL_LOOP_ASYMMETRY, "query")
        case (ColumnKind.MISMATCH, ColumnKind.TARGET_BULGE) | (
            ColumnKind.TARGET_BULGE,
            ColumnKind.MISMATCH,
        ):
            return (Section.INTERNAL_LOOP_ASYMMETRY, "target")
        case ColumnKind.PAIR, ColumnKind.QUERY_BULGE:
            return (Section.BULGE_CLOSING_QUERY, f"{q1}/{t1}")
        case ColumnKind.QUERY_BULGE, ColumnKind.PAIR:
            return (Section.BULGE_CLOSING_QUERY, f"{q2}/{t2}")
        case ColumnKind.PAIR, ColumnKind.TARGET_BULGE:
            return (Section.BULGE_CLOSING_TARGET, f"{q1}/{t1}")
        case ColumnKind.TARGET_BULGE, ColumnKind.PAIR:
            return (Section.BULGE_CLOSING_TARGET, f"{q2}/{t2}")
        case ColumnKind.QUERY_BULGE, ColumnKind.QUERY_BULGE:
            return (Section.BULGE_EXTENSION, "query")
        case ColumnKind.TARGET_BULGE, ColumnKind.TARGET_BULGE:
            return (Section.BULGE_EXTENSION, "target")
        case _:
            return None


def swap_strands(slot: Slot) -> Slot:
    """The same physical parameter read with query and target strands exchanged."""
    section, key = slot
    match section:
        case Section.BULGE_CLOSING_QUERY:
            section = Section.BULGE_CLOSING_TARGET
        case Section.BULGE_CLOSING_TARGET:
            section = Section.BULGE_CLOSING_QUERY
        case _:
            pass

    if "/" in key:
        q, t = key.split("/")
        key = f"{t[::-1]}/{q[::-1]}"
    elif key == "query":
        key = "target"
    elif key == "target":
        key = "query"
    return section, key


def canonical_slot(slot: Slot, *, is_symmetric: bool) -> Slot:
    return min(slot, swap_strands(slot)) if is_symmetric else slot


# All 137 directed loop/bulge slots derived straight from `transition_slot`.
FITTED_SLOTS: tuple[Slot, ...] = tuple(
    sorted(
        {
            slot
            for q1 in ("-", *BASES)
            for q2 in ("-", *BASES)
            for t1 in ("-", *BASES)
            for t2 in ("-", *BASES)
            if (slot := transition_slot(q1, q2, t1, t2)) is not None
            and slot[0] not in (Section.STACK, Section.TERMINAL_PAIR)
        }
    )
)


def _read_viennarna_scalar(name: str) -> Energy:
    dg37 = round(float(getattr(RNA.param(RNA.md(temperature=37.0)), name)) / 100, 4)
    dh = round(
        float(getattr(RNA.param(RNA.md(temperature=ABSOLUTE_ZERO)), name)) / 100, 4
    )
    return Energy(dg37, dh)


def read_helix_energies() -> ParameterTable:
    """Read exact published initiation, terminal pairs, and 36 stacks from ViennaRNA."""
    init = _read_viennarna_scalar("DuplexInit")
    term_au = _read_viennarna_scalar("TerminalAU")

    pinned: dict[Slot, Energy] = {}
    for q, t in PAIRS:
        pinned[Section.TERMINAL_PAIR, f"{q}/{t}"] = (
            Energy(0.0, 0.0) if (q, t) in {("C", "G"), ("G", "C")} else term_au
        )

    for q1, t1 in PAIRS:
        for q2, t2 in PAIRS:
            seq = f"{q1}{q2}&{t2}{t1}"
            e37, e0 = (
                float(
                    RNA.fold_compound(
                        seq, RNA.md(temperature=temp), RNA.OPTION_EVAL_ONLY
                    ).eval_structure("(())")
                )
                for temp in (37.0, ABSOLUTE_ZERO)
            )
            end1 = pinned[Section.TERMINAL_PAIR, f"{q1}/{t1}"]
            end2 = pinned[Section.TERMINAL_PAIR, f"{q2}/{t2}"]
            pinned[Section.STACK, f"{q1}{q2}/{t1}{t2}"] = Energy(
                round(e37 - init.dg37 - end1.dg37 - end2.dg37, 4),
                round(e0 - init.dh - end1.dh - end2.dh, 4),
            )
    return ParameterTable(init, pinned)


def training_strands() -> Iterator[tuple[str, str]]:
    """Random strands that pair at both flanks and pair, wobble, or loop between."""

    def strand(lo: int, hi: int) -> str:
        return "".join(random.choices(BASES, k=random.randint(lo, hi)))

    def complementary_strand(s: str, partners: dict[str, str] = WATSON_CRICK) -> str:
        return "".join(random.choice(partners[b]) for b in reversed(s))

    random.seed(19328471)
    for samples, partners, size in (
        (100_000, WATSON_CRICK, (4, 4)),
        (100_000, WOBBLE, (4, 4)),
        (50_000, None, (4, 4)),
        (50_000, None, (0, 4)),
    ):
        ends = partners if partners is not None else WATSON_CRICK
        for _ in range(samples):
            left, right, middle = strand(10, 20), strand(10, 20), strand(*size)
            across = (
                complementary_strand(middle, partners)
                if partners is not None
                else strand(*size)
            )
            query = left + middle + right
            target = (
                complementary_strand(right[-4:], ends)
                + complementary_strand(right[:-4])
                + across
                + complementary_strand(left[4:])
                + complementary_strand(left[:4], ends)
            )
            yield query, target
            yield target, query


def fold_and_count_slots(
    query: str, target: str
) -> tuple[Energy, Counter[Slot]] | None:
    """Fold at 37 °C with ViennaRNA and count directed alignment slots.

    Returns None unless both ends are paired.
    """
    duplex = RNA.duplexfold(query, target)
    top, _, bottom = duplex.structure.partition("&")
    if duplex.energy >= 0 or (len(top), len(bottom)) != (len(query), len(target)):
        return None
    if "." in (top[0], top[-1], bottom[0], bottom[-1]):
        return None
    cold = RNA.fold_compound(
        f"{query}&{target}", RNA.md(temperature=ABSOLUTE_ZERO), RNA.OPTION_EVAL_ONLY
    )
    energy = Energy(float(duplex.energy), float(cold.eval_structure(top + bottom)))

    counts: Counter[Slot] = Counter()
    bq, bt = "-", "-"
    i, j = 0, len(target) - 1
    while i < len(query) and j >= 0:
        facing = top[i] + bottom[j]
        cq = "-" if facing == "(." else query[i]
        ct = "-" if facing == ".)" else target[j]
        i += cq != "-"
        j -= ct != "-"
        slot = transition_slot(bq, cq, bt, ct)
        if slot is None:
            raise ValueError(f"impossible step: {(bq, cq, bt, ct)}")
        counts[slot] += 1
        bq, bt = cq, ct
    end_slot = transition_slot(bq, "-", bt, "-")
    if end_slot is None:
        raise ValueError(f"impossible end step: {(bq, '-', bt, '-')}")
    counts[end_slot] += 1
    return energy, counts


def _accumulate_batch(
    is_symmetric: bool,
    helix: ParameterTable,
    slot_to_col: dict[Slot, int],
    strands: tuple[tuple[str, str], ...],
) -> tuple[Array, Array]:
    folded = [
        f for f in (fold_and_count_slots(*pair) for pair in strands) if f is not None
    ]
    counts = np.zeros((len(folded), len(slot_to_col)), dtype=np.float64)
    residual = np.zeros((len(folded), 2), dtype=np.float64)
    for row_idx, (energy, slots) in enumerate(folded):
        fixed_dg, fixed_dh = helix.initiation
        row = counts[row_idx]
        for slot, n in slots.items():
            if slot in helix.entries:
                fixed_dg += n * helix.entries[slot].dg37
                fixed_dh += n * helix.entries[slot].dh
            else:
                row[slot_to_col[canonical_slot(slot, is_symmetric=is_symmetric)]] += n
        residual[row_idx, 0] = energy.dg37 - fixed_dg
        residual[row_idx, 1] = energy.dh - fixed_dh
    return counts.T @ counts, counts.T @ residual


def fit_parameter_set(params: ParamSet, workers: int | None = None) -> ParameterTable:
    """Keep published helix energies fixed and fit all 137 loop/bulge slots."""
    symmetric = params.is_symmetric
    free_slots = sorted(
        {canonical_slot(s, is_symmetric=symmetric) for s in FITTED_SLOTS}
    )
    slot_to_col = {slot: i for i, slot in enumerate(free_slots)}

    with Pool(workers, params.load_viennarna) as pool:
        helix = pool.apply(read_helix_energies)
        batches = batched(training_strands(), 1000, strict=True)
        batch_sums = list(
            pool.imap(
                partial(_accumulate_batch, symmetric, helix, slot_to_col), batches
            )
        )

    n_vars = len(free_slots)
    xtx: Array = sum(
        (b[0] for b in batch_sums), start=np.zeros((n_vars, n_vars), dtype=np.float64)
    )
    xty: Array = sum(
        (b[1] for b in batch_sums), start=np.zeros((n_vars, 2), dtype=np.float64)
    )
    missing = [
        s for s, seen in zip(free_slots, np.diagonal(xtx), strict=True) if seen == 0
    ]
    if len(missing) > 0:
        raise RuntimeError(f"{params}: unobserved features in fit: {missing}")

    solved: Array = np.linalg.lstsq(xtx, xty, rcond=None)[0].round(4)
    fitted = {
        slot: Energy(float(solved[i, 0]), float(solved[i, 1]))
        for i, slot in enumerate(free_slots)
    }
    return ParameterTable(
        helix.initiation,
        {
            **helix.entries,
            **{
                slot: fitted[canonical_slot(slot, is_symmetric=symmetric)]
                for slot in FITTED_SLOTS
            },
        },
    )


def write_toml(
    table: ParameterTable,
    title: str,
    strand_t: tuple[str, str],
    path: Path,
) -> None:
    """Write all 180 directed entries in the single TOML schema."""
    qt, tt = strand_t

    def fmt_key(key: str) -> str:
        if "/" not in key:
            return key
        q, t = key.split("/")
        return f'"{q.replace("U", qt)}/{t.replace("U", tt)}"'

    def fmt_energy(e: Energy) -> str:
        return f"{{ dG37 = {e.dg37 + 0.0:.4f}, dH = {e.dh + 0.0:.4f} }}"

    lines = [
        f"# {title}",
        (
            "# Free energy at 37 °C (dG37) and enthalpy (dH) in kcal/mol,"
            " by tools/dsm/pipeline.py."
        ),
        "# Sequence keys are 5'->3' query / 3'->5' target.",
        "",
        f"initiation = {fmt_energy(table.initiation)}",
    ]

    for section in Section:
        rows = sorted(
            (fmt_key(k), e) for (sec, k), e in table.entries.items() if sec == section
        )
        lines.extend(["", f"[{section}]"])
        lines.extend(f"{k} = {fmt_energy(e)}" for k, e in rows)

    text = "\n".join(lines) + "\n"
    _ = tomllib.loads(text)
    _ = path.write_text(text)


def main(
    output: Annotated[Path, typer.Option(help="Output directory")] = TABLES,
    workers: Annotated[int | None, typer.Option(help="Pool size")] = None,
) -> None:
    """Fit every parameter set and write the four bundled TOML files."""
    for params in ParamSet:
        table = fit_parameter_set(params, workers)
        if params is ParamSet.S95:
            write_toml(
                table,
                params.description,
                params.strand_t_letter,
                output / "s95_rna_dna.toml",
            )
            mirrored = ParameterTable(
                table.initiation,
                {swap_strands(slot): e for slot, e in table.entries.items()},
            )
            qt, tt = params.strand_t_letter
            write_toml(
                mirrored,
                "Sugimoto 1995, DNA query / RNA target",
                (tt, qt),
                output / "s95_dna_rna.toml",
            )
            print("s95: wrote s95_rna_dna.toml and s95_dna_rna.toml")
        else:
            write_toml(
                table,
                params.description,
                params.strand_t_letter,
                output / f"{params}.toml",
            )
            print(f"{params}: wrote {params}.toml")


if __name__ == "__main__":
    typer.run(main)
