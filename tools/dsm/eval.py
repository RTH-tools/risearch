#!/usr/bin/env python3
"""End-to-end thermodynamic oracle (Tier 1 wet-lab & Tier 2 ViennaRNA) for RIsearch.

Runs exact 3-state local Gotoh DP (matching `src/dp.rs` and
`src/search/extension.rs`) over any bundled or custom TOML parameter table.
"""

from __future__ import annotations

import csv
import math
import random
import tomllib
from collections import defaultdict
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path
from typing import Annotated, cast

import numpy as np
import RNA
import typer
from numpy.typing import NDArray

import pipeline as pipe

HERE = Path(__file__).parent
TABLES = HERE.parents[1] / "src" / "dsm" / "tables"

SYMBOLS = ("-", "A", "C", "G", "N", "U")
SYM_IDX = {"-": 0, "A": 1, "C": 2, "G": 3, "N": 4, "U": 5, "T": 5}
NO_PAIR = 20.0  # matches `src/dsm/mod.rs::NO_PAIR` (200_000 / 10_000)
R_KCAL = 1.98720425864083e-3
T37_K = 310.15

type IntArray = NDArray[np.int32]
type FloatArray = NDArray[np.float64]

app = typer.Typer(no_args_is_help=True)


@dataclass(frozen=True)
class LoadedTable:
    """Quantized 6x6x6x6 scoring tensor (in 0.1 cal/mol ints, matching Rust)."""

    initiation: int
    tensor: IntArray  # shape (6, 6, 6, 6), int32


def _quantize(kcal: float) -> int:
    return round(kcal * 10_000.0)


def _energy_at(dg37: float, dh: float | None, temperature: int) -> int:
    if dh is None:
        if temperature != 37:
            raise ValueError("without 'dH', energy holds only at 37 °C")
        kcal = dg37
    else:
        kcal = dh - (dh - dg37) * (float(temperature) + 273.15) / T37_K
    return _quantize(kcal)


def _expect_table(val: object, name: str) -> dict[str, object]:
    if not isinstance(val, dict):
        raise TypeError(f"{name} must be a table")
    out: dict[str, object] = {}
    for k, v in cast(dict[object, object], val).items():
        if not isinstance(k, str):
            raise TypeError(f"{name} keys must be strings")
        out[k] = v
    return out


def _parse_entry(raw: object, temperature: int) -> int:
    table = _expect_table(raw, "energy")
    dg37_raw = table["dG37"]
    dh_raw = table.get("dH")
    if not isinstance(dg37_raw, (int, float)):
        raise TypeError(f"dG37 must be numeric, got {dg37_raw!r}")
    if dh_raw is not None and not isinstance(dh_raw, (int, float)):
        raise TypeError(f"dH must be numeric, got {dh_raw!r}")
    return _energy_at(
        float(dg37_raw), None if dh_raw is None else float(dh_raw), temperature
    )


def load_toml_table(path: Path, temperature: int = 37) -> LoadedTable:
    """Load a RIsearch TOML parameter file at `temperature` (°C) into a tensor."""
    doc = _expect_table(tomllib.loads(path.read_text()), path.name)
    init = _parse_entry(doc["initiation"], temperature)

    def norm_key(k: str) -> str:
        return k.replace("T", "U") if "/" in k else k

    entries: dict[pipe.Slot, int] = {}
    for section in pipe.Section:
        table = doc
        for name in section.split("."):
            table = _expect_table(table[name], section)
        for k, v in table.items():
            if "dG37" in _expect_table(v, k):
                entries[section, norm_key(k)] = _parse_entry(v, temperature)

    return build_tensor(init, entries)


def build_tensor(initiation: int, entries: dict[pipe.Slot, int]) -> LoadedTable:
    """Materialize the full 6x6x6x6 tensor matching `ScoringModel::load`."""
    tensor = np.zeros((6, 6, 6, 6), dtype=np.int32)
    no_pair_i = _quantize(NO_PAIR)

    for iq1, q1 in enumerate(SYMBOLS):
        for iq2, q2 in enumerate(SYMBOLS):
            for it1, t1 in enumerate(SYMBOLS):
                for it2, t2 in enumerate(SYMBOLS):
                    if "N" in (q1, q2, t1, t2):
                        continue
                    slot = pipe.transition_slot(q1, q2, t1, t2)
                    if slot is not None:
                        val = entries[slot]
                    elif {pipe.column_kind(q1, t1), pipe.column_kind(q2, t2)} == {
                        pipe.ColumnKind.MISMATCH,
                        pipe.ColumnKind.OUTSIDE,
                    }:
                        val = no_pair_i
                    else:
                        val = 0
                    tensor[iq1, iq2, it1, it2] = val

    # `N` costs as much as the worst concrete base in its place.
    concrete = (1, 2, 3, 5)
    for axis in range(4):
        idx: list[slice[None, None, None] | int] = [slice(None)] * 4
        idx[axis] = 4
        candidates = [
            tensor[tuple(c if a == axis else slice(None) for a in range(4))]
            for c in concrete
        ]
        tensor[tuple(idx)] = np.maximum.reduce(candidates)

    return LoadedTable(initiation=initiation, tensor=tensor)


@dataclass(frozen=True)
class FoldResult:
    """Optimal local duplex alignment under RIsearch's 3-state Gotoh DP."""

    energy_kcal: float
    pairs: frozenset[tuple[int, int]]  # (query_idx_53, target_idx_53) for paired cols
    steps: tuple[tuple[int, int, int, int], ...]  # raw tensor index transitions


def _encode(seq: str) -> list[int]:
    return [SYM_IDX[ch] for ch in seq.upper()]


def gotoh_fold(query_53: str, target_53: str, model: LoadedTable) -> FoldResult:
    """Find the minimum free energy local duplex between 5'->3' `query` and `target`.

    Implements the exact 3-state Gotoh transitions of `src/dp.rs` and
    `src/search/extension.rs` (`M`: paired/mismatched column, `Q`: query bulge,
    `T`: target bulge), allowing local start and end at any paired column.
    """
    q = _encode(query_53)
    # Physical duplex order: query 5'->3', target 3'->5'
    t = _encode(target_53[::-1])
    nq, nt = len(q), len(t)
    tab = model.tensor
    init = model.initiation
    inf = 10**9

    # State tables indexed by (i, j) for 0 <= i < nq, 0 <= j < nt
    m_dp = [[inf] * nt for _ in range(nq)]
    q_dp = [[inf] * nt for _ in range(nq)]
    t_dp = [[inf] * nt for _ in range(nq)]
    # Backpointers: (prev_state, prev_i, prev_j); prev_state == -1 means local start
    m_bp: list[list[tuple[int, int, int]]] = [[(-1, -1, -1)] * nt for _ in range(nq)]
    q_bp: list[list[tuple[int, int, int]]] = [[(-1, -1, -1)] * nt for _ in range(nq)]
    t_bp: list[list[tuple[int, int, int]]] = [[(-1, -1, -1)] * nt for _ in range(nq)]

    best_e = 0  # empty alignment = 0.0 kcal/mol
    best_end: tuple[int, int] | None = None

    for i in range(nq):
        qi = q[i]
        qp = q[i - 1] if i > 0 else 0
        for j in range(nt):
            tj = t[j]
            tp = t[j - 1] if j > 0 else 0

            # M[i][j]: local start or transition from M, Q, or T at (i-1, j-1)
            best_m = init + int(tab[0, qi, 0, tj])
            bp_m = (-1, -1, -1)
            if i > 0 and j > 0:
                c_mm = m_dp[i - 1][j - 1] + int(tab[qp, qi, tp, tj])
                if c_mm < best_m:
                    best_m = c_mm
                    bp_m = (0, i - 1, j - 1)
                c_qm = q_dp[i - 1][j - 1] + int(tab[qp, qi, 0, tj])
                if c_qm < best_m:
                    best_m = c_qm
                    bp_m = (1, i - 1, j - 1)
                c_tm = t_dp[i - 1][j - 1] + int(tab[0, qi, tp, tj])
                if c_tm < best_m:
                    best_m = c_tm
                    bp_m = (2, i - 1, j - 1)
            m_dp[i][j] = best_m
            m_bp[i][j] = bp_m

            # Q[i][j]: query bulge (qi, '-'), target stays at tj
            if i > 0:
                c_mq = m_dp[i - 1][j] + int(tab[qp, qi, tj, 0])
                c_qq = q_dp[i - 1][j] + int(tab[qp, qi, 0, 0])
                if c_mq <= c_qq:
                    q_dp[i][j] = c_mq
                    q_bp[i][j] = (0, i - 1, j)
                else:
                    q_dp[i][j] = c_qq
                    q_bp[i][j] = (1, i - 1, j)

            # T[i][j]: target bulge ('-', tj), query stays at qi
            if j > 0:
                c_mt = m_dp[i][j - 1] + int(tab[qi, 0, tp, tj])
                c_tt = t_dp[i][j - 1] + int(tab[0, 0, tp, tj])
                if c_mt <= c_tt:
                    t_dp[i][j] = c_mt
                    t_bp[i][j] = (0, i, j - 1)
                else:
                    t_dp[i][j] = c_tt
                    t_bp[i][j] = (2, i, j - 1)

            end_e = best_m + int(tab[qi, 0, tj, 0])
            if end_e < best_e:
                best_e = end_e
                best_end = (i, j)

    if best_end is None:
        return FoldResult(0.0, frozenset(), ())

    # Traceback alignment columns
    cols: list[tuple[int, int, int | None, int | None]] = []
    state = 0
    ci, cj = best_end
    while state != -1:
        if state == 0:
            cols.append((q[ci], t[cj], ci, cj))
            state, ci, cj = m_bp[ci][cj]
        elif state == 1:
            cols.append((q[ci], 0, ci, None))
            state, ci, cj = q_bp[ci][cj]
        else:
            cols.append((0, t[cj], None, cj))
            state, ci, cj = t_bp[ci][cj]
    cols.reverse()

    pairs: set[tuple[int, int]] = set()
    steps: list[tuple[int, int, int, int]] = []
    pq, pt = 0, 0
    for cq, ct, qi_opt, tj_opt in cols:
        steps.append((pq, cq, pt, ct))
        if qi_opt is not None and tj_opt is not None:
            q_sym, t_sym = SYMBOLS[cq], SYMBOLS[ct]
            if (q_sym, t_sym) in pipe.PAIR_SET:
                pairs.add((qi_opt, nt - 1 - tj_opt))
        pq, pt = cq, ct
    steps.append((pq, 0, pt, 0))

    return FoldResult(best_e / 10_000.0, frozenset(pairs), tuple(steps))


def score_alignment_steps(
    steps: tuple[tuple[int, int, int, int], ...], model: LoadedTable
) -> float:
    """Evaluate a fixed alignment path under another table (e.g., to extract dH)."""
    if len(steps) == 0:
        return 0.0
    total = model.initiation
    tab = model.tensor
    for q1, q2, t1, t2 in steps:
        total += int(tab[q1, q2, t1, t2])
    return total / 10_000.0


def _rankdata(xs: list[float]) -> FloatArray:
    arr = np.asarray(xs, dtype=np.float64)
    order = np.argsort(arr, kind="mergesort")
    ranks = np.empty(len(arr), dtype=np.float64)
    sorted_vals = arr[order]
    i = 0
    n = len(arr)
    while i < n:
        j = i + 1
        while j < n and sorted_vals[j] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def pearson_r(xs: list[float], ys: list[float]) -> float:
    if len(xs) < 2:
        return float("nan")
    ax = np.asarray(xs, dtype=np.float64)
    ay = np.asarray(ys, dtype=np.float64)
    if float(np.std(ax)) == 0.0 or float(np.std(ay)) == 0.0:
        return float("nan")
    return float(np.corrcoef(ax, ay)[0, 1])


def spearman_rho(xs: list[float], ys: list[float]) -> float:
    if len(xs) < 2:
        return float("nan")
    rx = _rankdata(xs)
    ry = _rankdata(ys)
    if float(np.std(rx)) == 0.0 or float(np.std(ry)) == 0.0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def pair_f1(
    pred: frozenset[tuple[int, int]], truth: frozenset[tuple[int, int]]
) -> float:
    if len(pred) == 0 and len(truth) == 0:
        return 1.0
    if len(pred) == 0 or len(truth) == 0:
        return 0.0
    tp = len(pred & truth)
    return 2.0 * tp / (len(pred) + len(truth))


def _vrna_pairs(top: str, bottom: str) -> frozenset[tuple[int, int]]:
    opens = [i for i, ch in enumerate(top) if ch == "("]
    closes = [j for j, ch in enumerate(bottom) if ch == ")"]
    return frozenset(zip(opens, reversed(closes), strict=True))


def _classify_motif(top: str, bottom: str) -> str:
    """Classify the dominant internal defect in a ViennaRNA duplex structure."""
    opens = [i for i, ch in enumerate(top) if ch == "("]
    closes = [j for j, ch in enumerate(bottom) if ch == ")"]
    if len(opens) <= 1:
        return "helix"
    paired = list(zip(opens, reversed(closes), strict=True))
    loops: list[tuple[int, int]] = []
    for (i1, j1), (i2, j2) in pairwise(paired):
        dq = i2 - i1 - 1
        dt = j1 - j2 - 1
        if dq > 0 or dt > 0:
            loops.append((dq, dt))
    if len(loops) == 0:
        return "helix"
    if len(loops) > 1:
        return "multi_defect"
    dq, dt = loops[0]
    if dq == 0 or dt == 0:
        size = max(dq, dt)
        return "bulge_1" if size == 1 else "bulge_2+"
    if dq != dt:
        return "loop_uneven"
    if dq == 1:
        return "loop_1x1"
    if dq == 2:
        return "loop_2x2"
    return "loop_3x3+"


def generate_stratified_corpus(
    params: pipe.ParamSet, per_motif: int = 80, seed: int = 20260401
) -> list[tuple[str, str, str, float, float, frozenset[tuple[int, int]]]]:
    """Generate a deterministic, motif-balanced corpus folded with ViennaRNA.

    Returns tuples of `(motif, query, target, vrna_dg37, vrna_dh, vrna_pairs)`.
    """
    params.load_viennarna()
    rng = random.Random(seed)
    target_motifs = (
        "helix",
        "loop_1x1",
        "loop_2x2",
        "loop_3x3+",
        "loop_uneven",
        "bulge_1",
        "bulge_2+",
    )
    buckets: dict[
        str, list[tuple[str, str, str, float, float, frozenset[tuple[int, int]]]]
    ] = {m: [] for m in target_motifs}

    def rand_seq(lo: int, hi: int) -> str:
        return "".join(rng.choices("ACGU", k=rng.randint(lo, hi)))

    def comp(s: str, *, wobble: bool = False) -> str:
        table = pipe.WOBBLE if wobble else pipe.WATSON_CRICK
        return "".join(rng.choice(table[b]) for b in reversed(s))

    def try_add(q: str, t: str) -> None:
        dup = RNA.duplexfold(q, t)
        top, _, bot = dup.structure.partition("&")
        if dup.energy >= -2.0 or (len(top), len(bot)) != (len(q), len(t)):
            return
        if "." in (top[0], top[-1], bot[0], bot[-1]):
            return
        motif = _classify_motif(top, bot)
        if motif not in buckets or len(buckets[motif]) >= per_motif:
            return
        dh = float(
            RNA.fold_compound(
                f"{q}&{t}", RNA.md(temperature=pipe.ABSOLUTE_ZERO), RNA.OPTION_EVAL_ONLY
            ).eval_structure(top + bot)
        )
        buckets[motif].append(
            (motif, q, t, float(dup.energy), dh, _vrna_pairs(top, bot))
        )

    attempts = 0
    while (
        any(len(v) < per_motif for v in buckets.values()) and attempts < per_motif * 400
    ):
        attempts += 1
        left, right = rand_seq(6, 10), rand_seq(6, 10)
        wob = rng.random() < 0.35
        flank_l = comp(left, wobble=wob)
        flank_r = comp(right, wobble=wob)
        mode = rng.randrange(6)
        if mode == 0:
            q, t = left + right, flank_r + flank_l
        elif mode == 1:
            q, t = left + rand_seq(1, 1) + right, flank_r + rand_seq(1, 1) + flank_l
        elif mode == 2:
            q, t = left + rand_seq(2, 2) + right, flank_r + rand_seq(2, 2) + flank_l
        elif mode == 3:
            k = rng.randint(3, 5)
            q, t = left + rand_seq(k, k) + right, flank_r + rand_seq(k, k) + flank_l
        elif mode == 4:
            k1, k2 = rng.randint(1, 4), rng.randint(1, 4)
            if k1 == k2:
                k2 += 1
            q, t = left + rand_seq(k1, k1) + right, flank_r + rand_seq(k2, k2) + flank_l
        else:
            b = rand_seq(1, 4)
            if rng.random() < 0.5:
                q, t = left + b + right, flank_r + flank_l
            else:
                q, t = left + right, flank_r + b + flank_l
        try_add(q, t)

    corpus: list[tuple[str, str, str, float, float, frozenset[tuple[int, int]]]] = []
    for m in target_motifs:
        corpus.extend(buckets[m])
    return corpus


def _default_toml(params: pipe.ParamSet) -> Path:
    if params is pipe.ParamSet.S95:
        return TABLES / "s95_rna_dna.toml"
    return TABLES / f"{params}.toml"


@app.command()
def tier2(
    params: Annotated[
        pipe.ParamSet, typer.Option(help="Parameter set")
    ] = pipe.ParamSet.T04,
    toml_path: Annotated[
        Path | None, typer.Option(help="TOML file to evaluate")
    ] = None,
    per_motif: Annotated[int, typer.Option(help="Duplexes per motif class")] = 80,
    temps: Annotated[
        str, typer.Option(help="Comma-separated temperatures (°C)")
    ] = "0,25,37,42,50",
) -> None:
    """Tier 2 end-to-end Gotoh DP oracle vs ViennaRNA across motifs & temperatures."""
    path = toml_path if toml_path is not None else _default_toml(params)
    temp_list = [int(t.strip()) for t in temps.split(",") if t.strip() != ""]
    corpus = generate_stratified_corpus(params, per_motif=per_motif)
    print(
        f"Tier 2 End-to-End Oracle: {path.name} ({params.description}), N={len(corpus)}"
    )

    failed = False
    for temp in temp_list:
        table = load_toml_table(path, temp)
        # Anti-exploit check: extension energies must stay strictly positive
        for name, step in (
            ("internal_loop.extension", (1, 1, 1, 1)),
            ("internal_loop.asym_q", (1, 2, 1, 0)),
            ("internal_loop.asym_t", (1, 0, 1, 2)),
            ("bulge.ext_q", (1, 1, 0, 0)),
            ("bulge.ext_t", (0, 0, 1, 1)),
        ):
            val = int(table.tensor[step])
            if val <= 0:
                print(f"  FAIL [{temp}°C]: {name} = {val / 10_000.0:+.4f} <= 0")
                failed = True

        preds: list[float] = []
        refs: list[float] = []
        f1s: list[float] = []
        by_motif: dict[str, list[float]] = defaultdict(list)
        by_motif_f1: dict[str, list[float]] = defaultdict(list)

        scale = (float(temp) + 273.15) / T37_K
        for motif, q, t, v_dg37, v_dh, v_pairs in corpus:
            res = gotoh_fold(q, t, table)
            ref_e = v_dh - (v_dh - v_dg37) * scale
            diff = res.energy_kcal - ref_e
            preds.append(res.energy_kcal)
            refs.append(ref_e)
            f1 = pair_f1(res.pairs, v_pairs)
            f1s.append(f1)
            by_motif[motif].append(diff)
            by_motif_f1[motif].append(f1)

        diffs = np.asarray(preds) - np.asarray(refs)
        mae = float(np.mean(np.abs(diffs)))
        bias = float(np.mean(diffs))
        worst_over = float(np.min(diffs))
        rho = spearman_rho(preds, refs)
        mean_f1 = float(np.mean(f1s))
        print(
            f"  T={temp:2d}°C | MAE={mae:.3f} bias={bias:+.3f} "
            f"worst_over={worst_over:+.3f} F1={mean_f1:.4f} rho={rho:.4f}"
        )
        if worst_over < -5.0:
            print(f"  FAIL [{temp}°C]: severe over-stabilization ({worst_over:+.3f})")
            failed = True
        if temp == 37:
            for motif, mdiffs in by_motif.items():
                arr = np.asarray(mdiffs)
                print(
                    f"    {motif:<12} N={len(mdiffs):3d} "
                    f"MAE={float(np.mean(np.abs(arr))):.3f} "
                    f"bias={float(np.mean(arr)):+.3f} "
                    f"min={float(np.min(arr)):+.3f} "
                    f"F1={float(np.mean(by_motif_f1[motif])):.4f}"
                )

    if failed:
        raise typer.Exit(code=1)


def predict_duplex_thermo(
    query_53: str,
    target_53: str,
    table_37: LoadedTable,
    table_0: LoadedTable,
    *,
    self_comp: bool,
    sym_penalty: float,
) -> tuple[float, float]:
    """End-to-end MFE (dG37, dH) from Gotoh DP at 37 °C and enthalpy of that fold."""
    fold37 = gotoh_fold(query_53, target_53, table_37)
    dg37 = fold37.energy_kcal
    dg0 = score_alignment_steps(fold37.steps, table_0)
    # Exact linear van 't Hoff inversion between 37 °C (310.15 K) and 0 °C (273.15 K):
    # dG(T) = dH - T * dS  =>  dS = (dG(0) - dG(37)) / (310.15 - 273.15)
    ds = (dg0 - dg37) / 37.0
    dh = dg37 + T37_K * ds
    if self_comp:
        dg37 += sym_penalty
    return dg37, dh


def predict_tm_c(dg37: float, dh: float, conc_m: float, *, self_comp: bool) -> float:
    """Two-state melting temperature (°C) from (dG37, dH) and total strand conc (M)."""
    ds = (dh - dg37) / T37_K
    factor = 1.0 if self_comp else 4.0
    denom = ds + R_KCAL * math.log(conc_m / factor)
    if denom >= 0.0:
        return float("nan")
    return dh / denom - 273.15


def eval_tier1_rows(
    rows: list[dict[str, str]],
    table_37: LoadedTable,
    table_0: LoadedTable,
    *,
    sym_penalty: float,
) -> dict[str, float]:
    """Evaluate a LoadedTable pair (37 °C, 0 °C) against Tier 1 wet-lab CSV rows."""
    dg_p: list[float] = []
    dg_e: list[float] = []
    dh_p: list[float] = []
    dh_e: list[float] = []
    tm_p: list[float] = []
    tm_e: list[float] = []

    for r in rows:
        chem = r["chemistry"].strip()
        q = r["query"].strip()
        t = r["target"].strip()
        sc = r["self_comp"].strip().lower() == "true"

        if chem == "s95_trimer":
            # 3-nt RNA / 3-nt DNA mismatch trimer: two terminal-mismatch steps
            qi = _encode(q)
            ti = _encode(t[::-1])
            dg = (
                int(table_37.tensor[qi[0], qi[1], ti[0], ti[1]])
                + int(table_37.tensor[qi[1], qi[2], ti[1], ti[2]])
            ) / 10_000.0
            dh = float("nan")
        else:
            dg, dh = predict_duplex_thermo(
                q, t, table_37, table_0, self_comp=sc, sym_penalty=sym_penalty
            )

        if r["dg37_exp"].strip() != "":
            dg_p.append(dg)
            dg_e.append(float(r["dg37_exp"]))
        if r["dh_exp"].strip() != "" and not math.isnan(dh):
            dh_p.append(dh)
            dh_e.append(float(r["dh_exp"]))
        if (
            r["tm_exp"].strip() != ""
            and r["conc_m"].strip() != ""
            and not math.isnan(dh)
        ):
            tp = predict_tm_c(dg, dh, float(r["conc_m"]), self_comp=sc)
            if not math.isnan(tp):
                tm_p.append(tp)
                tm_e.append(float(r["tm_exp"]))

    out: dict[str, float] = {"n": float(len(rows))}
    if len(dg_p) > 0:
        diff = np.asarray(dg_p) - np.asarray(dg_e)
        adj = diff - float(np.mean(diff))
        out["dg_mae"] = float(np.mean(np.abs(diff)))
        out["dg_adj_mae"] = float(np.mean(np.abs(adj)))
        out["dg_bias"] = float(np.mean(diff))
        out["dg_r"] = pearson_r(dg_p, dg_e)
        out["dg_rho"] = spearman_rho(dg_p, dg_e)
    if len(dh_p) > 0:
        diff = np.asarray(dh_p) - np.asarray(dh_e)
        out["dh_mae"] = float(np.mean(np.abs(diff)))
        out["dh_bias"] = float(np.mean(diff))
    if len(tm_p) > 0:
        diff = np.asarray(tm_p) - np.asarray(tm_e)
        adj = diff - float(np.mean(diff))
        out["tm_mae"] = float(np.mean(np.abs(diff)))
        out["tm_adj_mae"] = float(np.mean(np.abs(adj)))
        out["tm_bias"] = float(np.mean(diff))
        out["tm_r"] = pearson_r(tm_p, tm_e)
        out["tm_rho"] = spearman_rho(tm_p, tm_e)
    return out


@app.command()
def tier1(
    dataset: Annotated[Path, typer.Option(help="Path to experimental melting CSV")],
    toml_path: Annotated[
        Path, typer.Option(help="Path to RIsearch TOML parameter file")
    ],
    sym_penalty: Annotated[
        float,
        typer.Option(help="Self-complementary RT*ln(2) penalty (0.40 RNA, 0.43 DNA)"),
    ] = 0.40,
) -> None:
    """Tier 1 end-to-end Gotoh DP oracle against experimental wet-lab melting CSV."""
    with dataset.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    t37 = load_toml_table(toml_path, 37)
    t0 = load_toml_table(toml_path, 0)

    overall = eval_tier1_rows(rows, t37, t0, sym_penalty=sym_penalty)
    print(f"Tier 1 Wet-Lab Oracle: {toml_path.name} on {dataset.name} (N={len(rows)})")
    _print_metrics("ALL", overall)

    by_motif: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        by_motif[r["motif"].strip()].append(r)
    if len(by_motif) > 1:
        for motif, mrows in sorted(by_motif.items()):
            _print_metrics(
                motif, eval_tier1_rows(mrows, t37, t0, sym_penalty=sym_penalty)
            )


def _print_metrics(label: str, m: dict[str, float]) -> None:
    parts = [f"{label:<14} N={int(m['n']):4d}"]
    if "dg_mae" in m:
        parts.append(
            f"dG37: MAE={m['dg_mae']:.3f} (adj={m['dg_adj_mae']:.3f}, "
            f"bias={m['dg_bias']:+.3f}, r={m['dg_r']:.4f}, rho={m['dg_rho']:.4f})"
        )
    if "dh_mae" in m:
        parts.append(f"dH: MAE={m['dh_mae']:.2f} (bias={m['dh_bias']:+.2f})")
    if "tm_mae" in m:
        parts.append(
            f"Tm: MAE={m['tm_mae']:.2f}C (adj={m['tm_adj_mae']:.2f}C, "
            f"bias={m['tm_bias']:+.2f}C, r={m['tm_r']:.4f}, rho={m['tm_rho']:.4f})"
        )
    print("  " + " | ".join(parts))


if __name__ == "__main__":
    app()
