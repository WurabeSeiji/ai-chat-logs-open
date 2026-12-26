#!/usr/bin/env python3
"""数え上げの結果（results/ の 2 つの tsv）から分析用の表を作る。2026-12-26
出力: results/analysis_tables.txt。例の状態は、数え上げプログラムの関数で 0〜8 歩を計算し直して書く。"""
import csv, collections, importlib.util, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; R = HERE / "results"
sys.argv = [sys.argv[0]]  # 数え上げプログラムを読み込むだけ（main は説明を表示して戻る）
spec = importlib.util.spec_from_file_location("en", next(HERE.glob("enumerate_*.py")))
import io, contextlib
en = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(en)
out = open(R / "analysis_tables.txt", "w")
def P(*a): print(*a, file=out)
rows = list(csv.DictReader(open(R / "summary_counts.tsv"), delimiter="\t"))
kept = list(csv.reader(open(R / "states_kept_never_fail_not_all_zero_not_real_equivalent.tsv"), delimiter="\t"))[1:]
def g8_period(tail):
    for p in (1, 2, 4, 8):
        if all(tail[i] == tail[i + p] for i in range(8 - p)): return p
    return 8
for st in "AB":
    S = [r for r in rows if r["stage"] == st]; tot = sum(int(r["count"]) for r in S); P(f"== stage {st}: {tot} states ==")
    c = collections.Counter()
    for r in S:
        n = int(r["count"]); fs = int(r["fail_step"]); p = int(r["period"]); z = int(r["zeros_final"]); q = "real-equivalent" if r["real_equiv"] == "1" else "not real-equivalent"
        if fs > 0: c[(f"1 leaves the form at step {fs}", q)] += n
        elif p == -2: c[("2 stays in the form but size ratio exceeds 2^30 (cut off)", q)] += n
        elif z == 8: c[("3 becomes all zero", q)] += n
        else: c[(f"4 kept for {en.STEPS} steps", q)] += n
    for k, v in sorted(c.items()): P(f"  {k[0]:60s} {k[1]:20s} {v:>10d}")
    P("  kept states: shape period x zero cells at the end x real-equivalent")
    c = collections.Counter()
    for r in S:
        if int(r["fail_step"]) < 0 and int(r["period"]) > 0 and int(r["zeros_final"]) < 8: c[(int(r["period"]), int(r["zeros_final"]), r["real_equiv"])] += int(r["count"])
    for k, v in sorted(c.items()): P(f"    shape period {k[0]}  zero cells {k[1]}  real_equiv {k[2]}  {v:>8d}")
    P("  kept and not real-equivalent: shape period x period of the phase of the reference cell (in 1/8 turns)")
    c = collections.Counter()
    for r in S:
        if int(r["fail_step"]) < 0 and int(r["period"]) > 0 and int(r["zeros_final"]) < 8 and r["real_equiv"] == "0": c[(int(r["period"]), g8_period(r["g8_tail"]))] += int(r["count"])
    for k, v in sorted(c.items()): P(f"    shape period {k[0]}  phase period {k[1]}  {v:>8d}")
    K = [k for k in kept if k[0] == st]; canon = collections.Counter(k[7] for k in K)
    P(f"  kept and not real-equivalent: {len(K)} states, {len(canon)} different gauge-fixed forms (T_000 = T_001 = 1)")
    c = collections.Counter((int(k[3]), g8_period(k[5]), int(k[2])) for k in {k[7]: k for k in K}.values())
    for k, v in sorted(c.items()): P(f"    gauge-fixed forms: shape period {k[0]}  phase period {k[1]}  zero cells {k[2]}  {v:>6d}")
    P()
def show(stage, index, title):
    s, A, N = en.stage_states(stage, index, index + 1); Z = np.zeros_like(A, dtype=bool)
    P(f"-- {title}: stage {stage}, state index {index} --"); P("   cell order 000 001 010 011 100 101 110 111; each cell written as phase/8 turn and exponent of sqrt(2): p@n; 0 = zero")
    g = 0; tot_n = 0
    for t in range(0, 9):
        cells = " ".join("0" if Z[0, c] else f"{int((N[0, c] + 2 * A[0, c]) & 7)}@{int(N[0, c])}" for c in range(8))
        P(f"   step {t}: {cells}")
        A, N, Z, fail, exc = en.tri_step(A, N, Z)
        if fail[0]: P("   leaves the form"); break
    P()
def first(stage, pred):
    for k in kept:
        if k[0] == stage and pred(k): return int(k[1])
show("A", first("A", lambda k: g8_period(k[5]) == 8 and k[2] == "0"), "all cells non-zero, phase of the reference cell goes round all 8 values")
show("A", first("A", lambda k: k[3] == "2" and g8_period(k[5]) == 1 and k[2] == "0"), "shape period 2, phase of the reference cell fixed")
show("A", first("A", lambda k: k[3] == "1" and g8_period(k[5]) == 4 and k[2] == "0"), "shape period 1, phase period 4")
show("B", first("B", lambda k: k[3] == "2" and k[2] == "0" and any(abs(int(v)) >= 4 for v in k[7].split())), "stage B, cells of different sizes, shape period 2")
out.close(); print(open(R / "analysis_tables.txt").read())
