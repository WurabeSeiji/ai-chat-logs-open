#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Added figures for the numerical-experiment paper, made from saved tables only.
Definition (written before this program): the md file of this folder,
  定義_数値実験論文のために足す図_..._20261228.md
No Tri is computed, no engine is run, no state file is read.
Version 1, 2026-12-28. Run once, detached:  python3 <this file> --detached
Outputs: figures/ (PNG and SVG, _ja and _en), data/ (the plotted numbers), logs/run_log.txt, sha256.tsv
"""
import sys, os, csv, math, hashlib, collections, datetime, warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
FIG = HERE / "figures"; DATA = HERE / "data"; LOGS = HERE / "logs"

if "--detached" in sys.argv:
    # start a process of its own (new session, parent becomes launchd), then leave
    LOGS.mkdir(exist_ok=True)
    if os.fork() > 0:
        sys.exit(0)
    os.setsid()
    if os.fork() > 0:
        os._exit(0)
    out = open(LOGS / "stdout_and_stderr.txt", "w")
    os.dup2(out.fileno(), 1); os.dup2(out.fileno(), 2)
    os.dup2(os.open(os.devnull, os.O_RDONLY), 0)

warnings.filterwarnings("ignore")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

for d in (FIG, DATA, LOGS):
    d.mkdir(exist_ok=True)
LOG = open(LOGS / "run_log.txt", "w")


def say(s=""):
    LOG.write(s + "\n"); LOG.flush(); print(s, flush=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rel(p):
    return str(Path(p).resolve().relative_to(BASE))


def read_tsv(p):
    say(f"   read {rel(p)}  sha256 {sha(p)}")
    with open(p, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(name, header, rows):
    p = DATA / name
    with open(p, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header); w.writerows(rows)
    say(f"   written data/{name} ({len(rows)} rows)")


def save(fig, stem, lang):
    for ext in ("png", "svg"):
        p = FIG / f"{stem}_{lang}.{ext}"
        fig.savefig(p, dpi=150)
        say(f"   written figures/{p.name}")
    plt.close(fig)


def set_lang(lang):
    plt.rcParams["font.family"] = ["Hiragino Sans"] if lang == "ja" else ["DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["svg.fonttype"] = "path"


def one(directory_glob):
    c = sorted(BASE.glob(directory_glob))
    if len(c) != 1:
        raise SystemExit(f"expected exactly one match for {directory_glob}, found {len(c)}")
    return c[0]


say(f"program {Path(__file__).name}  sha256 {sha(__file__)}")
say(f"started {datetime.datetime.now():%Y-%m-%d %H:%M:%S}; pid {os.getpid()}, parent {os.getppid()}")
say(f"python {sys.version.split()[0]}, numpy {np.__version__}, matplotlib {matplotlib.__version__}")

COL = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf", "#7f7f7f", "#8c564b"]

# ------------------------------------------------------------------ A1
say("\n== A1: difference between the rebuilt engine and the old engine (check 1) ==")
C1 = BASE / "unified_engine_v2/bitexact_v1_0_complex_cells/runs/check_1_n8_same_30_runs_as_v0_8_20261226"
NORMS = ["none", "whole", "block8", "cell", "triangle"]
VARS = ["im0", "re0", "c1pi"]
INITS = ["none", "c14"]
YLO, YHI = -600.0, 20.0
a1 = {}
a1_rows = []
for init in INITS:
    for nm in NORMS:
        for v in VARS:
            p = C1 / f"difference_from_old_BS__n8__{init}__512bit__{nm}__{v}.tsv"
            rows = read_tsv(p)
            tau = [int(r["tau"]) for r in rows]
            raw = [r["log2_max_abs_new_minus_old_over_max_abs_old"] for r in rows]
            y = []; n_hi = 0; n_zero = 0
            for s in raw:
                x = float(s)
                if x == float("-inf"):
                    n_zero += 1; y.append(YLO)
                elif x > YHI:
                    n_hi += 1; y.append(YHI)
                else:
                    y.append(x)
            first256 = next((t for t, s in zip(tau, raw) if float(s) > -256), None)
            first3 = next((t for t, s in zip(tau, raw) if float(s) > -3), None)
            a1[(init, nm, v)] = (tau, y)
            say(f"   {init:5s} {nm:9s} {v:5s}: steps {len(tau)}; exactly zero difference (placed at {YLO:g}) {n_zero}; above {YHI:g} or inf (placed at {YHI:g}) {n_hi}; first step above -256: {first256}; above -3: {first3}")
            for t, s, yy in zip(tau, raw, y):
                a1_rows.append([init, nm, v, t, s, f"{yy:.4f}"])
write_tsv("a1_difference_new_minus_old.tsv", ["initial_value", "normalize", "variant", "tau", "log2_difference_as_saved", "value_drawn"], a1_rows)
for lang in ("ja", "en"):
    set_lang(lang); J = lang == "ja"
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
    for a, init in zip(ax, INITS):
        for ci, nm in enumerate(NORMS):
            for v, ls in zip(VARS, ["-", "--", ":"]):
                tau, y = a1[(init, nm, v)]
                a.plot(tau, y, ls, color=COL[ci], linewidth=1.1, label=f"{nm} / {v}")
        a.axhline(-256, color="k", linewidth=0.6); a.axhline(-3, color="k", linewidth=0.6)
        a.text(1000, -256, " -256", va="center", fontsize=8); a.text(1000, -3, " -3", va="center", fontsize=8)
        a.set_ylim(YLO - 10, YHI + 10); a.set_xlim(0, 1000); a.grid(True, linewidth=0.3)
        a.set_xlabel("歩 τ" if J else "step τ")
        a.set_title((("乱れなしの初期値" if init == "none" else "乱れ c14 の初期値") if J else ("initial value without disturbance" if init == "none" else "initial value with disturbance c14")), fontsize=11)
    ax[0].set_ylabel("log2（新旧の差の最大 ÷ 古い値の最大）" if J else "log2 (largest new - old / largest old)")
    ax[1].legend(fontsize=7, ncol=3, loc="lower right", title=("正規化 / 置き方" if J else "normalization / variant"), title_fontsize=8)
    fig.suptitle(("図 A1　作り直した走行系 bitexact_v1_0 と古い走行系 v0_8 の差。N = 8、30 走行、全歩。"
                  f"{YHI:g} を超える値は {YHI:g} に、差がちょうど 0 の歩は {YLO:g} に置いた") if J else
                 ("Fig. A1  Difference between the rebuilt engine bitexact_v1_0 and the old engine v0_8. N = 8, 30 runs, every step. "
                  f"Values above {YHI:g} are placed at {YHI:g}; steps with exactly zero difference at {YLO:g}"), fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, "figure_a1_difference_between_the_rebuilt_engine_and_the_old_engine_n8_30_runs", lang)

# ------------------------------------------------------------------ A2
say("\n== A2: enumeration of the 2x2x2 states ==")
E = one("exact_cells_8_phases_times_power_of_2_enumeration_of_2x2x2_states_closed_under_tri_20261226")
rows = read_tsv(E / "results/summary_counts.tsv")
CATS = ["leaves at step 1", "leaves at steps 2 to 4", "leaves at step 5 or later", "cut off (size ratio above 2^30)", "all cells zero", "kept for 40 steps"]
CATS_JA = ["1 歩目で外れる", "2〜4 歩目で外れる", "5 歩目以降に外れる", "打ち切り（大きさの比が 2^30 超）", "全マス 0", "40 歩残る"]
cnt = {s: collections.Counter() for s in "AB"}
per = {s: collections.Counter() for s in "AB"}
for r in rows:
    s = r["stage"]; n = int(r["count"]); fs = int(r["fail_step"]); zf = int(r["zeros_final"]); pd = int(r["period"])
    if fs == 1: c = CATS[0]
    elif 2 <= fs <= 4: c = CATS[1]
    elif fs >= 5: c = CATS[2]
    elif pd == -2: c = CATS[3]
    elif zf == 8: c = CATS[4]
    else:
        c = CATS[5]; per[s][pd] += n
    cnt[s][c] += n
TOTAL = {"A": 8 ** 8, "B": 20 ** 6}
for s in "AB":
    tot = sum(cnt[s].values())
    say(f"   stage {s}: total {tot} (expected {TOTAL[s]}); " + "; ".join(f"{c}: {cnt[s][c]}" for c in CATS))
    say(f"   stage {s}: kept for 40 steps, by period of the shape: " + ", ".join(f"period {k}: {v}" for k, v in sorted(per[s].items())))
    if tot != TOTAL[s]:
        raise SystemExit("total of the enumeration does not match; no figure made")
write_tsv("a2_enumeration_counts.tsv", ["stage", "category", "count"], [[s, c, cnt[s][c]] for s in "AB" for c in CATS])
write_tsv("a2_kept_states_by_period_of_the_shape.tsv", ["stage", "period_of_the_shape", "count"], [[s, k, v] for s in "AB" for k, v in sorted(per[s].items())])
for lang in ("ja", "en"):
    set_lang(lang); J = lang == "ja"
    fig, ax = plt.subplots(1, 2, figsize=(13, 5), gridspec_kw={"width_ratios": [2.2, 1]})
    x = np.arange(len(CATS)); w = 0.38
    for k, s in enumerate("AB"):
        v = [cnt[s][c] for c in CATS]
        b = ax[0].bar(x + (k - 0.5) * w, [max(t, 0.5) for t in v], w, color=COL[k],
                      label=(f"段 {s}（全 {TOTAL[s]:,} 通り）" if J else f"stage {s} (all {TOTAL[s]:,} states)"))
        for xx, t in zip(x + (k - 0.5) * w, v):
            ax[0].text(xx, max(t, 0.5) * 1.3, f"{t:,}", ha="center", va="bottom", fontsize=7, rotation=90)
    ax[0].set_yscale("log"); ax[0].set_ylim(0.4, 3e10)
    ax[0].set_xticks(x); ax[0].set_xticklabels(CATS_JA if J else CATS, fontsize=8, rotation=15, ha="right")
    ax[0].set_ylabel("状態の数" if J else "number of states"); ax[0].legend(fontsize=8); ax[0].grid(True, axis="y", linewidth=0.3)
    ps = sorted(set(per["A"]) | set(per["B"]))
    xp = np.arange(len(ps))
    for k, s in enumerate("AB"):
        v = [per[s][p] for p in ps]
        ax[1].bar(xp + (k - 0.5) * w, v, w, color=COL[k], label=("段 " if J else "stage ") + s)
        for xx, t in zip(xp + (k - 0.5) * w, v):
            ax[1].text(xx, t, f"{t:,}", ha="center", va="bottom", fontsize=8)
    ax[1].set_xticks(xp); ax[1].set_xticklabels([str(p) for p in ps])
    ax[1].set_xlabel("形の周期（歩）" if J else "period of the shape (steps)")
    ax[1].set_ylabel("40 歩残った状態の数" if J else "states kept for 40 steps"); ax[1].legend(fontsize=8); ax[1].grid(True, axis="y", linewidth=0.3)
    fig.suptitle("図 A2　2×2×2 で、マスの値を i^a (1+i)^n に限った状態の全数の数え上げ。残った状態の形の周期は 1 か 2 だけ" if J else
                 "Fig. A2  Enumeration of all 2x2x2 states whose cells are i^a (1+i)^n. The shapes that are kept have period 1 or 2 only", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, "figure_a2_enumeration_of_2x2x2_states_outcomes_and_period_of_the_shape", lang)

# ------------------------------------------------------------------ A3
say("\n== A3: the 7 exact complex runs, shape class and phase of the whole ==")
S7 = one("analysis_of_the_7_runs_n8_exact_complex_states_readout_defined_first_program_v1_20261226")
rows = read_tsv(S7 / "results/shapes_per_step.tsv")
runs = []
by = collections.defaultdict(dict)
for r in rows:
    if r["run"] not in runs: runs.append(r["run"])
    by[r["run"]][int(r["tau"])] = r
NS = 25
a3_rows = []
kinds = {}
for run in runs:
    cl = [by[run][t]["R1_shape_class"] for t in sorted(by[run])]
    kinds[run] = len(set(cl))
    say(f"   {run}: steps {len(cl)}; shape classes over all steps: {kinds[run]}; cells not zero at steps 0 and 1: {by[run][0]['cells_not_zero']}, {by[run][1]['cells_not_zero']}")
    for t in range(NS):
        r = by[run][t]
        a3_rows.append([run, t, r["R1_shape_class"], r["R2_phase_of_the_first_cell_in_eighths"], r["cells_not_zero"]])
write_tsv("a3_shape_class_and_phase_steps_0_to_24.tsv", ["run", "tau", "shape_class", "phase_of_the_first_cell_in_eighths_of_a_turn", "cells_not_zero"], a3_rows)
for lang in ("ja", "en"):
    set_lang(lang); J = lang == "ja"
    fig, ax = plt.subplots(2, 1, figsize=(13, 6.6))
    for a, col, ttl in zip(ax, ["R1_shape_class", "R2_phase_of_the_first_cell_in_eighths"],
                           [("形の種類の番号（全体に掛かる 1 つの数を除いた状態）" if J else "shape class (state with the overall number removed)"),
                            ("最初の 0 でないマスの位相（1/8 回転の単位。値の無い歩は空欄）" if J else "phase of the first non-zero cell (in eighths of a turn; blank where there is no value)")]):
        M = np.full((len(runs), NS), np.nan)
        for i, run in enumerate(runs):
            for t in range(NS):
                s = by[run][t][col]
                try:
                    M[i, t] = float(s)
                except ValueError:
                    pass
        a.imshow(M, aspect="auto", cmap="viridis", vmin=0, vmax=7, alpha=0.55)
        for i in range(len(runs)):
            for t in range(NS):
                if not math.isnan(M[i, t]):
                    a.text(t, i, f"{int(M[i, t])}", ha="center", va="center", fontsize=9)
        a.set_yticks(range(len(runs)))
        a.set_yticklabels([f"{run[:34]}  ({kinds[run]})" for run in runs], fontsize=7)
        a.set_xticks(range(NS)); a.set_title(ttl, fontsize=10)
    ax[1].set_xlabel("歩 τ" if J else "step τ")
    fig.suptitle("図 A3　厳密な複素数の状態 7 本（N = 8、1,000 歩）。かっこの中は 1,001 歩全体での形の種類の数" if J else
                 "Fig. A3  The 7 exact complex states (N = 8, 1,000 steps). In parentheses: number of shape classes over all 1,001 steps", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, "figure_a3_the_7_exact_complex_runs_shape_class_and_phase_of_the_whole_steps_0_to_24", lang)

# ------------------------------------------------------------------ A5
say("\n== A5: mantissa bits and gap between the largest and the smallest cell ==")
R4 = one("review_of_the_4_octonion_runs_n8_plate_j_along_e_j_with_a_seed_in_the_initial_value_*_v1_20261227")
R2 = one("review_of_the_2_octonion_runs_n8_plate_j_along_e_j_commuting_real_tables_*_v1_20261227")
rows4 = read_tsv(R4 / "data/per_step.tsv")
rows2 = read_tsv(R2 / "data/per_step.tsv")
seed = collections.defaultdict(list)
for r in rows4:
    seed[r["run"]].append((int(r["tau"]), int(r["largest_mantissa_bits"]), r["gap_in_bits_between_the_largest_and_the_smallest_cell"]))
noseed_ok = {}
for r in rows2:
    noseed_ok.setdefault(r["set"], [0, 0])
    noseed_ok[r["set"]][0] += 1
    noseed_ok[r["set"]][1] += int(r["cells_with_mantissa_not_1_bit"]) != 0
a5_rows = []
for run, v in seed.items():
    full = next((t for t, b, g in v if b >= 576), None)
    zeros = sum(1 for t, b, g in v if float(g) == 0)
    say(f"   {run}: steps {len(v)}; bits at steps 0..6: {[b for t, b, g in v[:7]]}; first step with 576 bits: {full}; steps with gap 0 (not drawn on the log axis): {zeros}; gap at step 1000: {v[-1][2]}")
    for t, b, g in v:
        a5_rows.append([run, t, b, g])
for s, (n, bad) in noseed_ok.items():
    say(f"   no seed, {s}: steps {n}; steps with a cell whose mantissa is not 1 bit: {bad}")
write_tsv("a5_mantissa_bits_and_gap_seeded_runs.tsv", ["run", "tau", "largest_mantissa_bits", "gap_in_bits_between_the_largest_and_the_smallest_cell"], a5_rows)
write_tsv("a5_runs_without_seed_steps_with_mantissa_not_1_bit.tsv", ["set", "steps", "steps_with_a_cell_whose_mantissa_is_not_1_bit"], [[s, n, bad] for s, (n, bad) in noseed_ok.items()])


def short(run):
    return run.replace("_plus_2_to_the_minus_8_in_cell_0_1_1", "").replace("_", " ")


for lang in ("ja", "en"):
    set_lang(lang); J = lang == "ja"
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for ci, (run, v) in enumerate(seed.items()):
        ax[0].plot([t for t, b, g in v[:13]], [b for t, b, g in v[:13]], "o-", color=COL[ci], linewidth=1.2, markersize=4, label=short(run))
        tg = [(t, float(g)) for t, b, g in v if float(g) > 0]
        ax[1].plot([t for t, g in tg], [g for t, g in tg], color=COL[ci], linewidth=1.0, label=short(run))
    for k, (s, (n, bad)) in enumerate(noseed_ok.items()):
        if bad == 0:
            ax[0].plot(range(13), [1] * 13, "s--", color=COL[4 + k], linewidth=1.0, markersize=3,
                       label=("種なし " if J else "no seed ") + s[:5].replace("_", " "))
    ax[0].axhline(576, color="k", linewidth=0.7); ax[0].text(12, 576, " 576", va="bottom", ha="right", fontsize=8)
    ax[0].set_yscale("log", base=2); ax[0].set_ylim(0.7, 1200); ax[0].set_xticks(range(13)); ax[0].grid(True, linewidth=0.3)
    ax[0].set_xlabel("歩 τ" if J else "step τ"); ax[0].set_ylabel("いちばん長い仮数部のビット数" if J else "largest number of mantissa bits")
    ax[0].legend(fontsize=7)
    ax[1].set_yscale("log"); ax[1].grid(True, linewidth=0.3); ax[1].set_xlim(0, 1000)
    ax[1].set_xlabel("歩 τ" if J else "step τ")
    ax[1].set_ylabel("最大のセルと最小のセルの大きさの開き（ビット）" if J else "gap between the largest and the smallest cell (bits)")
    ax[1].legend(fontsize=7)
    fig.suptitle("図 A5　八元数のセル、N = 8、精度 576 ビット。和が 1 項にまとまる初期値（種なし）は 1 ビットのまま、種を 1 セルに入れると 5 歩目で 576 ビットを使い切る" if J else
                 "Fig. A5  Octonion cells, N = 8, precision 576 bits. Initial values whose sum collapses to one term (no seed) stay at 1 bit; with a seed in one cell all 576 bits are used at step 5", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, "figure_a5_mantissa_bits_per_step_and_gap_between_the_largest_and_the_smallest_cell", lang)

# ------------------------------------------------------------------ A6
say("\n== A6: parts not zero, by plate, at the picked steps ==")
rows = read_tsv(R4 / "data/parts_by_plate_at_picked_steps.tsv")
pp = collections.defaultdict(list); steps = []; runs6 = []
for r in rows:
    t = int(r["tau"])
    if t not in steps: steps.append(t)
    if r["run"] not in runs6: runs6.append(r["run"])
    pp[(r["run"], t, int(r["plate_j"]))].append((int(r["cells"]), r["parts_not_zero"]))
steps.sort()
a6_rows = []
for run in runs6:
    for t in steps:
        for j in range(8):
            v = sorted(pp[(run, t, j)], reverse=True)
            a6_rows.append([run, t, j, " | ".join(f"{{{p.replace(' ', ',')}}} x{c}" for c, p in v)])
write_tsv("a6_parts_not_zero_by_plate_at_picked_steps.tsv", ["run", "tau", "plate_j", "sets_of_parts_not_zero_with_number_of_cells"], a6_rows)
say(f"   runs {len(runs6)}; picked steps {steps}")
for lang in ("ja", "en"):
    set_lang(lang); J = lang == "ja"
    fig, ax = plt.subplots(2, 2, figsize=(15, 9))
    for a, run in zip(ax.ravel(), runs6):
        a.set_xlim(-0.5, len(steps) - 0.5); a.set_ylim(7.5, -0.5)
        for xi, t in enumerate(steps):
            for j in range(8):
                v = sorted(pp[(run, t, j)], reverse=True)
                txt = "\n".join("{" + p.replace(" ", ",") + "}" for c, p in v) if v else "-"
                n = len(v)
                a.add_patch(plt.Rectangle((xi - 0.5, j - 0.5), 1, 1, facecolor=("#ffffff" if n <= 1 else "#ffe9c4"), edgecolor="#999999", linewidth=0.4))
                a.text(xi, j, txt, ha="center", va="center", fontsize=6.5 if n <= 1 else 5)
        a.set_xticks(range(len(steps))); a.set_xticklabels([str(t) for t in steps], fontsize=8)
        a.set_yticks(range(8)); a.set_title(short(run), fontsize=9)
        a.set_xlabel("歩 τ" if J else "step τ"); a.set_ylabel("板 j" if J else "plate j")
    fig.suptitle("図 A6　板ごとの、0 でない成分の番号の組（色つきのますは、同じ板に組が 2 種類以上ある歩）" if J else
                 "Fig. A6  Sets of non-zero parts, by plate (shaded: more than one kind of set in the same plate at that step)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save(fig, "figure_a6_parts_not_zero_by_plate_at_picked_steps_4_runs_with_a_seed", lang)

# ------------------------------------------------------------------ A7
say("\n== A7: angles that stopped and the multiplier of the angle ==")
CW = one("count_whether_the_angle_is_multiplied_by_3_at_every_step_*_v1_20261227")
KS = ["-3", "-2", "-1", "+1", "+2", "+3"]
pc = {}
for f in sorted((CW / "data").glob("per_cell_*.tsv")):
    pc[f.stem.replace("per_cell_", "")] = read_tsv(f)
set2 = next(k for k in pc if k.startswith("set_2")); set1 = next(k for k in pc if k.startswith("set_1"))
stopped = [r for r in pc[set2] if r["stopped"] == "1"]
ang = collections.Counter((int(r["j"]), round(float(r["stopped_angle_degrees_0_to_180"]), 6)) for r in stopped)
first = [int(r["first_step_of_the_stop"]) for r in stopped]
say(f"   {set2}: cells stopped {len(stopped)} of {len(pc[set2])}; different angles (6 decimals) {len(set(a for j, a in ang))}; first step of the stop {min(first)} to {max(first)}")
for j in range(8):
    say(f"      plate {j}: " + ", ".join(f"{a:.6f} x{n}" for (jj, a), n in sorted(ang.items()) if jj == j))
write_tsv("a7_stopped_angles_by_plate_set_2.tsv", ["plate_j", "stopped_angle_degrees_rounded_to_6_decimals", "cells"], [[j, f"{a:.6f}", n] for (j, a), n in sorted(ang.items())])
write_tsv("a7_first_step_of_the_stop_set_2.tsv", ["first_step_of_the_stop", "cells"], [[k, v] for k, v in sorted(collections.Counter(first).items())])


def rk(rows, sel):
    out = {}
    for k in KS:
        v = [float(r[f"R_k_{k}"]) for r in rows if sel(r) and r[f"R_k_{k}"] != "nan"]
        out[k] = (float(np.median(v)), min(v), max(v), len(v))
    return out


def moving(r):
    return r["angle_at_every_step_from_300"] == "1" and r["stopped"] == "0"


rk2 = rk(pc[set2], lambda r: moving(r) and int(r["j"]) in (0, 1))
rk1 = rk(pc[set1], moving)
rk_rows = []
for name, d in ((set2 + " plates 0 and 1", rk2), (set1 + " all cells with an angle", rk1)):
    for k in KS:
        say(f"   R_k {name}, k = {k}: median {d[k][0]:.6f}, min {d[k][1]:.6f}, max {d[k][2]:.6f}, cells {d[k][3]}")
        rk_rows.append([name, k, f"{d[k][0]:.6f}", f"{d[k][1]:.6f}", f"{d[k][2]:.6f}", d[k][3]])
write_tsv("a7_multiplier_test_r_k.tsv", ["cells", "k", "median", "min", "max", "number_of_cells"], rk_rows)
for lang in ("ja", "en"):
    set_lang(lang); J = lang == "ja"
    fig, ax = plt.subplots(1, 3, figsize=(15, 5))
    js = [j for (j, a) in ang]; as_ = [a for (j, a) in ang]; ns = [ang[k] for k in ang]
    ax[0].scatter(js, as_, s=[6 * n for n in ns], color=COL[0], alpha=0.7, edgecolor="k", linewidth=0.4)
    for (j, a), n in ang.items():
        ax[0].text(j + 0.18, a, f"{a:.3f} ×{n}", fontsize=6.5, va="center")
    ax[0].set_xlim(-0.6, 8.6); ax[0].set_ylim(0, 180); ax[0].set_yticks(range(0, 181, 30)); ax[0].set_xticks(range(8)); ax[0].grid(True, linewidth=0.3)
    ax[0].set_xlabel("板 j" if J else "plate j"); ax[0].set_ylabel("止まった角（度、0〜180）" if J else "stopped angle (degrees, 0 to 180)")
    ax[0].set_title((f"set_2：止まったセル {len(stopped)} / {len(pc[set2])}" if J else f"set_2: cells stopped {len(stopped)} of {len(pc[set2])}"), fontsize=10)
    ax[1].hist(first, bins=range(min(first), max(first) + 2), color=COL[0])
    ax[1].set_xlabel("止まった歩（幅が 1e-6 度より小さくなった最初の歩）" if J else "first step of the stop (width below 1e-6 degrees)")
    ax[1].set_ylabel("セルの数" if J else "cells"); ax[1].grid(True, linewidth=0.3)
    ax[1].set_title("set_2", fontsize=10)
    x = np.arange(len(KS)); w = 0.38
    for k, (lab, d) in enumerate(((("set_2 の板 0・1" if J else "set_2, plates 0 and 1"), rk2), (("set_1 の角のあるセル全部" if J else "set_1, all cells with an angle"), rk1))):
        med = [d[q][0] for q in KS]
        lo = [d[q][0] - d[q][1] for q in KS]; hi = [d[q][2] - d[q][0] for q in KS]
        ax[2].bar(x + (k - 0.5) * w, med, w, color=COL[k], yerr=[lo, hi], capsize=2, error_kw={"linewidth": 0.7}, label=f"{lab} ({d[KS[0]][3]})")
    ax[2].set_xticks(x); ax[2].set_xticklabels(KS); ax[2].set_ylim(0, 1.05); ax[2].grid(True, axis="y", linewidth=0.3)
    ax[2].set_xlabel("倍率 k（角(τ+1) − k × 角(τ) が一定かを見る）" if J else "multiplier k (is angle(τ+1) - k × angle(τ) constant?)")
    ax[2].set_ylabel("一致の度合い R_k（中央値。ひげは最小と最大）" if J else "R_k (median; whiskers: min and max)")
    ax[2].legend(fontsize=8)
    fig.suptitle("図 A7　実数部に種を 1 セル入れた八元数の走行 2 本（N = 8、1,000 歩）。止まった角の値と、動いている角の倍率（歩 300〜999）" if J else
                 "Fig. A7  The 2 octonion runs with a seed in the real part of one cell (N = 8, 1,000 steps). Values of the angles that stopped, and the multiplier of the moving angles (steps 300 to 999)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, "figure_a7_angles_that_stopped_by_plate_first_step_of_the_stop_and_multiplier_of_the_angle", lang)

# ------------------------------------------------------------------ list of files
say(f"\nfinished {datetime.datetime.now():%Y-%m-%d %H:%M:%S}: ok")
LOG.close()
with open(HERE / "sha256.tsv", "w") as f:
    f.write("sha256\tfile\n")
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and p.name not in ("sha256.tsv",) and "__pycache__" not in p.parts:
            f.write(f"{sha(p)}\t{p.relative_to(HERE)}\n")
