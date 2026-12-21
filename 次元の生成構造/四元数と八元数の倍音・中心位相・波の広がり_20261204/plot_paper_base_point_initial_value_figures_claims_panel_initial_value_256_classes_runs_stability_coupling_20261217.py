#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figures for the paper draft of 2026-12-17 (an initial value that can be used as a base point:
a stable period-2 sign array of 2x2x2 on the same 8 cells of every 8x8x8 block; no seed).

All labels are in English (as in the figures of the paper of 2026-12-16).

  fig1_claims_panel            the claims on one sheet, coloured by how each was confirmed
  fig1_claims_panel_ja         the same sheet in Japanese (for the Japanese version of the paper)
  fig2_initial_value           the 2x2x2 array over 3 steps, where it is put in a block, the blocks
  fig3_256_sign_arrays         what Tri does to the 256 sign arrays of 2x2x2, and the 40 arrays on a periodic orbit
  fig5_runs_without_seed       N = 8, 64, 512: number of nonzero cells and bit length of the common exponent at every step
  fig6_first_order_stability   8x8x8: the 512 directions at six states (grow / kept / vanish / reading / magnitude)
  fig7_coupling                couplings of one cell in one Tri step (N = 64 by shared indices; N = 8 .. 512)

Inputs: saved result files of the check programs (results/*.txt, parsed here) and saved run records (trajectory.tsv).
No number is typed in by hand except the cells of the example array, which are read from the result file too.
The only computation done here is Tri of the 2x2x2 example array in exact integers (fig2) and the counts
6n^2 - n, 2n, 4n drawn as lines next to the computed points (fig6).
No random numbers, no normalization, no division of the state.
Every plotted number is written to a .tsv with the name of the figure.

Usage:  python3 <this file>      (run again after the N = 512 run has finished; it reads what exists)
Output: results/paper_base_point_initial_value_figures_20261217/
"""
import ast
import csv
import pathlib
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.patches import Rectangle

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"
RUNS = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
OUT = RES / "paper_base_point_initial_value_figures_20261217"
F256 = RES / "check_all_256_sign_arrays_2x2x2_equal_magnitude_tri_orbits_and_stability_exact_integers_20261216.txt"
FCOM = RES / "check_stable_period_2_sign_arrays_versus_the_8_cell_state_of_the_seed_runs_do_the_two_slices_commute_and_square_invariants_20261217.txt"
FCNT = RES / "check_count_of_freedoms_of_the_n_cubed_array_that_do_not_depend_on_the_reading_and_of_those_kept_by_tri_exact_integers_20261217.txt"
FCPL = RES / "check_coupling_values_of_one_cell_in_one_tri_step_for_n_8_64_128_256_512_period_2_array_in_all_blocks_exact_integers_20261216.txt"
FSEC = RES / "check_first_order_multipliers_of_the_state_all_ones_times_8x8x8_content_for_any_number_of_blocks_by_sectors_exact_integers_20261217.txt"
FC64 = RES / "check_n64_coupling_of_one_cell_to_every_other_cell_in_one_tri_step_state_with_period_2_array_in_all_512_blocks_exact_integers_20261216.txt"
RUN8 = RUNS / "n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216"
RUN64 = RUNS / "n64_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_512_blocks_no_seed_to_40000_20261216"
RUN512 = RUNS / "n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216"

BLUE, RED, ORANGE, GREEN, PURPLE, TEAL, BROWN, INK = ["#4C78A8", "#E45756", "#F58518", "#54A24B", "#B279A2", "#72B7B2", "#9D755D", "#333333"]
GRAY, LIGHT = "#8C8C8C", "#D9D9D9"
plt.rcParams.update({
    "font.family": "Hiragino Sans", "axes.unicode_minus": False, "font.size": 10, "axes.titlesize": 10.5,
    "axes.labelsize": 10, "legend.fontsize": 8.5, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "figure.dpi": 110, "savefig.dpi": 200, "axes.grid": True, "grid.alpha": 0.25, "grid.linestyle": "--",
})
R2 = range(2)


def save(fig, name, header, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.png", bbox_inches="tight")
    plt.close(fig)
    with open(OUT / f"{name}.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)
    print("wrote", name)


# ---------------------------------------------------------------- inputs
def read_256():
    t = F256.read_text(encoding="utf-8")
    m = re.search(r"zero (\d+), all cells of equal magnitude again (\d+), unequal magnitudes (\d+)", t)
    head = dict(zero=int(m[1]), equal=int(m[2]), unequal=int(m[3]))
    classes = []
    for m in re.finditer(r"^  period (\d): \(([^)]*)\): (\d+) arrays; example cells \([^)]*\) = \(([^)]*)\)\s+sum = (-?\d+)", t, re.M):
        classes.append(dict(period=int(m[1]), spectrum=tuple(float(x) for x in m[2].split(",")), arrays=int(m[3]),
                            example=tuple(int(x) for x in m[4].split(",")), sum=int(m[5])))
    return head, classes


def read_commute():
    rows = []
    for line in FCOM.read_text(encoding="utf-8").splitlines():
        p = [x.strip() for x in line.split(" | ")]
        if len(p) == 10 and p[0] in ("1", "2"):
            rows.append(dict(period=int(p[0]), sum=int(p[1]), commute=(p[2] == "True"), I1=int(p[3]), I2=int(p[4]),
                             I1_after=int(p[5]), I2_after=int(p[6]), arrays=int(p[8]), example=ast.literal_eval(p[9])))
    return rows


def read_counts():
    out = []
    blocks = re.split(r"\n\n", FCNT.read_text(encoding="utf-8"))
    for b in blocks:
        first = b.strip().splitlines()[0] if b.strip() else ""
        if not first.startswith("8x8x8:"):
            continue
        m = re.search(r"common magnitude (\d+) \(multiplier [^)]*\); orbit (\d+) \(multiplier 1\); other directions with \|multiplier\| > 1: (\d+); = 1: (\d+); < 1: (\d+)", b)
        k = re.search(r"exact\): (\d+) of the (\d+)", b)
        if not m:
            continue
        out.append(dict(state=first[len("8x8x8:"):].strip(), magnitude=int(m[1]), reading=int(m[2]), grow=int(m[3]),
                        kept_float=int(m[4]), vanish=int(m[5]), kept_exact=int(k[1]), free=int(k[2])))
    return out


def read_coupling():
    rows = []
    for line in FCPL.read_text(encoding="utf-8").splitlines()[1:]:
        p = [x.strip() for x in line.split(" | ")]
        if len(p) == 7:
            rows.append(dict(N=int(p[0]), n=int(p[1]), cells=int(p[2]), nonzero=int(p[3]), values=ast.literal_eval(p[4])))
    return rows


def read_coupling_n64():
    t = FC64.read_text(encoding="utf-8")
    blk = t.split("target:")[1]
    title = blk.splitlines()[0].strip()
    rows = []
    sec = blk.split("shared full indices")[1].split("only the")[0]
    for line in sec.splitlines()[1:]:
        p = [x.strip() for x in line.split(" | ")]
        if len(p) == 4:
            rows.append(dict(shared=int(p[0]), cells=int(p[1]), nonzero=int(p[2]), values=ast.literal_eval(p[3])))
    return title, rows


def read_traj(path):
    tau, nz, eb = [], [], []
    with open(path, encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            tau.append(int(row["tau"])); nz.append(int(row["nz"])); eb.append(int(row["E_bitlen"]))
    return tau, nz, eb


def runs_of(folder):
    return sorted(p.parent.name for p in folder.glob("*/trajectory.tsv"))


# ---------------------------------------------------------------- small exact Tri (fig2)
def tri(T):
    return [[[sum(T[i][p][q] * T[q][j][r] * T[r][p][k] for p in R2 for q in R2 for r in R2)
              for k in R2] for j in R2] for i in R2]


def arr(s):
    return [[[s[4 * i + 2 * j + k] for k in R2] for j in R2] for i in R2]


# ---------------------------------------------------------------- figures
def fig2(stable_example):
    T0 = arr(stable_example)
    states = [T0, tri(T0)]
    states.append(tri(states[1]))
    fig = plt.figure(figsize=(12.6, 8.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.62, 1.0], hspace=0.16, wspace=0.12)
    ax = fig.add_subplot(gs[0, :]); ax.set_axis_off(); ax.set_aspect("equal")
    rows = []
    for s, T in enumerate(states):
        mag = abs(T[0][0][0])
        x0 = s * 7.0
        for j in R2:
            for i in R2:
                for k in R2:
                    v = T[i][j][k]
                    flip = (v > 0) != (states[0][i][j][k] > 0)
                    ax.add_patch(Rectangle((x0 + j * 2.35 + k, 1 - i), 0.96, 0.96, facecolor=BLUE if v > 0 else RED,
                                           edgecolor=INK if flip else "white", linewidth=2.2 if flip else 0.5, alpha=0.85))
                    ax.text(x0 + j * 2.35 + k + 0.48, 1 - i + 0.48, "+" if v > 0 else "−", ha="center", va="center", color="white", fontsize=15)
                    rows.append([s, i, j, k, v])
            ax.text(x0 + j * 2.35 + 1.0, 2.2, f"j = {j}", ha="center", fontsize=9)
            ax.text(x0 + j * 2.35 - 0.2, 1.48, "i=0", ha="right", va="center", fontsize=7.5) if j == 0 else None
            ax.text(x0 + j * 2.35 - 0.2, 0.48, "i=1", ha="right", va="center", fontsize=7.5) if j == 0 else None
        ax.text(x0 + 2.15, 2.75, f"step {s}:  every cell = ±{mag}", ha="center", fontsize=10)
        if s < 2:
            ax.annotate("", xy=(x0 + 6.3, 1.0), xytext=(x0 + 5.1, 1.0), arrowprops=dict(arrowstyle="->", color=INK, lw=1.5))
            ax.text(x0 + 5.7, 1.3, "Tri", ha="center", fontsize=10)
    ax.text(0, -0.75, "blue +, red −;  black frame: sign differs from step 0 (the 4 cells with i ≠ k).\n"
            "One step = (magnitude m → 4 m³) × (sign a_i a_k, a = (1, −1)).  Step 2 has the signs of step 0.", fontsize=9, va="top")
    ax.set_xlim(-0.9, 19.0); ax.set_ylim(-1.75, 3.3)
    ax.set_title("(a) the 2×2×2 sign array " + str(tuple(stable_example)) + ", cells in order ijk = 000 … 111", loc="left")

    ax = fig.add_subplot(gs[1, 0]); ax.set_aspect("equal"); ax.grid(False)
    cols = {(2, 3): LIGHT, (4, 5): LIGHT, (6, 7): BLUE}
    for P, c in cols.items():
        for i in P:
            for k in P:
                ax.add_patch(Rectangle((k, 7 - i), 1, 1, facecolor=c, edgecolor="white", alpha=0.9 if c == BLUE else 1.0))
    for g in range(9):
        ax.plot([0, 8], [g, g], color=GRAY, lw=0.4); ax.plot([g, g], [0, 8], color=GRAY, lw=0.4)
    ax.set_xlim(0, 8); ax.set_ylim(0, 8)
    ax.set_xticks([x + 0.5 for x in range(8)]); ax.set_xticklabels(range(8))
    ax.set_yticks([y + 0.5 for y in range(8)]); ax.set_yticklabels(range(7, -1, -1))
    ax.set_xlabel("inner index k"); ax.set_ylabel("inner index i")
    ax.set_title("(b) inside one 8×8×8 block, slices j = 0 and j = 1", loc="left")
    ax.text(0.15, 7.85, "blue: the 2×2 cells used (pair {6,7})\ngray: the other two choices ({2,3}, {4,5})\nwhite: 0;  slices j = 2 … 7: all 0",
            fontsize=8.5, va="top", bbox=dict(facecolor="white", edgecolor="none", alpha=0.85))

    ax = fig.add_subplot(gs[1, 1]); ax.set_aspect("equal"); ax.set_axis_off()
    nb = 4
    for a in range(nb):
        for b in range(nb):
            ax.add_patch(Rectangle((b * 1.0, a * 1.0), 0.92, 0.92, facecolor="white", edgecolor=GRAY, lw=0.6))
            ax.add_patch(Rectangle((b * 1.0 + 0.66, a * 1.0 + 0.03), 0.23, 0.23, facecolor=BLUE, edgecolor="none"))
    ax.set_xlim(-0.1, nb + 0.1); ax.set_ylim(-1.75, nb + 0.1)
    ax.text(0, -0.2, "the same 8 cells in every block (block numbers are not places)\n"
            "N = 8n,  n³ blocks,  8n³ nonzero cells\n"
            "N = 8: 1 block, 8 cells\nN = 64: 512 blocks, 4,096 cells\nN = 512: 262,144 blocks, 2,097,152 cells", fontsize=9, va="top")
    ax.set_title("(c) the blocks (drawn for two of the three indices)", loc="left")
    save(fig, "fig2_initial_value", ["step", "i", "j", "k", "value"], rows)


def fig3(head, classes, com):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.1), gridspec_kw=dict(width_ratios=[1.0, 1.25], wspace=0.5))
    ax = axes[0]
    names = ["all cells become 0", "magnitudes no longer equal", "magnitudes stay equal\n(on a periodic orbit)"]
    vals = [head["zero"], head["unequal"], head["equal"]]
    cs = [LIGHT, GRAY, BLUE]
    y = [2, 1, 0]
    ax.barh(y, vals, color=cs, height=0.55)
    for yy, v in zip(y, vals):
        ax.text(v + 3, yy, str(v), va="center")
    ax.set_yticks(y); ax.set_yticklabels(names); ax.set_xlim(0, 215); ax.set_xlabel("number of sign arrays (256 in all)")
    ax.grid(axis="y", visible=False)
    ax.set_title("(a) Tri of the 256 sign arrays of 2×2×2", loc="left")

    ax = axes[1]
    key = lambda c: (c["period"], len([x for x in c["spectrum"] if x > 1.5]))
    cl = sorted(classes, key=key)
    rows, labels, widths, colors = [], [], [], []
    for c in cl:
        grow = len([x for x in c["spectrum"] if x > 1.5]) - 1
        van = len([x for x in c["spectrum"] if x < 0.5])
        match = [r for r in com if r["period"] == c["period"]]
        ex = arr(c["example"])
        exrow = next(r for r in com if tuple(r["example"]) == tuple(c["example"])) if any(tuple(r["example"]) == tuple(c["example"]) for r in com) else None
        stable = (c["period"] == 2 and grow == 0)
        if c["period"] == 2:
            sub = [r for r in match if (r["commute"] is False) == stable]
        else:
            sub = []
        ncomm = "slices do not commute; I1 = I2 = 0" if stable else ("slices commute" if c["period"] == 2 else "slices commute")
        lab = f"period {c['period']}: grow {grow}, vanish {van}"
        labels.append(lab); widths.append(c["arrays"]); colors.append(BLUE if stable else (RED if grow > 0 else GRAY))
        rows.append([c["period"], c["spectrum"], c["arrays"], grow, van, c["example"], c["sum"]])
    y = list(range(len(cl) - 1, -1, -1))
    ax.barh(y, widths, color=colors, height=0.55)
    for yy, w, c, col in zip(y, widths, cl, colors):
        grow = len([x for x in c["spectrum"] if x > 1.5]) - 1
        note = f"used in this paper; only these have slices M0, M1\n      that do not commute, and I1 = I2 = 0" if col == BLUE else ("a perturbation grows" if grow > 0 else "4 directions vanish")
        ax.text(w + 0.4, yy, f"{w}   {note}", va="center", fontsize=9)
    ax.set_yticks(y); ax.set_yticklabels(labels); ax.set_xlim(0, 40); ax.set_xlabel("number of sign arrays")
    ax.grid(axis="y", visible=False)
    ncom = sum(r["arrays"] for r in com if not r["commute"])
    nz = sum(r["arrays"] for r in com if r["I1"] == 0 and r["I2"] == 0)
    assert ncom == nz and all((not r["commute"]) == (r["I1"] == 0 and r["I2"] == 0) for r in com)
    ax.set_title(f"(b) the {head['equal']} arrays on a periodic orbit: multipliers of a\nperturbation over one period (besides the common magnitude)", loc="left")
    save(fig, "fig3_256_sign_arrays", ["period", "multipliers_over_one_period", "arrays", "growing_besides_magnitude", "vanishing", "example", "sum"],
         rows + [["zero", "", head["zero"], "", "", "", ""], ["unequal", "", head["unequal"], "", "", "", ""]]
         + [[f"commute={r['commute']}", f"I1={r['I1']} I2={r['I2']}", r["arrays"], "", "", r["example"], r["sum"]] for r in com])


def fig4():
    sets = [("N = 8", RUN8, runs_of(RUN8)), ("N = 64", RUN64, runs_of(RUN64))]
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 6.2), sharex="col", gridspec_kw=dict(hspace=0.12, wspace=0.36))
    rows, info = [], {}
    for col, (name, folder, runs) in enumerate(sets):
        nzs, last = set(), None
        for r in runs:
            tau, nz, eb = read_traj(folder / r / "trajectory.tsv")
            nzs |= set(nz)
            axes[0][col].plot(tau, nz, color=BLUE, lw=2)
            axes[1][col].plot(tau, eb, color=INK, lw=2)
            rows.append([name, r, tau[0], tau[-1], min(nz), max(nz), eb[-1]])
            last = tau[-1]
        info[name] = (len(runs), last, sorted(nzs))
        axes[0][col].set_title(f"{name}: {len(runs)} runs, {last:,} steps\nnonzero cells always {', '.join(f'{v:,}' for v in sorted(nzs))}", loc="left", fontsize=10)
    tau_all, nz_all, eb_all, parts = [], [], [], []
    for part in ("first_10_steps", "continue_10_to_100", "continue_80_to_100"):
        p = RUN512 / part / "trajectory.tsv"
        if p.exists():
            tau, nz, eb = read_traj(p)
            parts.append(f"{part}: tau {tau[0]}..{tau[-1]}")
            axes[0][2].plot(tau, nz, color=BLUE, lw=2, marker="o", ms=3)
            axes[1][2].plot(tau, eb, color=INK, lw=2, marker="o", ms=3)
            tau_all += tau; nz_all += nz; eb_all += eb
            rows.append(["N = 512", part, tau[0], tau[-1], min(nz), max(nz), eb[-1]])
    info["N = 512"] = (1, max(tau_all), sorted(set(nz_all)))
    axes[0][2].set_title(f"N = 512: 1 run, steps 0 … {max(tau_all)}\nnonzero cells always {', '.join(f'{v:,}' for v in sorted(set(nz_all)))}", loc="left", fontsize=10)
    for col in range(3):
        a = axes[0][col]
        v = info[["N = 8", "N = 64", "N = 512"][col]][2]
        a.set_ylim(0, max(v) * 1.5)
        a.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
        axes[1][col].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
        if col == 0:
            a.set_ylabel("number of nonzero cells")
            axes[1][col].set_ylabel("bit length of the\ncommon exponent of 2")
        axes[1][col].set_xlabel("step τ (a count of Tri, not a time)")
    axes[1][0].text(0.04, 0.96, "m → 4n³m³ at every step:\nlog2 m → 3 log2 m\n     + (2 + 3 log2 n),\nso the bit length of the\nexponent grows by\nlog2 3 ≈ 1.585 per step",
                    transform=axes[1][0].transAxes, va="top", ha="left", fontsize=8)
    fig.suptitle("No seed, 512-bit mantissa: the number of nonzero cells does not change while the common magnitude keeps growing", x=0.125, y=0.985, ha="left", fontsize=11)
    save(fig, "fig5_runs_without_seed", ["size", "run", "tau_first", "tau_last", "nz_min", "nz_max", "E_bitlen_last"], rows)
    return info


def fig5(counts):
    short = {"stable period-2": "stable period-2 array on 8 cells\n(this paper)", "unstable period-2": "unstable period-2 array on 8 cells",
             "fixed array": "fixed array (all +1) on 8 cells", "all cells 1": "all 512 cells = 1",
             "multiplication table of the octonions": "octonion multiplication table", "multiplication table of the quaternions": "quaternion multiplication table"}
    sel = []
    for c in counts:
        for k, v in short.items():
            if c["state"].startswith(k):
                sel.append((v, c))
    fig, ax = plt.subplots(figsize=(12.6, 4.3))
    segs = [("vanish", "multiplier < 1 (vanish)", LIGHT), ("kept_float", "multiplier = 1 (kept)", BLUE), ("grow", "multiplier > 1 (grow)", RED),
            ("reading", "moved by a change of reading", TEAL), ("magnitude", "common magnitude", INK)]
    y = list(range(len(sel) - 1, -1, -1))
    left = [0] * len(sel)
    for key, lab, col in segs:
        w = [c[key] for _, c in sel]
        ax.barh(y, w, left=left, color=col, height=0.6, label=lab, edgecolor="white", linewidth=1.5)
        for yy, l, v in zip(y, left, w):
            if v >= 14:
                ax.text(l + v / 2, yy, str(v), ha="center", va="center", fontsize=9, color="white" if col in (BLUE, RED, INK) else INK)
        left = [l + v for l, v in zip(left, w)]
    rows = []
    for yy, (lab, c) in zip(y, sel):
        ax.text(520, yy, f"grow {c['grow']}   kept {c['kept_exact']} (exact)   vanish {c['vanish']}", va="center", fontsize=9.5,
                fontweight="bold" if c["grow"] == 0 and c["kept_exact"] > 0 else "normal")
        rows.append([c["state"], c["vanish"], c["kept_float"], c["kept_exact"], c["grow"], c["reading"], c["magnitude"], c["free"]])
        assert c["vanish"] + c["kept_float"] + c["grow"] + c["reading"] + c["magnitude"] == 512
    ax.set_yticks(y); ax.set_yticklabels([l for l, _ in sel]); ax.set_xlim(0, 735); ax.set_xticks(range(0, 513, 64))
    ax.set_xlabel("the 512 directions of a small perturbation of an 8×8×8 state")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.42, -0.16), ncol=5, frameon=False)
    ax.set_title("First-order multipliers of a perturbation over one period of Tri, divided by the multiplier of the state itself\n"
                 "(state of this paper: all three counts are exact; the other states: kept is exact, grow / vanish from floating-point multipliers)", loc="left", fontsize=10)
    save(fig, "fig6_first_order_stability", ["state", "vanish", "kept_floating", "kept_exact", "grow", "moved_by_reading", "magnitude", "not_depending_on_reading_and_magnitude"], rows)
    return {lab: c for lab, c in sel}


def fig6(cpl, title64, c64):
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.0), gridspec_kw=dict(width_ratios=[1.2, 1, 1], wspace=0.36))
    ax = axes[0]
    xs = [r["shared"] for r in c64]
    small = [sum(v for k, v in r["values"].items() if abs(k) == 16) for r in c64]
    big = [sum(v for k, v in r["values"].items() if abs(k) == 32) for r in c64]
    ax.bar(xs, small, color=BLUE, width=0.6, label="|coupling| = 16 = 2n")
    ax.bar(xs, big, bottom=small, color=ORANGE, width=0.6, label="|coupling| = 32 = 4n", edgecolor="white", linewidth=1.5)
    for r, s, b in zip(c64, small, big):
        ax.text(r["shared"], s + b + 8, f"{s + b}" + (f"\n({s} + {b})" if b else ""), ha="center", fontsize=9)
    ax.set_xticks(xs); ax.set_xticklabels([f"{r['shared']}\n{r['cells']:,}" for r in c64])
    ax.set_xlabel("indices shared with the cell (= 3 − Hamming distance);\nbelow: number of such cells"); ax.set_ylabel("cells with coupling not 0")
    ax.set_ylim(0, 430); ax.legend(loc="upper right"); ax.grid(axis="x", visible=False)
    ax.set_title("(a) N = 64: one cell against all 262,144", loc="left")
    ns = [r["n"] for r in cpl]
    ax = axes[1]
    ax.plot(ns, [6 * n * n - n for n in ns], color=GRAY, lw=1.5, label="6n² − n")
    ax.plot(ns, [r["nonzero"] for r in cpl], "o", color=BLUE, ms=7, label="computed (exact integers)")
    for r in cpl:
        ax.annotate(f"{r['nonzero']:,}", (r["n"], r["nonzero"]), textcoords="offset points", xytext=(6, -11), fontsize=8.5)
    ax.set_xscale("log", base=2); ax.set_yscale("log"); ax.set_xticks(ns); ax.set_xticklabels([str(n) for n in ns])
    ax.set_xlabel("blocks per index n  (N = 8n)"); ax.set_ylabel("cells with coupling not 0"); ax.legend(loc="upper left")
    ax.set_title("(b) how many cells couple", loc="left")
    ax = axes[2]
    ax.plot(ns, [2 * n for n in ns], color=BLUE, lw=1.5); ax.plot(ns, [4 * n for n in ns], color=ORANGE, lw=1.5)
    rows = []
    for r in cpl:
        mags = sorted({abs(k) for k in r["values"]})
        ax.plot([r["n"]] * len(mags), mags, "o", color=INK, ms=6)
        rows.append([r["N"], r["n"], r["cells"], r["nonzero"], 6 * r["n"] ** 2 - r["n"], mags, sum(v for k, v in r["values"].items() if abs(k) == max(mags))])
    ax.text(ns[-1], 2 * ns[-1] * 0.62, "2n", color=INK, ha="right"); ax.text(ns[-1] * 0.72, 4 * ns[-1] * 1.05, "4n", color=INK, ha="right")
    ax.set_xscale("log", base=2); ax.set_yscale("log", base=2); ax.set_xticks(ns); ax.set_xticklabels([str(n) for n in ns])
    ax.set_xlabel("blocks per index n  (N = 8n)"); ax.set_ylabel("|coupling| values that occur")
    ax.set_title("(c) only two magnitudes at every size", loc="left")
    save(fig, "fig7_coupling", ["N", "n", "cells", "nonzero_couplings", "6n^2-n", "magnitudes", "number_with_the_larger_magnitude"],
         rows + [["N=64 shared indices", r["shared"], r["cells"], r["nonzero"], "", r["values"], ""] for r in c64])


def fig1(head, classes, com, info, stab, cpl, lang="en"):
    ja = (lang == "ja")
    KIND = {"run": (BLUE, "保存した走行記録から読んだ" if ja else "read from saved run records"),
            "exact": (GREEN, "整数の厳密計算と、そこからの導出" if ja else "exact computation in integers, and what is derived from it"),
            "none": (GRAY, "本稿では主張しない" if ja else "not claimed in this paper")}
    st = next(c for l, c in stab.items() if "this paper" in l)
    oc = next(c for l, c in stab.items() if "octonion" in l)
    n8, n64, n512 = info["N = 8"], info["N = 64"], info["N = 512"]
    stable = sum(r["arrays"] for r in com if not r["commute"])
    total = head["zero"] + head["equal"] + head["unequal"]
    ns = ", ".join(str(r["N"]) for r in cpl)
    sec = FSEC.read_text(encoding="utf-8")
    mk = re.search(r"kept \(multiplier exactly 1, besides the changes of reading\): (\d+) \+ \(n-1\) \* (\d+)", sec)
    mg = re.search(r"grow \(multiplier > 1\): (\d+) \+ \(n-1\) \* (\d+)", sec)
    assert int(mk[1]) == st["kept_exact"] and int(mk[2]) == 0 and int(mg[1]) == st["grow"] and int(mg[2]) == 0
    if ja:
        items = [
            ("1  初期値", "exact",
             f"2×2×2 の符号配列 {total} 通りのうち、安定な周期 2 の {stable} 個から 1 つを選び、全ての 8×8×8 区画の同じ 8 マスに置く。\n"
             "値は ±1 と 0 だけ。乱数を使わない。走行を経ずに置ける。"),
            ("2  種なしで崩れない", "run",
             f"N = 8：{n8[0]} 本 × {n8[1]:,} 歩、N = 64：{n64[0]} 本 × {n64[1]:,} 歩、N = 512：1 本、0 〜 {n512[1]} 歩。\n"
             f"全ての歩で 0 でないマスは {n8[2][0]:,} / {n64[2][0]:,} / {n512[2][0]:,} 個。保存した状態は、同じマス・互いに同じ大きさ・予想どおりの符号。"),
            ("3  固い理由", "exact",
             "N = 8n、大きさ 1 で Tri(T)_ijk = 4n³ · a_i a_k · T_ijk（a の −1 は各区画に 1 個、計 n 個。N = 8 では 4 倍で −1 は 1 個）。\n"
             "札を混ぜると反交換する対になり、2 行で導ける。基底を置かずに読めば、この状態は 1 歩ごとに、共通の大きさを除いて自分に戻る。"),
            ("4  小さな乱れへの強さ（1 次、区画の数によらない）", "exact",
             f"8×8×8：読み方にも大きさにもよらない {st['free']} 方向のうち、増える {st['grow']}・残る {st['kept_exact']}・消える {st['vanish']}（厳密な階数計算。ジョルダン細胞なし）。N = 8n でも増える {mg[2]}・残る {mk[1]}。\n"
             f"残る {mk[1]} は 0 でない 2×2 部分のトレース 2 つと I1 の微分。比較：八元数の積表は増える {oc['grow']}・残る {oc['kept_exact']}・消える {oc['vanish']}（増える・消えるは浮動小数点）。"),
            ("5  この状態で読めないもの", "exact",
             f"1 マスの 1 歩での結合の大きさは 0・2n・4n だけ（N = {ns}）。0 でないマスはどの区画のものも同じ内訳。\n"
             "端が無い。区画をまたぐ遠近も発展の向きも読めない。共通の大きさは、外に基準を置かなければ内側から読めない。"),
            ("6  言っていないこと", "none",
             "この初期値が唯一であること。2 次以上の乱れに対する安定（公開後の走行で、1 マスの有限の変更によりこの状態を離れた例がある。4.1 節）。\n"
             "物理量との対応。"),
        ]
        title = "三角形ループ積の基点：\n2×2×2 の符号配列を全区画の同じ位置に置いた状態は、種なしで崩れない"
    else:
        items = [
            ("1  The initial value", "exact",
             f"One of the {stable} stable period-2 sign arrays of 2×2×2 (out of {total}) on the same 8 cells of every 8×8×8 block.\n"
             "Exact values ±1; no random numbers; no run is needed to make it."),
            ("2  It does not collapse without a seed", "run",
             f"N = 8: {n8[0]} runs × {n8[1]:,} steps;  N = 64: {n64[0]} runs × {n64[1]:,} steps;  N = 512: 1 run, steps 0 … {n512[1]}.\n"
             f"Nonzero cells at every step: {n8[2][0]:,} / {n64[2][0]:,} / {n512[2][0]:,}.  Saved states: same cells, equal magnitudes, expected signs."),
            ("3  Why it is rigid", "exact",
             "N = 8n, magnitude 1: Tri(T)_ijk = 4n³ · a_i a_k · T_ijk; a has one −1 in every block, n in all (N = 8: factor 4, one −1).\n"
             "With mixed labels the slices are an anticommuting pair: two lines of algebra.  Read without a basis, the state returns to itself up to the common magnitude."),
            ("4  Small perturbations (first order, any number of blocks)", "exact",
             f"8×8×8, {st['free']} directions free of reading and magnitude: grow {st['grow']}, kept {st['kept_exact']}, vanish {st['vanish']} (exact ranks, no Jordan block).  N = 8n: grow {mg[2]}, kept {mk[1]}.\n"
             f"Kept: 2 traces over the nonzero 2×2 part and dI1.  Octonion table: grow {oc['grow']}, kept {oc['kept_exact']}, vanish {oc['vanish']} (grow / vanish in floating point)."),
            ("5  What cannot be read at this state", "exact",
             f"Couplings of one cell in one step: only the magnitudes 0, 2n, 4n (N = {ns}); the same from every nonzero cell.\n"
             "No edge, no near and far between blocks, no direction of development; without an outside unit, the common magnitude is not readable from inside."),
            ("6  Not claimed", "none",
             "That this is the only such initial value; stability beyond first order (in a later run, a finite change of one cell left this state: Section 4.1);\n"
             "any correspondence with physical quantities."),
        ]
        title = "A base point for the triangle loop product:\na 2×2×2 sign array on the same cells of every block does not collapse without a seed"
    fig, ax = plt.subplots(figsize=(12.6, 8.0)); ax.set_axis_off(); ax.set_xlim(0, 100); ax.set_ylim(-3, 104)
    ax.text(0, 103.5, title, fontsize=12, fontweight="bold", va="top")
    h, gap, top = 12.2, 1.6, 92.5
    rows = []
    for n, (ttl, kind, body) in enumerate(items):
        y = top - n * (h + gap)
        col = KIND[kind][0]
        ax.add_patch(Rectangle((0, y - h), 100, h, facecolor="#F6F6F6", edgecolor="none"))
        ax.add_patch(Rectangle((0, y - h), 1.1, h, facecolor=col, edgecolor="none"))
        ax.text(2.2, y - 1.6, ttl, fontsize=11, fontweight="bold", va="top", color=INK)
        ax.text(2.2, y - 5.3, body, fontsize=9.6, va="top", color=INK, linespacing=1.45)
        rows.append([ttl, KIND[kind][1], body.replace("\n", " ")])
    for n, (kind, (col, lab)) in enumerate(KIND.items()):
        x, yy = (n % 2) * 50, 6.0 - (n // 2) * 3.6
        ax.add_patch(Rectangle((x, yy - 1.1), 1.6, 2.2, facecolor=col, edgecolor="none"))
        ax.text(x + 2.2, yy, lab, fontsize=9, va="center", color=INK)
    save(fig, "fig1_claims_panel" + ("_ja" if ja else ""), ["claim", "how_confirmed", "content"], rows)


def main():
    head, classes = read_256()
    com = read_commute()
    counts = read_counts()
    cpl = read_coupling()
    title64, c64 = read_coupling_n64()
    assert head["equal"] == sum(c["arrays"] for c in classes) == sum(r["arrays"] for r in com)
    stable = next(c for c in classes if c["period"] == 2 and len([x for x in c["spectrum"] if x > 1.5]) == 1)
    fig2(stable["example"])
    fig3(head, classes, com)
    info = fig4()
    stab = fig5(counts)
    fig6(cpl, title64, c64)
    fig1(head, classes, com, info, stab, cpl)
    fig1(head, classes, com, info, stab, cpl, lang="ja")


if __name__ == "__main__":
    main()
