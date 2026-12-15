#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figures for the paper draft of 2026-12-15 (a seed added to every cell at every step).

All labels are in English.  The figures reproduce, for the runs of this paper, the figures of the
previous paper (paper 1, 2026-12-07) that do not need an added state:

  fig0_claims_panel         claims panel (N = 8; the N = 64 panel is added when that run ends)
  fig2_1_cell_maps          where the large cells are (paper 1, Fig. 2-1: where the background is)
  fig3_1_no_seed_vs_seed    no-seed controls against the seed at every step; c of one whole step
  fig4_1_large_cells        number of large cells (paper 1, Fig. 9-2 upper left: dominant components)
  fig4_2_pair_fractions     share f_k of each index pair and digits of the differences between pairs
                            (paper 1, Fig. 2-2, both rows; the first column is the data of paper 1 itself)
  fig9_2_nonzero_cells_and_seconds_per_step   (paper 1, Fig. 9-2 upper right and bottom)

Inputs are saved run records only (trajectory.tsv, step_times.tsv, states/*.tri2, bg_generation.json of paper 1).
Every plotted number is written to a .tsv with the same name.  No random numbers, no normalization.
The only division is f_k = (sum of squares of one pair) / (sum of squares of all cells), as in paper 1.
f_k and the differences are computed with mpmath at (precision + 128) bits from the full saved mantissas,
with the same function body as readout_paper1_supplement_20261207.pair_energies_highprec.
Cell counts and maps read each cell as (integer exponent difference to the largest cell, top 16 hex digits).

Usage:  python3 plot_paper_seed_every_step_figures_comparable_to_paper1_20261215.py
"""
import json
import math
import pathlib
import sys

import mpmath
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.set_int_max_str_digits(0)
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
import tri_bigexp_io as tbio
V03 = HERE / "unified_engine_v2" / "bigexp_v0_3_sparse_fullsave" / "runs"
V04 = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
CHK = V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215"
NOSEED = V04 / "n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215"
ONCE = V03 / "n8_n64_same_form_series_tau5000_20261214"
ROUND = V03 / "n8_round_every_cell_to_grid_at_every_step_20261215"
P1_BG = HERE / "unified_engine_v2" / "bigexp_v0_1" / "runs" / "paper1_readouts_v1" / "bg_generation.json"
OUT = HERE / "results" / "paper_seed_every_step_figures_20261215"

PALETTE = ["#4C78A8", "#E45756", "#F58518", "#54A24B", "#B279A2", "#72B7B2", "#9D755D", "#333333"]
plt.rcParams.update({
    "font.family": "Hiragino Sans", "axes.unicode_minus": False, "font.size": 10, "axes.titlesize": 10.5,
    "axes.labelsize": 10, "legend.fontsize": 8.5, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "figure.dpi": 110, "savefig.dpi": 200, "axes.grid": True, "grid.alpha": 0.25, "grid.linestyle": "--",
})
EPS = ["1over10000", "1over640000", "1over40960000"]
EPS_LABEL = {"1over10000": "eps = 1/10000", "1over640000": "eps = 1/640000", "1over40960000": "eps = 1/40960000"}
STARTS = {"tau0_table": "octonion table (tau = 0)", "tau5000_bg_seed1": "8-cell state (seed 1 run at tau = 5000)",
          "tau5000_bg_seed2": "8-cell state (seed 2 run at tau = 5000)"}
PREC = 512
TOP_BITS = 8


def read_traj(d):
    rows = []
    with open(d / "trajectory.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        it, ik, inorm = head.index("tau"), head.index("k_tri"), head.index("norm_log2")
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            rows.append((int(p[it]), int(p[ik]), float(p[inorm])))
    return rows


def c_step(d):
    """1 歩ぶんの c（種を足す前どうし）。戻り値は (s のリスト, c のリスト)。s は走行の最初の歩からの歩数。"""
    r = read_traj(d)
    return ([r[i][0] - r[0][0] for i in range(1, len(r))],
            [2.0 * (r[i][1] + r[i][2] - 3.0 * r[i - 1][2]) for i in range(1, len(r))])


def read_cells(path):
    """[(i, j, k, 最大のマスからのビット差（0 以下）)]。最大より 64 ビット以上小さいマスは返さない。"""
    cells = []
    with open(path, encoding="utf-8") as f:
        for ln in f:
            if ln and ln[0].isdigit():
                i, j, k, m, e2 = ln.split()
                body = m[1:] if m.startswith("-") else m
                digits, e16 = body.split("@")
                digits = digits[2:][:16]
                cells.append((int(i), int(j), int(k), 4 * int(e16) + int(e2), math.log2(int(digits, 16) / 16 ** len(digits))))
    emax = max(c[3] for c in cells)
    near = [(i, j, k, float(e - emax) + fr) for i, j, k, e, fr in cells if emax - e <= 64]
    mx = max(c[3] for c in near)
    return [(i, j, k, x - mx) for i, j, k, x in near]


def pair_fractions_highprec(path):
    """f_k of the index pairs {0,1},{2,3},{4,5},{6,7} of i, and log10 |f_p - f_q| for the last three pairs."""
    ents = tbio.load_bigexp_state_mpmath(str(path), prec_bits=PREC + 128)["entries"]
    with mpmath.workprec(PREC + 128):
        emax = max(e for (_, e) in ents.values())
        en = [mpmath.mpf(0)] * 4
        for (i, j, k), (m, e) in ents.items():
            v = mpmath.ldexp(m, e - emax)
            en[(i % 8) // 2] += v * v
        tot = sum(en)
        f = [x / tot for x in en]
        diffs = []
        for p, q in ((1, 2), (1, 3), (2, 3)):
            dd = f[p] - f[q]
            diffs.append(float(mpmath.log10(abs(dd))) if dd != 0 else None)
        return [float(x) for x in f], diffs


def state_series(d):
    """Per saved step: (s, number of large cells, [f_0..f_3], [log10 differences of the last three pairs])."""
    paths = sorted((d / "states").glob("state_tau_*.tri2"))
    tau0 = int(paths[0].stem.split("_")[-1])
    out = []
    for p in paths:
        cells = read_cells(p)
        f, diffs = pair_fractions_highprec(p)
        out.append((int(p.stem.split("_")[-1]) - tau0, sum(1 for c in cells if c[3] >= -TOP_BITS), f, diffs))
    return out


def finish(fig, name, header, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)
    with open(OUT / f"{name}.tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print("wrote", OUT / f"{name}.png", len(rows), "rows")


def fig3_1():
    fig, axes = plt.subplots(3, 2, figsize=(14.0, 11.0))
    rows = []
    for r, (st, st_label) in enumerate(STARTS.items()):
        s0, c0 = c_step(NOSEED / f"{st}__no_seed")
        for c, (sign, sign_label) in enumerate((("plus", "+eps at every step"), ("alternating", "+eps and -eps alternating (+ first)"))):
            ax = axes[r, c]
            for n, e in enumerate(EPS):
                s, cs = c_step(CHK / f"{sign}__{st}__eps_{e}")
                ax.plot(s, cs, lw=1.0, color=PALETTE[n], label=EPS_LABEL[e])
                rows += [(st, sign, e, a, b) for a, b in zip(s, cs)]
            ax.plot(s0, c0, lw=2.0, color="0.25", linestyle="--", label="no seed (control)")
            ax.set_xscale("log")
            ax.set_title(f"{sign_label}   |   start: {st_label}")
            ax.set_ylabel("c of one whole step")
            ax.legend(loc="best")
        rows += [(st, "no_seed", "", a, b) for a, b in zip(s0, c0)]
    for ax in axes[2]:
        ax.set_xlabel("s = steps since the seed started entering (log scale)")
    fig.suptitle("Fig. 3-1: no-seed controls and runs with a seed on every cell at every step (N = 8, 512 bit, 40000 steps, same engine v0_4)",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    finish(fig, "fig3_1_no_seed_vs_seed", ["start", "sign", "eps", "s", "c_step"], rows)


def fig4_1(series):
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.6), sharey=True)
    rows = []
    base = [("no seed (control, 40000 steps)", series["noseed"], "0.25", "--"),
            ("seed 1 put once (1/10000 at (0,1,0), 5000 steps)", series["once1"], PALETTE[6], "-"),
            ("seed 2 put once (1/640000 at (0,1,0), 5000 steps)", series["once2"], PALETTE[4], "-")]
    for ax, sign, sign_label in ((axes[0], "plus", "+eps at every step"), (axes[1], "alternating", "+eps and -eps alternating")):
        for label, ser, col, ls in base:
            ax.plot([max(s, 0.5) for s, _, _, _ in ser], [n for _, n, _, _ in ser], lw=1.6, color=col, linestyle=ls, marker="o", ms=2.5, label=label)
        for n, e in enumerate(EPS):
            ser = series[(sign, e)]
            ax.plot([max(s, 0.5) for s, _, _, _ in ser], [m for _, m, _, _ in ser], lw=1.4, color=PALETTE[n], marker="o", ms=2.5,
                    label=f"{sign_label}, {EPS_LABEL[e]}")
            rows += [(sign, e, s, m) for s, m, _, _ in ser]
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_yticks([1, 8, 64, 512])
        ax.set_yticklabels(["1", "8", "64", "512"])
        ax.set_ylim(3, 900)
        ax.set_title(f"{sign_label} (start: octonion table)")
        ax.set_xlabel("step (saved steps, log scale; step 0 is drawn at the left edge)")
        ax.legend(loc="lower left", fontsize=8)
    for key in ("noseed", "once1", "once2"):
        rows += [(key, "", s, m) for s, m, _, _ in series[key]]
    axes[0].set_ylabel("number of large cells (within 8 bits of the largest)")
    fig.suptitle("Fig. 4-1: number of large cells (N = 8, 512 bit).  Same kind of quantity as paper 1, Fig. 9-2 upper left (dominant components)",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    finish(fig, "fig4_1_large_cells", ["run", "eps", "s", "cells_within_8bits"], rows)


def fig4_2(series):
    """Same layout as paper 1, Fig. 2-2: upper row = digits of the differences between pairs, lower row = f_k."""
    fig, axes = plt.subplots(2, 4, figsize=(20.0, 9.0))
    rows = []
    names = ["pair {0,1}", "pair {2,3}", "pair {4,5}", "pair {6,7}"]
    dnames = ["pair {2,3} - pair {4,5}", "pair {2,3} - pair {6,7}", "pair {4,5} - pair {6,7}"]
    cols = ["0.45", PALETTE[0], PALETTE[1], PALETTE[2]]
    bg = json.load(open(P1_BG, encoding="utf-8"))["runs"]["512"]["rows"]
    p1 = [(r["tau"], None, [float(r["f"][str(k)]) for k in range(4)], [r["diff"][k]["log10_abs"] for k in ("12", "13", "23")]) for r in bg]
    panels = [(0, p1, "paper 1 background: N = 64, seed 1 put once\n(data of paper 1, Fig. 2-2, 512 bit)", False),
              (1, series["once1"], "N = 8, seed 1 put once (5000 steps)", True),
              (2, series[("plus", "1over10000")], "N = 8, +eps at every step, 1/10000 (40000 steps)", True),
              (3, series[("alternating", "1over640000")], "N = 8, alternating sign, 1/640000 (40000 steps)", True)]
    for c, ser, title, logx in panels:
        xs = [max(s, 0.5) for s, _, _, _ in ser]
        for n in range(3):
            pts = [(x, r[3][n]) for x, r in zip(xs, ser) if r[3][n] is not None]
            axes[0, c].plot([a for a, _ in pts], [b for _, b in pts], lw=1.3, color=PALETTE[n], marker="o" if logx else None, ms=2.5, label=dnames[n])
        axes[0, c].axhline(-PREC * math.log10(2.0), color="0.45", lw=1.0, linestyle="--", label="log10(2^-512)")
        axes[0, c].set_ylim(-170, 5)
        axes[0, c].set_ylabel("log10 |f_p - f_q|")
        n_zero = sum(1 for r in ser if all(x is None for x in r[3]))
        axes[0, c].set_title(f"{title}\ndigits of the differences between pairs\n(exactly 0 at {n_zero} of {len(ser)} steps: not drawn)", fontsize=9)
        for k in range(4):
            axes[1, c].plot(xs, [r[2][k] for r in ser], lw=1.4, color=cols[k], marker="o" if logx else None, ms=2.5, label=names[k])
        axes[1, c].set_ylim(-0.03, 1.05)
        axes[1, c].set_ylabel("share of each pair, f_k")
        axes[1, c].set_title("share of each pair, f_k", fontsize=9.5)
        axes[1, c].set_xlabel("step (saved steps, log scale; step 0 at the left edge)" if logx else "tau (every step)")
        if logx:
            axes[0, c].set_xscale("log")
            axes[1, c].set_xscale("log")
        axes[0, c].legend(loc="center left" if c else "lower left", fontsize=8)
        axes[1, c].legend(loc="upper left" if c else "center right", fontsize=8)
        rows += [(title.split("\n")[0], r[0]) + tuple(r[2]) + tuple("" if x is None else x for x in r[3]) for r in ser]
    fig.suptitle("Fig. 4-3: share f_k of the index pairs of i and digits of the differences between pairs "
                 "(same quantities and layout as paper 1, Fig. 2-2)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    finish(fig, "fig4_2_pair_fractions", ["run", "step", "f_01", "f_23", "f_45", "f_67", "log10_d_23_45", "log10_d_23_67", "log10_d_45_67"], rows)


def fig2_1():
    """Where the large cells are.  Paper 1, Fig. 2-1 drew where the background is on the outer positions (A, C) with B written in."""
    cases = [("octonion table, tau = 0", NOSEED / "tau0_table__no_seed", 0),
             ("no seed, step 40000", NOSEED / "tau0_table__no_seed", 40000),
             ("seed 1 put once, tau = 5000", ONCE / "n8_form_of_n64_eps_1over10000", 5000),
             ("+eps every step, 1/10000, s = 40000", CHK / "plus__tau0_table__eps_1over10000", 40000),
             ("+eps every step, 1/640000, s = 40000", CHK / "plus__tau0_table__eps_1over640000", 40000),
             ("alternating, 1/640000, s = 40000", CHK / "alternating__tau0_table__eps_1over640000", 40000)]
    fig, axes = plt.subplots(2, 6, figsize=(24.0, 10.0))
    rows = []
    for c, (title, d, tau) in enumerate(cases):
        cells = read_cells(d / "states" / f"state_tau_{tau:06d}.tri2")
        best = {}
        cnt = {}
        for i, j, k, x in cells:
            if x >= -TOP_BITS:
                cnt[(i, k)] = cnt.get((i, k), 0) + 1
            if (i, k) not in best or x > best[(i, k)][0]:
                best[(i, k)] = (x, j)
        img = [[max(best.get((i, k), (-16.0, -1))[0], -16.0) for k in range(8)] for i in range(8)]
        num = [[cnt.get((i, k), 0) for k in range(8)] for i in range(8)]
        for r, (data, cmap, vmin, vmax, lab) in enumerate(((img, "viridis", -16, 0, "log2 of the largest cell over j, relative to the largest cell"),
                                                             (num, "Greys", 0, 8, "number of large cells over j (0..8)"))):
            ax = axes[r, c]
            im = ax.imshow(data, origin="lower", cmap=cmap, vmin=vmin, vmax=vmax)
            ax.grid(False)
            ax.set_xticks(range(8)); ax.set_yticks(range(8))
            ax.set_xlabel("index k")
            if c == 0:
                ax.set_ylabel("index i")
            n_large = sum(sum(v) for v in num)
            ax.set_title(f"{title}\n{lab}\n(large cells in all: {n_large})", fontsize=8.5)
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            if r == 0:
                for i in range(8):
                    for k in range(8):
                        if (i, k) in best and best[(i, k)][0] >= -TOP_BITS:
                            ax.text(k, i, f"j={best[(i, k)][1]}", ha="center", va="center", fontsize=6.5, color="white" if best[(i, k)][0] < -3 else "black")
        rows += [(title, i, j, k, x) for i, j, k, x in cells if x >= -TOP_BITS]
    fig.suptitle("Fig. 2-1: where the large cells are, on the plane of the indices (i, k); j of the largest cell is written in "
                 "(N = 8, 512 bit; counterpart of paper 1, Fig. 2-1)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94), h_pad=3.0)
    finish(fig, "fig2_1_cell_maps", ["case", "i", "j", "k", "log2_relative_to_largest"], rows)


def fig9_2():
    """Paper 1, Fig. 9-2: number of components (nz) and seconds per step."""
    runs = [("no seed (control)", NOSEED / "tau0_table__no_seed", "0.25"),
            ("seed 1 put once", ONCE / "n8_form_of_n64_eps_1over10000", PALETTE[6]),
            ("+eps every step, 1/10000", CHK / "plus__tau0_table__eps_1over10000", PALETTE[0]),
            ("+eps every step, 1/640000", CHK / "plus__tau0_table__eps_1over640000", PALETTE[1]),
            ("+eps every step, 1/40960000", CHK / "plus__tau0_table__eps_1over40960000", PALETTE[2]),
            ("alternating, 1/640000", CHK / "alternating__tau0_table__eps_1over640000", PALETTE[3])]
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.2))
    rows, labels, secs = [], [], []
    for label, d, col in runs:
        taus, nz = [], []
        with open(d / "trajectory.tsv", encoding="utf-8") as f:
            head = f.readline().rstrip("\n").split("\t")
            for ln in f:
                p = ln.rstrip("\n").split("\t")
                taus.append(int(p[head.index("tau")])); nz.append(int(p[head.index("nz")]))
        axes[0].plot([max(x, 0.5) for x in taus], nz, lw=1.5, color=col, label=label)
        tot, n = 0.0, 0
        with open(d / "step_times.tsv", encoding="utf-8") as f:
            f.readline()
            for ln in f:
                tot += float(ln.split("\t")[1]); n += 1
        labels.append(f"{label}\n{n} steps"); secs.append((tot, n, col))
        rows.append((label, n, tot, min(nz), max(nz), nz[-1]))
    axes[0].set_xscale("log"); axes[0].set_yscale("log")
    axes[0].set_yticks([64, 128, 512]); axes[0].set_yticklabels(["64", "128", "512"])
    axes[0].set_ylim(40, 800)
    axes[0].set_title("number of nonzero cells (nz), measured before the seed is added")
    axes[0].set_xlabel("step (log scale; step 0 at the left edge)"); axes[0].set_ylabel("nonzero cells (nz)")
    axes[0].legend(loc="lower right", fontsize=8)
    # 秒/歩は「合計秒」と「歩数」を並べて描く（割り算をしない）
    axes[1].bar(range(len(secs)), [s for s, _, _ in secs], color=[c for _, _, c in secs])
    axes[1].set_xticks(range(len(secs))); axes[1].set_xticklabels(labels, fontsize=7.5, rotation=25, ha="right")
    axes[1].set_yscale("log")
    axes[1].set_title("total seconds of the steps (sum of step_times.tsv)")
    axes[1].set_ylabel("seconds in all")
    fig.suptitle("Fig. 9-2: nonzero cells and run time (N = 8, 512 bit, engine v0_3 / v0_4; counterpart of paper 1, Fig. 9-2)",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    finish(fig, "fig9_2_nonzero_cells_and_seconds_per_step", ["run", "steps", "seconds_in_all", "nz_min", "nz_max", "nz_last"], rows)


def fig0(series):
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.5))
    rows = []
    s0, c0 = c_step(NOSEED / "tau0_table__no_seed")
    s1, c1 = c_step(ONCE / "n8_form_of_n64_eps_1over10000")
    sp, cp = c_step(CHK / "plus__tau0_table__eps_1over10000")
    sa, ca = c_step(CHK / "alternating__tau0_table__eps_1over640000")
    ax = axes[0, 0]
    ax.plot(s0, c0, lw=2.0, color="0.25", linestyle="--", label="no seed (control): no change in 40000 steps")
    ax.plot(s1, c1, lw=1.4, color=PALETTE[6], label="seed 1 put once: falls to 8 cells, c = -2")
    ax.plot(sp, cp, lw=1.4, color=PALETTE[0], label="+eps at every step (1/10000): c -> 0, 512 cells")
    ax.set_xscale("log")
    ax.set_title("Claims 1, 2: no change without a seed; no fall to 8 cells with the seed at every step")
    ax.set_ylabel("c of one whole step")
    ax.set_xlabel("step (log scale)")
    ax.legend(loc="lower right")
    rows += [("no_seed", a, b) for a, b in zip(s0, c0)] + [("seed1_once", a, b) for a, b in zip(s1, c1)]
    rows += [("plus_1over10000", a, b) for a, b in zip(sp, cp)] + [("alternating_1over640000", a, b) for a, b in zip(sa, ca)]

    ax = axes[0, 1]
    for label, key, col, ls in (("no seed (control)", "noseed", "0.25", "--"), ("seed 1 put once", "once1", PALETTE[6], "-"),
                                ("+eps at every step (1/10000)", ("plus", "1over10000"), PALETTE[0], "-"),
                                ("alternating (1/640000)", ("alternating", "1over640000"), PALETTE[1], "-")):
        ser = series[key]
        ax.plot([max(s, 0.5) for s, _, _, _ in ser], [m for _, m, _, _ in ser], lw=1.5, color=col, linestyle=ls, marker="o", ms=2.5, label=label)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_yticks([8, 64, 512])
    ax.set_yticklabels(["8", "64", "512"])
    ax.set_ylim(3, 900)
    ax.set_title("Claim 1: number of large cells (within 8 bits of the largest)")
    ax.set_ylabel("number of large cells")
    ax.set_xlabel("step (saved steps, log scale)")
    ax.legend(loc="lower left")

    ax = axes[1, 0]
    ax.plot(sa, ca, lw=0.6, color=PALETTE[1], label="alternating (1/640000): keeps moving")
    ax.plot(sp, cp, lw=1.4, color=PALETTE[0], label="+eps at every step (1/10000): goes to one value")
    ax.set_ylim(-4.0, 0.3)
    ax.set_title("Claim 4: with the sign flipped at every step, c does not settle on one value (start: octonion table)")
    ax.set_ylabel("c of one whole step")
    ax.set_xlabel("s = steps since the seed started entering")
    ax.legend(loc="lower left")

    ax = axes[1, 1]
    r = []
    with open(HERE / "results" / "readout_n8_round_every_cell_to_grid_at_every_step_20261215_c_per_step.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            p = dict(zip(head, ln.rstrip("\n").split("\t")))
            if p["run"].startswith("tau0_table") and p["run"].endswith("1over10000"):
                r.append((int(p["s"]), float(p[head[2]])))
    ax.plot([a for a, _ in r], [b for _, b in r], lw=2.0, color=PALETTE[3], label="rounding to a grid of 1/10000 at every step: no change")
    ax.plot(s0, c0, lw=2.0, color="0.25", linestyle="--", label="no seed (control)")
    ax.plot(sp, cp, lw=1.4, color=PALETTE[0], label="+eps at every step (1/10000)")
    ax.set_xscale("log")
    ax.set_title("Claim 5: lowering the resolution alone changes nothing (start: octonion table)")
    ax.set_ylabel("c")
    ax.set_xlabel("s (log scale)")
    ax.legend(loc="center left")
    rows += [("round_1over10000", a, b) for a, b in r]
    fig.suptitle("Fig. 1: claims panel (N = 8, 512 bit).  The N = 64 panel is added when that run ends", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    finish(fig, "fig0_claims_panel", ["run", "s", "c"], rows)


def main():
    series = {"noseed": state_series(NOSEED / "tau0_table__no_seed"),
              "once1": state_series(ONCE / "n8_form_of_n64_eps_1over10000"),
              "once2": state_series(ONCE / "n8_form_of_n512_eps_1over640000")}
    for sign in ("plus", "alternating"):
        for e in EPS:
            series[(sign, e)] = state_series(CHK / f"{sign}__tau0_table__eps_{e}")
    fig2_1()
    fig3_1()
    fig4_1(series)
    fig4_2(series)
    fig9_2()
    fig0(series)


if __name__ == "__main__":
    main()
