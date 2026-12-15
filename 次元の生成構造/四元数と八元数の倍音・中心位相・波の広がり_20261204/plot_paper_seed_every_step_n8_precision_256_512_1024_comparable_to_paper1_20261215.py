#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Precision comparison (256, 512, 1024 bit) of the N = 8 runs, for the paper draft of 2026-12-15.

Counterparts of two figures of paper 1 (2026-12-07):
  fig9_2_precision_pair_fractions   paper 1, Fig. 2-2: share of the index pairs and digits of the differences,
                                    one column per precision, for the run with seed 1 put once (the run of paper 1
                                    on N = 8) and for the run with +eps = 1/10000 on every cell at every step
  fig9_1_precision_c                paper 1, Fig. 2-3: c against the step, the three precisions overlaid,
                                    for no seed, seed 1 put once, and the six runs with the seed at every step
  table9_precision_summary.tsv/.txt for every run and precision: first step where c leaves its first value,
                                    c at the last step (whole step, and one Tri step), range of c over the last
                                    5000 steps, number of large cells at the last step, and the largest
                                    |c(p) - c(512)| over all steps with the step where it first exceeds 1e-9

Inputs
  256 and 1024 bit:  unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/runs/
                     n8_seed_every_step_precision_256_and_1024_to_40000_20261215/p<prec>__<name>/
  512 bit:           the runs of 2026-12-14 / 2026-12-15 used in the other figures of the draft
All pair sums are taken with mpmath at (precision + 128) bits from the full saved mantissas.
f_k = (sum of squares of one pair) / (sum of squares of all cells) is a division, as in paper 1.
No random numbers.  Every plotted number is written to a .tsv with the same name as the figure.

Usage:  python3 plot_paper_seed_every_step_n8_precision_256_512_1024_comparable_to_paper1_20261215.py
"""
import math
import pathlib
import sys

import mpmath
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.set_int_max_str_digits(0)
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402
import plot_paper_seed_every_step_figures_comparable_to_paper1_20261215 as base  # noqa: E402  (sets the rcParams of paper 1)

PALETTE = base.PALETTE
OUT = base.OUT
PRUN = base.V04 / "n8_seed_every_step_precision_256_and_1024_to_40000_20261215"
PRECS = [256, 512, 1024]
PCOL = {256: PALETTE[1], 512: PALETTE[0], 1024: PALETTE[3]}
TOP_BITS = 8

# name in the precision runs -> (title, 512-bit run folder)
RUNS = {
    "no_seed": ("no seed", base.NOSEED / "tau0_table__no_seed"),
    "seed1_once": ("seed 1 put once (1/10000 on one cell)", base.ONCE / "n8_form_of_n64_eps_1over10000"),
    "plus__eps_1over10000": ("+eps at every step, eps = 1/10000", base.CHK / "plus__tau0_table__eps_1over10000"),
    "plus__eps_1over640000": ("+eps at every step, eps = 1/640000", base.CHK / "plus__tau0_table__eps_1over640000"),
    "plus__eps_1over40960000": ("+eps at every step, eps = 1/40960000", base.CHK / "plus__tau0_table__eps_1over40960000"),
    "alternating__eps_1over10000": ("+eps/-eps alternating, eps = 1/10000", base.CHK / "alternating__tau0_table__eps_1over10000"),
    "alternating__eps_1over640000": ("+eps/-eps alternating, eps = 1/640000", base.CHK / "alternating__tau0_table__eps_1over640000"),
    "alternating__eps_1over40960000": ("+eps/-eps alternating, eps = 1/40960000", base.CHK / "alternating__tau0_table__eps_1over40960000"),
}


def run_dir(name, prec):
    return RUNS[name][1] if prec == 512 else PRUN / f"p{prec}__{name}"


def c_tri(d):
    """c of one Tri step (after the seed is added), or None when the run has no seed at every step."""
    f = d / "seed_every_step.tsv"
    if not f.exists():
        return None
    after = {}
    with open(f, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        it, ia = head.index("tau"), head.index("norm_log2_after_seed")
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            after[int(p[it])] = float(p[ia])
    r = base.read_traj(d)
    return [2.0 * (r[i][1] + r[i][2] - 3.0 * after[r[i - 1][0]]) for i in range(1, len(r))]


def pair_fractions(path, prec):
    ents = tbio.load_bigexp_state_mpmath(str(path), prec_bits=prec + 128)["entries"]
    with mpmath.workprec(prec + 128):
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


def state_series(d, prec, max_step=None):
    out = []
    for p in sorted((d / "states").glob("state_tau_*.tri2")):
        s = int(p.stem.split("_")[-1])
        if max_step is not None and s > max_step:
            continue
        f, diffs = pair_fractions(p, prec)
        out.append((s, sum(1 for c in base.read_cells(p) if c[3] >= -TOP_BITS), f, diffs))
    return out


def fig_pairs():
    cols = [("seed1_once", p, 1000) for p in PRECS] + [("plus__eps_1over10000", p, None) for p in PRECS]
    plt.rcParams.update({"axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12})   # letters readable on a page
    grid = plt.subplots(4, 3, figsize=(16.0, 17.5))
    fig = grid[0]
    # rows 0-1: seed 1 put once (3 precisions); rows 2-3: +eps at every step (3 precisions)
    axes = [[grid[1][2 * (c // 3) + r, c % 3] for c in range(6)] for r in range(2)]
    names = ["pair {0,1}", "pair {2,3}", "pair {4,5}", "pair {6,7}"]
    dnames = ["pair {2,3} - pair {4,5}", "pair {2,3} - pair {6,7}", "pair {4,5} - pair {6,7}"]
    fcol = ["0.45", PALETTE[0], PALETTE[1], PALETTE[2]]
    rows = []
    for c, (name, prec, mx) in enumerate(cols):
        ser = state_series(run_dir(name, prec), prec, mx)
        xs = [s for s, *_ in ser]
        ax = axes[0][c]
        for n in range(3):
            pts = [(s, d[n]) for s, _, _, d in ser if d[n] is not None]
            ax.plot([a for a, _ in pts], [b for _, b in pts], lw=1.3, color=PALETTE[n], marker="o", ms=2.5, label=dnames[n])
        ax.axhline(-prec * math.log10(2.0), color="0.45", lw=1.0, linestyle="--", label=f"log10(2^-{prec})")
        ax.set_ylim(-330, 10)
        ax.set_title(f"{RUNS[name][0]}\n{prec} bit: digits of the differences", fontsize=12)
        ax.set_ylabel("log10 |f_p - f_q|")
        # keep the legend off the lines: the every-step runs stay at the digit of the precision
        ax.legend(loc=("center right" if mx is not None or prec == 1024 else "lower left"), fontsize=10)
        ax = axes[1][c]
        for k in range(4):
            ax.plot(xs, [f[k] for _, _, f, _ in ser], lw=1.4, color=fcol[k], marker="o", ms=2.5, label=names[k])
        ax.set_ylim(-0.03, 1.05)
        ax.set_ylabel("share of each pair, f_k")
        ax.set_xlabel("step (saved steps)")
        ax.set_title(f"{prec} bit: share f_k", fontsize=12)
        ax.legend(loc="center right", fontsize=10)
        if mx is None:
            for a in (axes[0][c], ax):
                a.set_xscale("symlog", linthresh=10)
                a.set_xlim(0, 60000)
        rows += [(name, prec, s, nl) + tuple(f) + tuple("" if x is None else x for x in d) for s, nl, f, d in ser]
    fig.suptitle("Fig. 9-2: share of the index pairs and digits of the differences between pairs at 256, 512 and 1024 bit, N = 8\n"
                 "(counterpart of paper 1, Fig. 2-2).  Upper two rows: seed 1 put once.  Lower two rows: +eps = 1/10000 on every cell at every step",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    base.finish(fig, "fig9_2_precision_pair_fractions",
                ["run", "precision_bits", "step", "cells_within_8bits", "f_01", "f_23", "f_45", "f_67",
                 "log10_d_23_45", "log10_d_23_67", "log10_d_45_67"], rows)
    return rows


def fig_c_and_table():
    fig, axes = plt.subplots(2, 4, figsize=(24.0, 9.6))
    rows, table = [], []
    for ax, name in zip(axes.flat, RUNS):
        cs = {}
        for prec in PRECS:
            d = run_dir(name, prec)
            s, c = base.c_step(d)
            cs[prec] = (s, c, c_tri(d), d)
            ax.plot(s, c, lw=1.6 if prec == 512 else 1.0, color=PCOL[prec], linestyle="-" if prec == 512 else "--", label=f"{prec} bit")
            rows += [(name, prec, a, b) for a, b in zip(s, c) if a <= 3000 or a % 20 == 0]   # the .tsv keeps every step up to 3000, then every 20th
        ax.set_xscale("log")
        ax.set_xlabel("step")
        ax.set_ylabel("c of one whole step")
        ax.set_title(RUNS[name][0], fontsize=10)
        ax.legend(loc="best", fontsize=8.5)
        s5, c5, _, _ = cs[512]
        for prec in PRECS:
            s, c, ct, d = cs[prec]
            settle = next((a for a, b in zip(s, c) if abs(b - c[-1]) <= 1e-3 and all(abs(x - c[-1]) <= 1e-3 for x in c[a - 1:])), "") if name == "seed1_once" else ""
            n = min(len(c), len(c5))
            dev = [abs(c[i] - c5[i]) for i in range(n)]
            dmax = max(dev)
            dfirst = next((s[i] for i in range(n) if dev[i] > 1e-9), "")
            last = sorted((d / "states").glob("state_tau_*.tri2"))[-1]
            large = sum(1 for x in base.read_cells(last) if x[3] >= -TOP_BITS)
            tail = c[-5000:]
            table.append((name, prec, s[-1], settle, f"{c[-1]:.12f}", "" if ct is None else f"{ct[-1]:.12f}",
                          f"{min(tail):.9f}", f"{max(tail):.9f}", large, f"{dmax:.3e}", dfirst))
    fig.suptitle("Fig. 9-1: c of the N = 8 runs at 256, 512 and 1024 bit (counterpart of paper 1, Fig. 2-3)",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    base.finish(fig, "fig9_1_precision_c", ["run", "precision_bits", "step", "c_whole_step"], rows)
    head = ["run", "precision_bits", "last_step", "seed1_once_first_step_from_which_c_stays_within_1e-3_of_last_value", "c_whole_step_last", "c_one_tri_step_last",
            "c_min_last_5000_steps", "c_max_last_5000_steps", "cells_within_8bits_last_state",
            "max_abs_c_minus_c512", "first_step_abs_c_minus_c512_above_1e-9"]
    for ext, sep in ((".tsv", "\t"), (".txt", "  |  ")):
        with open(OUT / f"table9_precision_summary{ext}", "w", encoding="utf-8") as f:
            f.write(sep.join(head) + "\n")
            for r in table:
                f.write(sep.join(str(x) for x in r) + "\n")
    for r in table:
        print(*r, sep="\t")


def main():
    fig_c_and_table()
    fig_pairs()


if __name__ == "__main__":
    main()
