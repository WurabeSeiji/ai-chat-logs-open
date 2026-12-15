#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64 figures for the paper draft of 2026-12-15 (a seed added to every cell at every step).

Reads the saved states of
  - the N = 64 runs with the seed at every step (engine v0_4; every run folder that exists is read),
  - the N = 64 run with seed 2 put once (2026-12-14) and the N = 64 run without a seed (2026-12-14),
and reproduces, for these runs, the background figures of paper 1 (2026-12-07):

  fig7_1_n64_c                     c against the step (with the no-seed run and the seed-once run)
  fig7_2_n64_large_cells           number of large cells and of nonzero cells (paper 1, Fig. 9-2)
  fig7_3_n64_pair_fractions        share of the inner pairs / outer pairs and digits of the differences (paper 1, Fig. 2-2)
  fig7_4_n64_outer_maps            energy on the outer positions (A, C), B written in (paper 1, Fig. 2-1, lower row)
  fig7_5_n64_background_values     ratio of the edges (0,1,1)/(0,2,2), number of high / low edges of the 64 edges,
                                   energy outside the 64 edges (paper 1, Fig. 7-2 upper row, Fig. 8-1, section 2.6 (a))

Index split as in paper 1: i = 8A + a, j = 8B + b, k = 8C + c.  Outer (A, B, C), inner (a, b, c).
Quantities taken over from the measuring scripts of paper 1:
  edge energy            sum of squares over the inner indices with b in {0, 1} (background channel)
  bg_011_over_022        edge energy at (0,1,1) divided by edge energy at (0,2,2)      (a division, as in paper 1)
  n_high, n_low          among the 64 edges of the octonion table: amplitude >= / < (max + min) / 2
  f_k                    (sum of squares of one pair) / (sum of squares of all cells)   (a division, as in paper 1)
All sums are taken with mpmath at 640 bits from the full saved mantissas.  No random numbers.  No normalization of the runs.
Every plotted number is written to a .tsv with the same name as the figure.

Usage:  python3 plot_paper_seed_every_step_n64_figures_comparable_to_paper1_20261215.py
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
import tri_bigexp_io as tbio  # noqa: E402

V03 = HERE / "unified_engine_v2" / "bigexp_v0_3_sparse_fullsave" / "runs"
V04 = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
EVERY = V04 / "n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215"
ONCE2 = V03 / "n8_n64_same_form_series_tau5000_20261214" / "n64_form_of_n512_eps_1over640000"
NOSEED = V03 / "n8_n64_no_seed_tau5000_20261214" / "n64_no_seed"
N8_PLUS = V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215" / "plus__tau0_table__eps_1over10000"
N8_ALT = V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215" / "alternating__tau0_table__eps_1over10000"
OUT = HERE / "results" / "paper_seed_every_step_figures_20261215"
CACHE = OUT / "n64_state_readout.json"
PREC = 512
TOP_BITS = 8
MAX_STEP = 400          # the every-step runs have 400 steps; the other runs are read up to the same step
A_CONST = 12 - 2 * math.log2(6)

PALETTE = ["#4C78A8", "#E45756", "#F58518", "#54A24B", "#B279A2", "#72B7B2", "#9D755D", "#333333"]
plt.rcParams.update({
    "font.family": "Hiragino Sans", "axes.unicode_minus": False, "font.size": 10, "axes.titlesize": 10.5,
    "axes.labelsize": 10, "legend.fontsize": 8.5, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "figure.dpi": 110, "savefig.dpi": 200, "axes.grid": True, "grid.alpha": 0.25, "grid.linestyle": "--",
})


def read_traj(d, name="trajectory.tsv"):
    rows = []
    with open(d / name, encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            rows.append(dict(zip(head, ln.rstrip("\n").split("\t"))))
    return rows


def c_series(d):
    """(s list, c of one whole step, c of one Tri step or None)."""
    r = read_traj(d)
    s = [int(r[i]["tau"]) for i in range(1, len(r))]
    whole = [2.0 * (int(r[i]["k_tri"]) + float(r[i]["norm_log2"]) - 3.0 * float(r[i - 1]["norm_log2"])) for i in range(1, len(r))]
    tri = None
    if (d / "seed_every_step.tsv").exists():
        a = {int(x["tau"]): float(x["norm_log2_after_seed"]) for x in read_traj(d, "seed_every_step.tsv")}
        tri = [2.0 * (int(r[i]["k_tri"]) + float(r[i]["norm_log2"]) - 3.0 * a[int(r[i - 1]["tau"])]) for i in range(1, len(r))]
    return s, whole, tri, [int(x["nz"]) for x in r]


def read_state(path):
    """All readouts of one N = 64 state.  Sums are mpmath; the returned numbers are floats or log10 values."""
    ents = tbio.load_bigexp_state_mpmath(str(path), prec_bits=PREC + 128)["entries"]
    with mpmath.workprec(PREC + 128):
        emax = max(e for (_, e) in ents.values())
        zero = mpmath.mpf(0)
        inner = [zero] * 4
        outer = [zero] * 4
        blk = {}
        edge = {}
        vmax = zero
        mags = []
        for (i, j, k), (m, e) in ents.items():
            v = mpmath.ldexp(m, e - emax)
            v2 = v * v
            inner[(i % 8) // 2] += v2
            outer[(i // 8) // 2] += v2
            key = (i // 8, j // 8, k // 8)
            blk[key] = blk.get(key, zero) + v2
            if (j % 8) in (0, 1):
                edge[key] = edge.get(key, zero) + v2
            av = abs(v)
            if av > vmax:
                vmax = av
            mags.append(av)
        tot = sum(inner)
        thr = vmax / 2 ** TOP_BITS
        large = sum(1 for x in mags if x >= thr)

        def diffs(f):
            out = []
            for p, q in ((1, 2), (1, 3), (2, 3)):
                dd = f[p] - f[q]
                out.append(float(mpmath.log10(abs(dd))) if dd != 0 else None)
            return out
        fi = [x / tot for x in inner]
        fo = [x / tot for x in outer]
        return {"nz": len(ents), "large": large,
                "f_inner": [float(x) for x in fi], "d_inner": diffs(fi),
                "f_outer": [float(x) for x in fo], "d_outer": diffs(fo),
                "blk": {f"{a},{b},{c}": float(v / tot) for (a, b, c), v in blk.items()},
                "edge": {f"{a},{b},{c}": float(v / tot) for (a, b, c), v in edge.items()}}


def load_all():
    cache = json.load(open(CACHE, encoding="utf-8")) if CACHE.exists() else {}
    runs = {"seed 2 put once (2026-12-14)": ONCE2, "no seed (2026-12-14)": NOSEED}
    if EVERY.exists():
        for d in sorted(p for p in EVERY.iterdir() if p.is_dir() and (p / "states").exists()):
            sign = "+eps at every step" if "__plus__" in d.name else "+eps/-eps alternating"
            runs[f"{sign}, eps = 1/10000"] = d
    out = {}
    for label, d in runs.items():
        ser = []
        for p in sorted((d / "states").glob("state_tau_*.tri2")):
            tau = int(p.stem.split("_")[-1])
            if tau > MAX_STEP:
                continue
            key = f"{d.name}/{p.name}/{p.stat().st_size}"
            if key not in cache:
                cache[key] = read_state(p)
                print("read", key, flush=True)
            ser.append((tau, cache[key]))
        out[label] = (d, ser)
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(cache, open(CACHE, "w", encoding="utf-8"))
    return out


def finish(fig, name, header, rows):
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)
    with open(OUT / f"{name}.tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print("wrote", OUT / f"{name}.png", len(rows), "rows")


def colour(label, n):
    if label.startswith("no seed"):
        return "0.25", "--"
    if label.startswith("seed 2"):
        return PALETTE[6], "-"
    return (PALETTE[0], "-") if label.startswith("+eps at") else (PALETTE[1], "-")


def fig_c(data):
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.4))
    rows = []
    s8, w8, t8, _ = c_series(N8_PLUS)
    for label, (d, _) in data.items():
        s, whole, tri, _ = c_series(d)
        col, ls = colour(label, 0)
        for ax in axes:
            ax.plot([x for x in s if x <= MAX_STEP], [y for x, y in zip(s, whole) if x <= MAX_STEP], lw=1.5, color=col, linestyle=ls, label=f"N = 64, {label}")
        rows += [(label, x, y, "" if tri is None else tri[n]) for n, (x, y) in enumerate(zip(s, whole)) if x <= MAX_STEP]
    for ax in axes:
        ax.plot(s8[:MAX_STEP], [2 * y for y in w8[:MAX_STEP]], lw=1.0, color=PALETTE[3], linestyle=":", label="2 x (c of N = 8, +eps at every step, 1/10000)")
        ax.plot(s8[:MAX_STEP], [y - A_CONST for y in w8[:MAX_STEP]], lw=1.0, color=PALETTE[4], linestyle=":", label="(c of N = 8, +eps at every step, 1/10000) - a")
        ax.set_xlabel("step")
        ax.set_ylabel("c of one whole step")
    rows += [("2 x c(N=8 plus 1/10000)", x, 2 * y, "") for x, y in zip(s8[:MAX_STEP], w8[:MAX_STEP])]
    axes[0].set_title("steps 1 to 400")
    axes[1].set_xlim(0, 80)
    axes[1].set_title("steps 1 to 80")
    axes[0].legend(loc="lower right", fontsize=7.5)
    fig.suptitle("Fig. 7-1: c of the N = 64 runs (512 bit): seed on every cell at every step, seed 2 put once, no seed",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    finish(fig, "fig7_1_n64_c", ["run", "step", "c_whole_step", "c_one_tri_step"], rows)


def fig_cells(data):
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.2))
    rows = []
    for label, (d, ser) in data.items():
        col, ls = colour(label, 0)
        axes[0].plot([t for t, _ in ser], [r["large"] for _, r in ser], lw=1.5, color=col, linestyle=ls, marker="o", ms=3, label=label)
        _, _, _, nz = c_series(d)
        axes[1].plot(range(min(len(nz), MAX_STEP + 1)), nz[:MAX_STEP + 1], lw=1.5, color=col, linestyle=ls, label=label)
        rows += [(label, t, r["large"], r["nz"]) for t, r in ser]
    for ax in axes:
        ax.set_yscale("log")
        ax.set_yticks([1, 8, 64, 512, 4096, 32768, 262144])
        ax.set_yticklabels(["1", "8", "64", "512", "4096", "32768", "262144"])
        ax.set_xlabel("step")
    axes[0].set_title("number of large cells (within 8 bits of the largest), saved steps")
    axes[1].set_title("number of nonzero cells (nz), every step, before the seed is added")
    axes[0].legend(loc="best", fontsize=8)
    fig.suptitle("Fig. 7-2: number of large cells and of nonzero cells, N = 64, 512 bit (counterpart of paper 1, Fig. 9-2)",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    finish(fig, "fig7_2_n64_large_cells", ["run", "step", "cells_within_8bits", "nz"], rows)


def fig_pairs(data):
    labels = [l for l in data if not l.startswith("no seed")]
    fig, axes = plt.subplots(4, len(labels), figsize=(7.0 * len(labels), 15.0), squeeze=False)
    rows = []
    names = ["pair {0,1}", "pair {2,3}", "pair {4,5}", "pair {6,7}"]
    dnames = ["pair {2,3} - pair {4,5}", "pair {2,3} - pair {6,7}", "pair {4,5} - pair {6,7}"]
    cols = ["0.45", PALETTE[0], PALETTE[1], PALETTE[2]]
    for c, label in enumerate(labels):
        ser = data[label][1]
        xs = [t for t, _ in ser]
        for r0, (fk, dk, what) in enumerate((("f_inner", "d_inner", "inner index a (i = 8A + a)"), ("f_outer", "d_outer", "outer index A (i = 8A + a)"))):
            ax = axes[2 * r0, c]
            for n in range(3):
                pts = [(x, r[dk][n]) for x, (_, r) in zip(xs, ser) if r[dk][n] is not None]
                ax.plot([a for a, _ in pts], [b for _, b in pts], lw=1.3, color=PALETTE[n], marker="o", ms=3, label=dnames[n])
            ax.axhline(-PREC * math.log10(2.0), color="0.45", lw=1.0, linestyle="--", label="log10(2^-512)")
            ax.set_ylim(-170, 5)
            ax.set_ylabel("log10 |f_p - f_q|")
            ax.set_title(f"N = 64, {label}\npairs of the {what}: digits of the differences", fontsize=9.5)
            ax.legend(loc="center right", fontsize=8)
            ax = axes[2 * r0 + 1, c]
            for k in range(4):
                ax.plot(xs, [r[fk][k] for _, r in ser], lw=1.4, color=cols[k], marker="o", ms=3, label=names[k])
            ax.set_ylim(-0.03, 1.05)
            ax.set_ylabel("share of each pair, f_k")
            ax.set_title(f"pairs of the {what}: share f_k", fontsize=9.5)
            ax.set_xlabel("step (saved steps)")
            ax.legend(loc="center right", fontsize=8)
        rows += [(label, t) + tuple(r["f_inner"]) + tuple("" if x is None else x for x in r["d_inner"]) + tuple(r["f_outer"])
                 + tuple("" if x is None else x for x in r["d_outer"]) for t, r in ser]
    fig.suptitle("Fig. 7-3: share of the index pairs and digits of the differences between pairs, N = 64, 512 bit "
                 "(same quantities as paper 1, Fig. 2-2)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    finish(fig, "fig7_3_n64_pair_fractions",
           ["run", "step", "fin_01", "fin_23", "fin_45", "fin_67", "log10_din_23_45", "log10_din_23_67", "log10_din_45_67",
            "fout_01", "fout_23", "fout_45", "fout_67", "log10_dout_23_45", "log10_dout_23_67", "log10_dout_45_67"], rows)


def fig_maps(data):
    labels = [l for l in data if not l.startswith("no seed")]
    steps = [0, 30, 60, 200, MAX_STEP]
    plt.rcParams.update({"axes.labelsize": 11, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5})   # letters readable on a page
    fig, axes = plt.subplots(len(labels), len(steps), figsize=(3.3 * len(steps), 3.5 * len(labels)), squeeze=False)
    rows = []
    for r, label in enumerate(labels):
        by = dict(data[label][1])
        for c, st in enumerate(steps):
            ax = axes[r, c]
            ax.grid(False)
            if st not in by:
                ax.set_title(f"{label}\nstep {st}: not saved", fontsize=9.5)
                ax.axis("off")
                continue
            blk = by[st]["blk"]
            best = {}
            for key, v in blk.items():
                a, b, cc = map(int, key.split(","))
                if (a, cc) not in best or v > best[(a, cc)][0]:
                    best[(a, cc)] = (v, b)
            img = [[math.log2(best[(a, cc)][0]) if (a, cc) in best and best[(a, cc)][0] > 0 else -40.0 for cc in range(8)] for a in range(8)]
            im = ax.imshow(img, origin="lower", cmap="viridis", vmin=-24, vmax=-4)
            for (a, cc), (v, b) in best.items():
                ax.text(cc, a, f"{b}", ha="center", va="center", fontsize=10, color="white" if math.log2(v) < -10 else "black")
                rows.append((label, st, a, b, cc, v))
            ax.set_xticks(range(8)); ax.set_yticks(range(8))
            if r == len(labels) - 1:
                ax.set_xlabel("outer index C")
            if c == 0:
                ax.set_ylabel("outer index A")
            ax.set_title(f"{label}\nstep {st}", fontsize=9.5)
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.suptitle("Fig. 7-4: outer positions (A, C), N = 64, 512 bit.  Colour: log2 of the largest block share over B.  "
                 "Number in a cell: B of that block\n(counterpart of paper 1, Fig. 2-1)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    finish(fig, "fig7_4_n64_outer_maps", ["run", "step", "A", "B_of_largest", "C", "share_of_largest_block"], rows)


def fig_bg(data):
    table = {k for k, v in dict(data["no seed (2026-12-14)"][1])[0]["blk"].items() if v > 0}   # the 64 edges of the octonion table
    assert len(table) == 64, len(table)
    plt.rcParams.update({"axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12})   # letters readable on a page
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.6))
    axes = axes.ravel()
    rows = []
    for label, (d, ser) in data.items():
        col, ls = colour(label, 0)
        xs, ratio, nhigh, outside, ch = [], [], [], [], []
        for t, r in ser:
            e = r["edge"]
            amps = [math.sqrt(64.0 * e.get(k, 0.0)) for k in table]
            mid = 0.5 * (min(amps) + max(amps))
            nh = sum(1 for a in amps if a >= mid)
            e011, e022 = e.get("0,1,1", 0.0), e.get("0,2,2", 0.0)
            xs.append(t)
            ratio.append(e011 / e022 if e022 > 0 else float("nan"))
            nhigh.append(nh)
            outside.append(sum(v for k, v in r["blk"].items() if k not in table))
            ch.append(sum(e.values()))
            rows.append((label, t, ratio[-1], nh, 64 - nh, min(amps), max(amps), outside[-1], ch[-1]))
        kw = dict(lw=1.5, color=col, linestyle=ls, marker="o", ms=3, label=label)
        axes[0].plot(xs, ratio, **kw)
        axes[1].plot(xs, nhigh, **kw)
        axes[2].plot(xs, [max(v, 1e-40) for v in outside], **kw)
        axes[3].plot(xs, ch, **kw)
    axes[0].set_title("edge (0,1,1) / edge (0,2,2), energy in the channel b in {0,1}\n(bg_011_over_022 of paper 1, Fig. 7-2)", fontsize=12)
    axes[1].set_title("number of high edges among the 64 edges of the table\n(bg_64edge_n_high of paper 1; low = 64 - high)", fontsize=12)
    axes[2].set_title("share of the sum of squares outside the 64 edges of the table\n(the other 448 outer positions)", fontsize=12)
    axes[2].set_yscale("log")
    axes[3].set_title("share of the sum of squares in the channel b in {0,1}\n(the background channel of paper 1)", fontsize=12)
    for ax in axes:
        ax.set_xlabel("step (saved steps)")
    axes[0].legend(loc="best", fontsize=11)
    fig.suptitle("Fig. 7-5: background values of paper 1 read on the N = 64 runs of this paper\n(512 bit; no state is added)",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    finish(fig, "fig7_5_n64_background_values",
           ["run", "step", "bg_011_over_022", "n_high", "n_low", "edge_amp_min", "edge_amp_max", "share_outside_64_edges", "share_channel_b01"], rows)


def main():
    data = load_all()
    fig_c(data)
    fig_cells(data)
    fig_pairs(data)
    fig_maps(data)
    fig_bg(data)


if __name__ == "__main__":
    main()
