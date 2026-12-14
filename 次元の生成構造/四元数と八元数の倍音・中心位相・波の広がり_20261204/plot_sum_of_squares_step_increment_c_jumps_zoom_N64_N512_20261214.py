#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
1 歩ごとの増分 c のジャンプ部分を、1 歩ごとに拡大して描く（N = 64 と N = 512）。2026-12-14

  c(τ) = L(τ) − 3·L(τ−1),  L = log2( Σ x² )

入力（readout_sum_of_squares_step_increment_from_trajectory_20261214.py の出力。値は一切加工しない）:
  results/readout_sum_of_squares_step_increment_from_trajectory_20261214_N64.tsv
  results/readout_sum_of_squares_step_increment_from_trajectory_20261214_N512.tsv
出力:
  results/plot_sum_of_squares_step_increment_c_jumps_zoom_N64_N512_20261214.svg / .png
  results/plot_sum_of_squares_step_increment_c_jumps_zoom_N64_N512_20261214.txt（各窓の毎歩の値）

パネル：上段 N = 64、下段 N = 512。列は τ の窓（15–60、345–372、1740–1790）。
点 1 つが 1 歩。N = 64 の τ = 1740–1790 は、同じ窓で何も起きていないことを示すために載せる。
縦軸はパネルごとに別（系ごとに c の水準が違うため）。2 つの縦軸を 1 つのパネルに重ねることはしない。
使い方: python3 plot_sum_of_squares_step_increment_c_jumps_zoom_N64_N512_20261214.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
STEM = "readout_sum_of_squares_step_increment_from_trajectory_20261214_N{}.tsv"
OUT = os.path.join(RES, "plot_sum_of_squares_step_increment_c_jumps_zoom_N64_N512_20261214")

COL = {512: "#257de0", 64: "#f47230"}
INK, INK2, GRID = "#1f1f1f", "#5f5f5f", "#e6e6e6"
WINDOWS = [(15, 60), (345, 372), (1740, 1790)]


def load(n):
    d = {}
    with open(os.path.join(RES, STEM.format(n)), encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            d[int(row["tau"])] = float(row["c"])
    return d


def main():
    data = {n: load(n) for n in (64, 512)}
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.4), dpi=200)
    fig.patch.set_facecolor("white")
    lines = []
    for r, n in enumerate((64, 512)):
        for k, (a, b) in enumerate(WINDOWS):
            ax = axes[r][k]
            taus = list(range(a, b + 1))
            cs = [data[n][t] for t in taus]
            ax.plot(taus, cs, color=COL[n], lw=1.2, zorder=2)
            ax.plot(taus, cs, ls="none", marker="o", ms=4.2, mfc=COL[n], mec="white", mew=0.7, zorder=3)
            lo, hi = min(cs), max(cs)
            pad = max((hi - lo) * 0.08, 0.02)
            ax.set_ylim(lo - pad, hi + pad)
            ax.set_xlim(a - 0.8, b + 0.8)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=7))
            ax.ticklabel_format(axis="y", useOffset=False)
            ax.grid(True, color=GRID, lw=0.8, zorder=0)
            ax.set_axisbelow(True)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            for s in ("left", "bottom"):
                ax.spines[s].set_color("#b0b0b0")
            ax.tick_params(colors=INK2, labelsize=9)
            ax.set_title(f"N = {n},  τ = {a}–{b}", fontsize=10.5, color=INK, loc="left")
            if k == 0:
                ax.set_ylabel("c(τ)", fontsize=10.5, color=INK)
            if r == 1:
                ax.set_xlabel("step  τ   (one dot = one step)", fontsize=10, color=INK)
            # 窓の最初と最後の値を、パネルの隅に文字で添える（データに重ねない）
            ax.text(0.03, 0.96, f"τ = {a}:  c = {cs[0]:.6f}", transform=ax.transAxes, fontsize=8.5, color=INK, ha="left", va="top")
            ax.text(0.97, 0.14, f"τ = {b}:  c = {cs[-1]:.6f}", transform=ax.transAxes, fontsize=8.5, color=INK, ha="right", va="bottom")
            lines.append(f"# N={n} tau={a}..{b}")
            lines += [f"{t}\t{c:.12f}" for t, c in zip(taus, cs)]
    fig.suptitle("Per-step increment c(τ) = L(τ) − 3 L(τ−1),  L = log₂ Σx²:  the jumps, one step per dot",
                 fontsize=12.5, color=INK, x=0.012, ha="left")
    fig.text(0.012, 0.010,
             "Each panel has its own vertical scale.  N = 64 at τ = 1740–1790 is shown to make clear that nothing happens there for N = 64.",
             fontsize=8.5, color=INK2, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.03, 1, 0.955))
    fig.savefig(OUT + ".svg")
    fig.savefig(OUT + ".png")
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("# c(tau) in the plotted windows, read from the trajectory-increment TSVs (no processing)\n")
        f.write("\n".join(lines) + "\n")
    print("wrote", os.path.relpath(OUT + ".svg", HERE), ".png .txt")


if __name__ == "__main__":
    main()
