#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
1 歩ごとの増分 c を τ に対して描く（N = 64 と N = 512 を 1 つの図に）。2026-12-14

  c(τ) = L(τ) − 3·L(τ−1),  L = log2( Σ x² )
  つまり Σx²(τ) = 2^c · ( Σx²(τ−1) )³

入力（readout_sum_of_squares_step_increment_from_trajectory_20261214.py の出力。値は一切加工しない）:
  results/readout_sum_of_squares_step_increment_from_trajectory_20261214_N64.tsv
  results/readout_sum_of_squares_step_increment_from_trajectory_20261214_N512.tsv
出力:
  results/plot_sum_of_squares_step_increment_c_vs_tau_N64_N512_20261214.svg / .png

図の中の数値の注記は、入力の該当区間の c の中央値をその場で計算して書く（手打ちしない）。
使い方: python3 plot_sum_of_squares_step_increment_c_vs_tau_N64_N512_20261214.py
"""
import csv
import os
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
STEM = "readout_sum_of_squares_step_increment_from_trajectory_20261214_N{}.tsv"
OUT = os.path.join(RES, "plot_sum_of_squares_step_increment_c_vs_tau_N64_N512_20261214")

BLUE, ORANGE = "#257de0", "#f47230"     # 系列の色（N = 512, N = 64）
INK, INK2, GRID = "#1f1f1f", "#5f5f5f", "#e6e6e6"

# 注記する区間（τ の範囲）。値は入力から中央値で取る。
PLATEAUS = {
    512: [(1, 6), (362, 1710), (1781, 5000)],
    64: [(1, 6), (362, 5000)],
}


def load(n):
    tau, c = [], []
    with open(os.path.join(RES, STEM.format(n)), encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tau.append(int(row["tau"]))
            c.append(float(row["c"]))
    return tau, c


def median_on(tau, c, a, b):
    return statistics.median(v for t, v in zip(tau, c) if a <= t <= b)


def main():
    data = {n: load(n) for n in (512, 64)}
    fig, ax = plt.subplots(figsize=(10.5, 5.6), dpi=200)
    fig.patch.set_facecolor("white")
    for n, col in ((512, BLUE), (64, ORANGE)):
        tau, c = data[n]
        ax.plot(tau, c, color=col, lw=2.0, solid_joinstyle="round", label=f"N = {n}", zorder=3)

    # 区間ごとの値の注記（文字は文字色、系列の色は線だけが担う）
    notes = []
    for n in (512, 64):
        tau, c = data[n]
        for a, b in PLATEAUS[n]:
            notes.append((n, a, b, median_on(tau, c, a, b)))
    place = {  # (N, 区間の始まり) -> 注記の位置（τ, c からのずれ）と揃え
        (512, 1): (150, -1.15, "left", "top"),
        (512, 362): (430, -0.45, "left", "top"),
        (512, 1781): (3390, 0.45, "center", "bottom"),
        (64, 1): (150, 0.45, "left", "bottom"),
        (64, 362): (3390, 0.45, "center", "bottom"),
    }
    for n, a, b, v in notes:
        x, dy, ha, va = place[(n, a)]
        ax.text(x, v + dy, f"N = {n}:  c = {v:.6f}   (τ = {a}–{b})", ha=ha, va=va, fontsize=9.5, color=INK)

    ax.set_xlim(0, 5000)
    ax.set_ylim(-25, 0.8)
    ax.set_xlabel("step  τ", fontsize=11, color=INK)
    ax.set_ylabel("per-step increment  c(τ) = L(τ) − 3 L(τ−1)", fontsize=11, color=INK)
    ax.set_title("Per-step increment c of log₂ Σx²:   Σx²(τ) = 2^c · (Σx²(τ−1))³",
                 fontsize=12.5, color=INK, loc="left", pad=12)
    ax.grid(True, color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#b0b0b0")
    ax.tick_params(colors=INK2, labelsize=10)
    ax.legend(loc="lower right", frameon=False, fontsize=10.5, labelcolor=INK, handlelength=2.2)
    fig.text(0.012, 0.012,
             "L = log₂ Σx² over all cells.  Tri(T) is cubic, so only the coefficient 2^c can change.  "
             "512-bit engine; τ = 1 … 5000, every step.",
             fontsize=8.5, color=INK2, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.035, 1, 1))
    fig.savefig(OUT + ".svg")
    fig.savefig(OUT + ".png")
    for n, a, b, v in notes:
        print(f"N={n} tau={a}..{b} median c = {v:.12f}")
    print("wrote", os.path.relpath(OUT + ".svg", HERE), "and .png")


if __name__ == "__main__":
    main()
