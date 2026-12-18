#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
1 歩ごとの増分 c を τ に対して描く（N = 64 基点の状態、区画 (0,0,0) の 1 マスを (1+ε) 倍、10 万歩）。2026-12-18

  c(τ) = L(τ) − 3·L(τ−1),  L = log2( Σ x² )

書式は plot_sum_of_squares_step_increment_c_vs_tau_N64_N512_20261214.py と同じ（比べるため）。
入力（readout_sum_of_squares_step_increment_c_from_trajectory_n64_base_point_one_cell_times_1_plus_eps_
long_run_to_100000_steps_20261218.py の出力。値は一切加工しない）:
  results/<その名前>_{1over16,1over1024,1over640000}.tsv
出力:
  results/<このファイル名>.svg / .png
  上段: τ = 1 … 100000 の全体。下段: ε = 1/16 の転移のまわり（毎歩の点）。
図の中の数値（転移の歩、区間の中央値）は入力からその場で計算して書く（手打ちしない）。
使い方: python3 <このファイル>
"""
import csv
import os
import statistics

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "c_vs_tau_20261218"   # svg の内部 ID を毎回同じにする
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
STEM = ("readout_sum_of_squares_step_increment_c_from_trajectory_n64_base_point_one_cell_times_1_plus_eps_"
        "long_run_to_100000_steps_20261218_{}.tsv")
OUT = os.path.join(RES, os.path.splitext(os.path.basename(__file__))[0])

BLUE, ORANGE, GREEN = "#257de0", "#f47230", "#1a9a6c"
# 色の検証の記録: results/<このファイル名>_palette_check.txt（FAIL なし、WARN 2 件。緑を破線にし、段ごとに文字で注記して補っている）
INK, INK2, GRID = "#1f1f1f", "#5f5f5f", "#e6e6e6"
RUNS = [("1over16", "ε = 1/16", ORANGE, "-", 2.0),
        ("1over1024", "ε = 1/1024", BLUE, "-", 2.0),
        ("1over640000", "ε = 1/640000", GREEN, (0, (4, 3)), 2.0)]
THRESH = 0.01      # |c − (前の段の値)| がこれを超えた最初の歩を転移の始まりとする
HALF = 30          # 下段に描く幅（転移の始まりの前後）


def load(name):
    tau, c = [], []
    with open(os.path.join(RES, STEM.format(name)), encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tau.append(int(row["tau"]))
            c.append(float(row["c"]))
    return tau, c


def style(ax):
    ax.grid(True, color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#b0b0b0")
    ax.tick_params(colors=INK2, labelsize=10)


def main():
    data = {name: load(name) for name, *_ in RUNS}
    tau, c = data["1over16"]
    before = statistics.median(c[1:1000])
    start = next(t for t, v in zip(tau, c) if t > 10 and abs(v - before) > THRESH)
    after = statistics.median(v for t, v in zip(tau, c) if t >= start + 100)
    end = next(t for t, v in zip(tau, c) if t > start and abs(v - after) < 1e-9)

    fig, (ax, az) = plt.subplots(2, 1, figsize=(10.5, 8.6), dpi=200, gridspec_kw={"height_ratios": [1, 1]})
    fig.patch.set_facecolor("white")
    for name, label, col, ls, lw in RUNS:
        t, v = data[name]
        ax.plot(t, v, color=col, lw=lw, ls=ls, label=label, zorder=3)
    ax.set_xlim(0, 100000)
    ax.set_ylim(-2.35, 0.35)
    ax.set_ylabel("per-step increment  c(τ) = L(τ) − 3 L(τ−1)", fontsize=11, color=INK)
    ax.set_title("Per-step increment c of log₂ Σx²:   N = 64 base-point state, one cell × (1+ε)",
                 fontsize=12.5, color=INK, loc="left", pad=12)
    ax.text(start + 1500, after + 0.08, f"ε = 1/16:  c = {after + 0.0:.1e}   (τ ≥ {end})", fontsize=9.5, color=INK,
            ha="left", va="bottom")
    ax.text(start + 1500, before + 0.10,
            "ε = 1/1024, 1/640000:  c = {:.6f}, {:.6f}   (τ = 1000–100000, median)".format(
                statistics.median(data["1over1024"][1][999:]), statistics.median(data["1over640000"][1][999:])),
            fontsize=9.5, color=INK, ha="left", va="bottom")
    ax.text(start + 1500, -1.0, f"ε = 1/16 leaves c = {before:.6f} at τ = {start}", fontsize=9.5, color=INK,
            ha="left", va="center")
    style(ax)
    ax.legend(loc="center right", frameon=False, fontsize=10.5, labelcolor=INK, handlelength=2.6)

    lo, hi = start - HALF, start + HALF
    for name, label, col, ls, lw in RUNS:
        t, v = data[name]
        seg = [(a, b) for a, b in zip(t, v) if lo <= a <= hi]
        az.plot([a for a, _ in seg], [b for _, b in seg], color=col, lw=lw, ls=ls, zorder=3,
                marker="o" if name == "1over16" else None, ms=4.5, mfc=col, mec="white", mew=0.8)
    az.set_xlim(lo, hi)
    az.set_ylim(-2.35, 0.35)
    az.set_xlabel("step  τ", fontsize=11, color=INK)
    az.set_ylabel("c(τ)   (every step)", fontsize=11, color=INK)
    az.set_title(f"The transition of ε = 1/16:  τ = {lo} … {hi}", fontsize=11.5, color=INK, loc="left", pad=8)
    az.text(lo + 1, -1.0, f"|c − ({before:.3f})| > {THRESH} first at τ = {start}\nc = {after + 0.0:.1e} from τ = {end}",
            fontsize=9.5, color=INK, ha="left", va="center")
    style(az)
    fig.text(0.012, 0.010,
             "L = log₂ Σx² over all cells.  512-bit engine; every step from the trajectory.  "
             "The two smaller ε stay on c = −2 and lie on top of each other.",
             fontsize=8.5, color=INK2, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    fig.savefig(OUT + ".svg", metadata={"Date": None})          # 作成日時を書かない（毎回同じファイルにする）
    fig.savefig(OUT + ".png", metadata={"Software": None})
    print(f"before = {before:.12f}  start = {start}  end = {end}  after = {after:.12f}")
    for t, v in zip(tau, c):
        if start - 4 <= t <= end + 1:
            print(t, f"{v:.9f}")
    print("wrote", os.path.relpath(OUT + ".png", HERE))
    # 実行記録：入力と出力の sha256、作図ライブラリの版（同じ版で回し直せば同じ sha256 になる）
    import hashlib
    import sys
    def sha(path):
        return hashlib.sha256(open(path, "rb").read()).hexdigest()
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write(f"python {sys.version.split()[0]}  matplotlib {matplotlib.__version__}\n")
        f.write(f"before = {before:.12f}  start = {start}  end = {end}  after = {after:.12f}\n")
        for name, *_ in RUNS:
            f.write(f"input  {sha(os.path.join(RES, STEM.format(name)))}  {STEM.format(name)}\n")
        for ext in (".svg", ".png"):
            f.write(f"output {sha(OUT + ext)}  {os.path.basename(OUT) + ext}\n")


if __name__ == "__main__":
    main()
