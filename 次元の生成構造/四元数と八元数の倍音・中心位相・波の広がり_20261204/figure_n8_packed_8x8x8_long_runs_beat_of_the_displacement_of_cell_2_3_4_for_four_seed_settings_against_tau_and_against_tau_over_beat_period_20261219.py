#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：びっちり詰めた 8×8×8 の 4 万歩の走行 4 本の、マス (2,3,4) の変位のうなり。2026-12-19

入力: results/readout_n8_packed_8x8x8_long_run_to_40000_three_neighbours_times_1_plus_eps_displacement_at_even_and_next_step_every_20_steps_static_swing_moving_parts_along_i_j_k_and_their_turning_points_20261219.tsv
      （20 歩おき。u(2,3,4)_even = 偶数歩 τ のマス (2,3,4) の変位、u(2,3,4)_next = 歩 τ+1 の変位、max_abs_u_even = 全マスの |u| の最大）
この図のために入力から拾う数（.txt に書く。割り算はこの作図の中だけ）:
  peak   : u(2,3,4)_even が最初に増加から減少に変わる歩と、その値
  return : そのあと最初に減少から増加に変わる歩（うなり 1 回の終わり）= T
  change : 全マスの |u| の最大が初めて 0.1 を超える歩（別の状態に移る歩）
パネル:
  (a) u(2,3,4)_even を τ に対して（状態が移る歩の手前まで）。凡例に peak・return・change の歩を書く
  (b) 横軸 τ/T、縦軸 u(2,3,4)_even ÷ peak の値
  (c) 横軸 τ/T、縦軸 u(2,3,4)_next ÷ peak の値
色は dataviz の既定の系列色 1〜4（この順で検証済みの組）。線の端に名前を書く。乱数は使わない。
出力: results/<このファイル名>.png、.svg、.txt（拾った数と実行記録）、同じ内容を縦に並べたスマホ用 _portrait_for_phone.png、.svg
使い方: python3 このファイル
"""
import csv
import hashlib
import pathlib
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
IN = HERE / "results" / "readout_n8_packed_8x8x8_long_run_to_40000_three_neighbours_times_1_plus_eps_displacement_at_even_and_next_step_every_20_steps_static_swing_moving_parts_along_i_j_k_and_their_turning_points_20261219.tsv"
OUT = HERE / "results" / pathlib.Path(__file__).stem
RUNS = [("different_eps_i_1over16__j_1over32__k_1over64", "i 1/16, j 1/32, k 1/64", "#257de0"),
        ("equal_eps_1over16_on_i_j_k", "1/16 on i, j, k", "#f47230"),
        ("equal_eps_1over32_on_i_j_k", "1/32 on i, j, k", "#00b894"),
        ("equal_eps_1over64_on_i_j_k", "1/64 on i, j, k", "#f2a600")]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def draw(data, portrait, suffix):
    FS = 12 if portrait else 10
    plt.rcParams.update({"font.size": FS})
    if portrait:
        fig, axes = plt.subplots(3, 1, figsize=(7.4, 16.5), dpi=200)
    else:
        fig, axes = plt.subplots(1, 3, figsize=(18.5, 5.4), dpi=200, gridspec_kw={"width_ratios": (1.7, 1, 1)})
    for ax in axes:
        ax.grid(True, color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.axhline(0, color=INK2, linewidth=0.8)
    ax = axes[0]
    for name, label, col in RUNS:
        tau, ue, un, tp, vp, T, ch = data[name]
        ax.plot(tau, ue, color=col, linewidth=2, label=f"{label}:  peak τ = {tp},  back at zero τ = {T},  change τ = {ch}" if not portrait else f"{label}: peak {tp}, zero {T}, change {ch}")
        ax.plot([tp], [vp], "o", color=col, markersize=7, markeredgecolor="white", markeredgewidth=1.5)
    ax.set_xlim(0, 16000)
    ax.set_ylim(-0.5e-5, 16.5e-5 if not portrait else 19.5e-5)
    ax.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, fontsize=FS - 1.5, loc="upper right", handlelength=1.6)
    ax.set_xlabel("step τ (even steps, every 20 steps)")
    ax.set_ylabel("displacement u of cell (2,3,4)")
    ax.set_title("(a) One beat, then the displacement leaves the frame\n(each line ends where the state changes)", fontsize=FS + 0.5, loc="left", color=INK)
    for ax, which, ttl, ylim in ((axes[1], 1, "(b) Even steps, scaled: τ / T and u / (peak value)", (-0.3, 4.0)),
                                 (axes[2], 2, "(c) Next (odd) steps: τ / T and u / (even-step peak)", (-10.0, 14.0))):
        for name, label, col in RUNS:
            tau, ue, un, tp, vp, T, ch = data[name]
            y = [v / vp for v in (ue, un)[which - 1]]
            x = [t / T for t in tau]
            ax.plot(x, y, color=col, linewidth=2, label=f"{label}:  change at {ch / T:.2f} T")
            ax.axvline(ch / T, color=col, linewidth=1.2, linestyle=(0, (2, 2)))
        ax.set_xlim(0, 2.15)
        ax.set_ylim(*ylim)
        ax.set_xlabel("τ / T")
        ax.set_title(ttl + "\n(dotted: step at which the state changes)", fontsize=FS + 0.5, loc="left", color=INK)
    axes[1].set_ylabel("u / peak value")
    axes[1].legend(title="ε on the three neighbours", frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, fontsize=FS - 1.5, title_fontsize=FS - 1.5, loc="upper left")
    title = "Packed 8×8×8 (N = 8), three neighbours of cell (0,0,0) times (1 + ε):" + ("\n" if portrait else " ") + "long beat of the displacement on top of the 2-step swing"
    note = ["u = [x_c / x_r](changed run) ÷ [x_c / x_r](reference run) − 1, ruler cell r = (7,7,7).", "Runs to 40000 steps, 512 bit.",
            "Lines are drawn up to the step where max |u| first exceeds 0.1.", "T = step at which the even-step displacement is back at zero."]
    fig.suptitle(title, fontsize=FS + 2, color=INK, x=0.012 if not portrait else 0.03, ha="left")
    fig.text(0.012 if not portrait else 0.03, 0.012 if not portrait else 0.006, ("\n" if portrait else " ").join(note), fontsize=FS - 1.5, color=INK2, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.04, 1, 0.94) if not portrait else (0, 0.05, 1, 0.955))
    fig.savefig(str(OUT) + suffix + ".png")
    fig.savefig(str(OUT) + suffix + ".svg")
    plt.close(fig)


def main():
    rows = list(csv.DictReader(open(IN, encoding="utf-8"), delimiter="\t"))
    data, rec = {}, []
    for name, label, col in RUNS:
        R = [r for r in rows if r["run"] == name]
        tau = [int(r["tau_even"]) for r in R]
        ue = [float(r["u(2,3,4)_even"]) for r in R]
        un = [float(r["u(2,3,4)_next"]) for r in R]
        mx = [float(r["max_abs_u_even"]) for r in R]
        change = next(t for t, m in zip(tau, mx) if t > 0 and m > 0.1)
        n = tau.index(change)
        turns = [k for k in range(1, n - 1) if (ue[k] - ue[k - 1]) * (ue[k + 1] - ue[k]) < 0]
        kp, kr = turns[0], turns[1]
        data[name] = (tau[:n], ue[:n], un[:n], tau[kp], ue[kp], tau[kr], change)
        rec.append(f"{name}\tpeak tau {tau[kp]}\tpeak value {ue[kp]:.9e}\treturn tau T {tau[kr]}\tvalue at return {ue[kr]:.3e}\tchange tau {change}\tchange/T {change / tau[kr]:.4f}\tpeak tau/T {tau[kp] / tau[kr]:.4f}")
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
    draw(data, False, "")
    draw(data, True, "_portrait_for_phone")
    sha = hashlib.sha256(IN.read_bytes()).hexdigest()
    pathlib.Path(str(OUT) + ".txt").write_text(
        "\n".join([f"run record {time.strftime('%Y-%m-%d %H:%M:%S')}  matplotlib {matplotlib.__version__}", f"input {IN.name}", f"input sha256 {sha}",
                   "numbers picked from the input for the figure:"] + rec) + "\n", encoding="utf-8")
    print("\n".join(rec))


if __name__ == "__main__":
    main()
