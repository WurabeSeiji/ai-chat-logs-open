#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Σ xₙ² = R² と読んだときの R そのものを τ に対して描く（N = 64 と N = 512）。2026-12-14

  R(τ) = sqrt( Σ x² ) ,  log2 R(τ) = E(τ) + norm_log2(τ)

エンジンは 1 歩ごとに E ← 3E + k_tri と更新し（E(0) = 0）、norm_log2 = log2(√Σ(保存値)²) を
軌跡に記録している。真の値は 保存値 × 2^E。ここでは E を Python の整数で厳密に積み上げ、
記録された norm_log2（倍精度）を足すだけで、割り算・正規化・近似式は入れない。走行はしない。

入力（軌跡の記録。値は加工しない）:
  N=64 : unified_engine_v2/bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512/trajectory.tsv
  N=512: unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212/
         stage1_tau0_to_400/trajectory.tsv , stage2_tau400_to_5000/trajectory.tsv
出力（results/）:
  plot_R_from_sum_of_squares_vs_tau_linear_axis_N64_N512_20261214.svg / .png      縦軸 R（そのまま）
  plot_R_from_sum_of_squares_vs_tau_log_axis_N64_N512_20261214.svg / .png         縦軸 R（対数軸）
  plot_R_from_sum_of_squares_vs_tau_double_log_axis_N64_N512_20261214.svg / .png  縦軸 log10 R を対数軸（τ = 0〜5000 の全体）
  plot_R_from_sum_of_squares_vs_tau_N64_N512_20261214_values.tsv                  毎歩の log10 R と log10(log10 R)
  plot_R_from_sum_of_squares_vs_tau_N64_N512_20261214.txt                         実行記録

R は 3 乗ずつ大きくなるので、そのままの軸で描けるのは倍精度の上限（約 1.8×10^308）までの歩、
対数軸でも log10 R が 3 倍ずつ大きくなるので初めの十数歩だけになる。走行の全体（τ = 5000 まで）は
対数をもう一度取った軸（3 枚目）でしか 1 枚に入らない。どの歩まで描いたかは図と txt に書く。

使い方: python3 plot_R_from_sum_of_squares_vs_tau_linear_and_log_N64_N512_20261214.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
from mpmath import mp, mpf, log10, floor, nstr

mp.prec = 12000

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
R512 = "unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212"
RUNS = {
    64: ["unified_engine_v2/bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512/trajectory.tsv"],
    512: [R512 + "/stage1_tau0_to_400/trajectory.tsv", R512 + "/stage2_tau400_to_5000/trajectory.tsv"],
}
STEM = "plot_R_from_sum_of_squares_vs_tau_{}_N64_N512_20261214"
BASE = os.path.join(RES, "plot_R_from_sum_of_squares_vs_tau_N64_N512_20261214")

BLUE, ORANGE = "#257de0", "#f47230"     # 系列の色（N = 512, N = 64）
COL = {512: BLUE, 64: ORANGE}
INK, INK2, GRID = "#1f1f1f", "#5f5f5f", "#e6e6e6"
FLOAT_MAX_LOG10 = 308.25                # 倍精度で表せる上限 1.797…×10^308 の log10
TAU_LOG_MAX = 12                        # 対数軸の図で描く最後の歩

LOG10_2 = log10(mpf(2))
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def load(n):
    """τ -> (k_tri, norm_log2)。同じ τ が 2 つの段にあるときは先の段の行を使う。"""
    rows = {}
    for p in RUNS[n]:
        with open(os.path.join(HERE, p), encoding="utf-8") as f:
            head = f.readline().rstrip("\n").split("\t")
            ik, inorm = head.index("k_tri"), head.index("norm_log2")
            for line in f:
                q = line.rstrip("\n").split("\t")
                if len(q) < len(head):
                    continue
                rows.setdefault(int(q[0]), (int(q[ik]), q[inorm]))
    return rows


def log10_R(n):
    """τ ごとの log10 R（mpf）。E は整数で厳密。"""
    rows = load(n)
    taus = sorted(rows)
    assert taus == list(range(taus[-1] + 1)), "歩が抜けている"
    out, E = [], 0
    for t in taus:
        k, norm = rows[t]
        if t > 0:
            E = 3 * E + k
        out.append((mpf(E) + mpf(norm)) * LOG10_2)
    return out


def sci(l10, digits=4):
    """log10 の値から「m×10^e」の文字列（m は digits 桁）。"""
    e = int(floor(l10))
    m = mpf(10) ** (l10 - e)
    return f"{nstr(m, digits)}×10^{e}"


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#b5b5b5")
    ax.tick_params(colors=INK2, labelsize=10)
    ax.grid(True, color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)


def save(fig, key):
    out = os.path.join(RES, STEM.format(key))
    fig.savefig(out + ".svg", facecolor="white")
    fig.savefig(out + ".png", facecolor="white")
    plt.close(fig)
    P(f"  -> results/{STEM.format(key)}.svg / .png")


def main():
    L = {n: log10_R(n) for n in (512, 64)}
    P("Σ x² = R² と読んだときの R（軌跡の記録から。log2 R = E + norm_log2、E は整数で厳密）")
    for n in (512, 64):
        P(f"  N = {n}: τ = 0〜{len(L[n]) - 1}")
    P()

    # 毎歩の値の表
    with open(BASE + "_values.tsv", "w", encoding="utf-8") as f:
        f.write("tau\tlog10_R_N64\tlog10_log10_R_N64\tlog10_R_N512\tlog10_log10_R_N512\n")
        for t in range(len(L[64])):
            f.write(f"{t}\t{nstr(L[64][t], 20)}\t{nstr(log10(L[64][t]), 17)}"
                    f"\t{nstr(L[512][t], 20)}\t{nstr(log10(L[512][t]), 17)}\n")
    P("初めの歩の R")
    P("  tau   N = 64                N = 512")
    for t in range(0, TAU_LOG_MAX + 1):
        P(f"  {t:3d}   {sci(L[64][t]):20s}  {sci(L[512][t])}")
    P()
    last = {n: max(t for t, v in enumerate(L[n]) if v < FLOAT_MAX_LOG10) for n in (512, 64)}
    for n in (512, 64):
        P(f"  N = {n}: 倍精度（上限 約 1.8×10^308）で表せる最後の歩は τ = {last[n]}（R = {sci(L[n][last[n]])}）、"
          f"τ = {last[n] + 1} で R = {sci(L[n][last[n] + 1])}")
    tmax = len(L[512]) - 1
    for n in (512, 64):
        P(f"  N = {n}: τ = {tmax} で log10 R = {sci(log10(L[n][tmax]))}、log10(log10 R) = {nstr(log10(L[n][tmax]), 12)}")
    gap = log10(L[512][tmax]) - log10(L[64][tmax])
    slope = (log10(L[512][tmax]) - log10(L[512][tmax - 1]))
    P(f"  τ = {tmax} での 2 本の差 log10(log10 R_512) − log10(log10 R_64) = {nstr(gap, 12)}")
    P(f"  N = 512 の最後の 1 歩での log10(log10 R) の増分 = {nstr(slope, 15)}（log10 3 = {nstr(log10(mpf(3)), 15)}）")
    P()
    P("図")

    # ---- 図 1：縦軸 R そのまま ----
    tl = max(last.values())
    fig, ax = plt.subplots(figsize=(10.5, 5.6), dpi=200)
    fig.patch.set_facecolor("white")
    for n in (512, 64):
        ts = [t for t in range(tl + 1) if L[n][t] < FLOAT_MAX_LOG10]
        ys = [float(mpf(10) ** L[n][t]) for t in ts]
        ax.plot(ts, ys, color=COL[n], lw=2.0, marker="o", ms=6, mec="white", mew=1.2,
                label=f"N = {n}", zorder=3, clip_on=False)
    style(ax)
    ax.set_xlim(-0.2, tl + 0.2)
    ax.set_ylim(bottom=0)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("step τ", fontsize=11, color=INK)
    ax.set_ylabel("R  (linear axis)", fontsize=11, color=INK)
    ax.legend(loc="upper left", frameon=False, fontsize=10, bbox_to_anchor=(0.0, 1.0))
    # 値の一覧（線の無い左側に置く）
    txt = ["  τ      N = 64                  N = 512"]
    for t in range(tl + 2):
        txt.append(f"  {t}      {sci(L[64][t]):22s}  {sci(L[512][t])}")
    ax.text(0.03, 0.80, "\n".join(txt), transform=ax.transAxes, ha="left", va="top",
            fontsize=9.5, color=INK, family="monospace")
    ax.text(0.03, 0.80 - 0.062 * (len(txt) + 0.6),
            f"τ = {tl + 1} is beyond the largest double-precision number (about 1.8×10^308),\n"
            "so the linear axis ends at the step before.",
            transform=ax.transAxes, ha="left", va="top", fontsize=9.5, color=INK2)
    fig.suptitle("R read from  Σ xₙ² = R²,  linear axis", x=0.012, ha="left", fontsize=14, color=INK)
    fig.text(0.012, 0.012,
             "R = sqrt(Σ x²) from the run records (log2 R = E + norm_log2, E exact integer). "
             "R(τ+1) = 2^(c/2) · R(τ)³ at every step.",
             ha="left", va="bottom", fontsize=8.5, color=INK2)
    fig.tight_layout(rect=(0, 0.035, 1, 0.94))
    save(fig, "linear_axis")

    # ---- 図 2：縦軸 R の対数軸（log10 R を等間隔に置く）----
    fig, ax = plt.subplots(figsize=(10.5, 5.6), dpi=200)
    fig.patch.set_facecolor("white")
    ts = list(range(TAU_LOG_MAX + 1))
    for n in (512, 64):
        ax.plot(ts, [float(L[n][t]) for t in ts], color=COL[n], lw=2.0, marker="o", ms=6,
                mec="white", mew=1.2, zorder=3, clip_on=False,
                label=f"N = {n}   (R = {sci(L[n][TAU_LOG_MAX])} at τ = {TAU_LOG_MAX})")
    style(ax)
    ax.set_xlim(-0.2, TAU_LOG_MAX + 0.2)
    ax.set_ylim(bottom=0)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "1" if v == 0 else f"$10^{{{int(round(v)):,}}}$".replace(",", "{,}")))
    ax.set_xlabel("step τ", fontsize=11, color=INK)
    ax.set_ylabel("R  (logarithmic axis)", fontsize=11, color=INK)
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    ax.text(0.03, 0.62,
            f"On a logarithmic axis the height is log R, and log R itself\n"
            f"grows about threefold per step, so only τ = 0–{TAU_LOG_MAX} is drawn.\n"
            f"At τ = {tmax}:  log10 R = {sci(log10(L[512][tmax]))}  (N = 512),\n"
            f"                  log10 R = {sci(log10(L[64][tmax]))}  (N = 64).",
            transform=ax.transAxes, ha="left", va="top", fontsize=9.5, color=INK2)
    fig.suptitle("R read from  Σ xₙ² = R²,  logarithmic axis", x=0.012, ha="left", fontsize=14, color=INK)
    fig.text(0.012, 0.012,
             "R = sqrt(Σ x²) from the run records (log2 R = E + norm_log2, E exact integer).",
             ha="left", va="bottom", fontsize=8.5, color=INK2)
    fig.tight_layout(rect=(0, 0.035, 1, 0.94))
    save(fig, "log_axis")

    # ---- 図 3：log10 R を対数軸に（τ = 0〜5000 の全体）----
    fig, ax = plt.subplots(figsize=(10.5, 5.6), dpi=200)
    fig.patch.set_facecolor("white")
    ts = list(range(tmax + 1))
    for n in (512, 64):
        ax.plot(ts, [float(log10(L[n][t])) for t in ts], color=COL[n], lw=2.0,
                label=f"N = {n}", zorder=3)
    style(ax)
    ax.set_xlim(0, tmax)
    ax.set_ylim(0, None)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"$10^{{{int(round(v)):,}}}$".replace(",", "{,}")))
    ax.set_xlabel("step τ", fontsize=11, color=INK)
    ax.set_ylabel("log10 R  (logarithmic axis)", fontsize=11, color=INK)
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    ax.text(0.03, 0.80,
            f"The two lines differ by {nstr(gap, 4)} on this axis at τ = {tmax} and lie on top of each other.\n"
            f"Slope: {nstr(slope, 6)} per step  (log10 3 = {nstr(log10(mpf(3)), 6)}).\n"
            f"At τ = {tmax}:  R = 10^({sci(log10(L[512][tmax]))})  (N = 512),   R = 10^({sci(log10(L[64][tmax]))})  (N = 64).",
            transform=ax.transAxes, ha="left", va="top", fontsize=9.5, color=INK2)
    fig.suptitle("R read from  Σ xₙ² = R²,  whole run:  log10 R on a logarithmic axis",
                 x=0.012, ha="left", fontsize=14, color=INK)
    fig.text(0.012, 0.012,
             "R = sqrt(Σ x²) from the run records (log2 R = E + norm_log2, E exact integer). "
             "Tick label 10^k on this axis means R = 10^(10^k).",
             ha="left", va="bottom", fontsize=8.5, color=INK2)
    fig.tight_layout(rect=(0, 0.035, 1, 0.94))
    save(fig, "double_log_axis")

    P(f"  -> results/{os.path.basename(BASE)}_values.tsv")
    with open(BASE + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
