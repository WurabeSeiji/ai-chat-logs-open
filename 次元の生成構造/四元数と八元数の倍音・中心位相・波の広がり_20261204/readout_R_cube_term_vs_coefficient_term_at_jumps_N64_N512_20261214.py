#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
R の図で c のジャンプが見えない理由を数値で出す（N = 64 と N = 512）。2026-12-14

Σ xₙ² = R² と読むと、毎歩
    R(τ) = 2^(c(τ)/2) · R(τ−1)³
したがって
    log10 R(τ) = 3·log10 R(τ−1)  +  (c(τ)/2)·log10 2
                 └ 3 乗の項 ┘        └ 係数の項 ┘
ジャンプ（c の変化）は係数の項だけを変える。この 2 つの項を毎歩ならべて大きさを比べる。

計算（軌跡の記録だけを使う。走行はしない。乱数・正規化なし）:
  エンジンは E ← 3E + k_tri（E(0) = 0）と更新し、norm_log2 = log2(√Σ(保存値)²) を記録する。
    log2 R(τ)      = E(τ) + norm_log2(τ)
    3 乗の項       = 3·(E(τ−1) + norm_log2(τ−1))·log10 2
    係数の項       = (k_tri(τ) + norm_log2(τ) − 3·norm_log2(τ−1))·log10 2   （= (c/2)·log10 2）
  E は Python の整数で厳密に積み上げる。norm_log2 は倍精度の記録なので係数の項は 12〜13 桁。
  3 乗の項は mpmath（精度 400 ビット）で先頭 20 桁と 10 の指数を出す。
  「係数の項 ÷ 3 乗の項」は 2 つの大きさを比べるための読出し側の割り算（状態には入れない）。

入力:
  N=64 : unified_engine_v2/bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512/trajectory.tsv
  N=512: unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212/
         stage1_tau0_to_400/trajectory.tsv , stage2_tau400_to_5000/trajectory.tsv
出力（results/）:
  readout_R_cube_term_vs_coefficient_term_at_jumps_N64_N512_20261214.txt / .json   区間とジャンプの表
  readout_R_cube_term_vs_coefficient_term_at_jumps_N64_N512_20261214_per_step.tsv  毎歩の 2 つの項
  readout_R_cube_term_vs_coefficient_term_at_jumps_N64_N512_20261214.svg / .png    図（英語）

使い方: python3 readout_R_cube_term_vs_coefficient_term_at_jumps_N64_N512_20261214.py
"""
import json
import os
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from mpmath import mp, mpf, log10, floor, nstr

mp.prec = 400

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
R512 = "unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212"
RUNS = {
    64: ["unified_engine_v2/bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512/trajectory.tsv"],
    512: [R512 + "/stage1_tau0_to_400/trajectory.tsv", R512 + "/stage2_tau400_to_5000/trajectory.tsv"],
}
OUT = os.path.join(RES, "readout_R_cube_term_vs_coefficient_term_at_jumps_N64_N512_20261214")

# c が一定の区間（τ の範囲）。check_step_increment_c_plateaus_against_closed_forms_20261214.py と同じ区間。
PLATEAUS = {
    64: [(1, 20), (362, 5000)],
    512: [(1, 20), (362, 1710), (1781, 5000)],
}

BLUE, ORANGE = "#257de0", "#f47230"     # 系列の色（N = 512, N = 64）
COL = {512: BLUE, 64: ORANGE}
INK, INK2, GRID = "#1f1f1f", "#5f5f5f", "#e6e6e6"

LOG10_2 = log10(mpf(2))
LOG10_2_F = float(LOG10_2)
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def load(n):
    rows = {}
    for p in RUNS[n]:
        with open(os.path.join(HERE, p), encoding="utf-8") as f:
            head = f.readline().rstrip("\n").split("\t")
            ik, inorm = head.index("k_tri"), head.index("norm_log2")
            for line in f:
                q = line.rstrip("\n").split("\t")
                if len(q) < len(head):
                    continue
                rows.setdefault(int(q[0]), (int(q[ik]), float(q[inorm])))
    taus = sorted(rows)
    assert taus == list(range(taus[-1] + 1)), "歩が抜けている"
    return [rows[t] for t in taus]


def sci(x, digits=6):
    """mpf（正）を「m×10^e」の文字列に。"""
    e = int(floor(log10(x)))
    return f"{nstr(x / mpf(10) ** e, digits)}×10^{e}"


def series(n):
    """毎歩の (tau, c, 係数の項, 3 乗の項(mpf), log10 R(mpf))。τ ≥ 1。"""
    rows = load(n)
    out, E_prev = [], 0
    for t in range(1, len(rows)):
        k, norm = rows[t]
        norm_prev = rows[t - 1][1]
        half_c = k + norm - 3 * norm_prev            # = c/2
        coef = half_c * LOG10_2_F                    # 係数の項（log10）
        cube = 3 * (mpf(E_prev) + mpf(norm_prev)) * LOG10_2
        E = 3 * E_prev + k
        l10R = (mpf(E) + mpf(norm)) * LOG10_2
        out.append((t, 2 * half_c, coef, cube, l10R))
        E_prev = E
    return out


def main():
    data = {n: series(n) for n in (512, 64)}
    res = {"log10_2": nstr(LOG10_2, 20), "runs": {}}

    P("log10 R(τ) = 3·log10 R(τ−1) + (c(τ)/2)·log10 2    （3 乗の項 ＋ 係数の項）")
    P(f"log10 2 = {nstr(LOG10_2, 20)}")
    P()

    # 毎歩の表
    with open(OUT + "_per_step.tsv", "w", encoding="utf-8") as f:
        f.write("N\ttau\tc\tcoefficient_term_log10\tcube_term_log10\tlog10_R\tcoefficient_over_cube\n")
        for n in (64, 512):
            for t, c, coef, cube, l10R in data[n]:
                ratio = mpf(coef) / cube
                f.write(f"{n}\t{t}\t{c:.12f}\t{coef:.13f}\t{nstr(cube, 20)}\t{nstr(l10R, 20)}\t{nstr(ratio, 8)}\n")

    for n in (64, 512):
        d = data[n]
        by_tau = {r[0]: r for r in d}
        P(f"== N = {n} ==")
        P("  c が一定の区間（区間内の中央値）")
        P("    τ の範囲        c                 係数の項 (c/2)·log10 2    1 歩あたり R にかかる係数 2^(c/2)")
        plats = []
        for a, b in PLATEAUS[n]:
            c_med = statistics.median(r[1] for r in d if a <= r[0] <= b)
            coef_med = statistics.median(r[2] for r in d if a <= r[0] <= b)
            factor = mpf(10) ** mpf(coef_med)
            plats.append({"tau_from": a, "tau_to": b, "c": c_med, "coefficient_term_log10": coef_med,
                          "factor_2_pow_half_c": nstr(factor, 12)})
            P(f"    {a:4d}–{b:<4d}   {c_med:18.12f}   {coef_med:18.13f}        {nstr(factor, 12)}")
        P()
        P("  ジャンプ（隣り合う区間の差）と、ジャンプ後の最初の歩での 3 乗の項")
        jumps = []
        for p0, p1 in zip(plats, plats[1:]):
            t1 = p1["tau_from"]
            dc = p1["c"] - p0["c"]
            dcoef = p1["coefficient_term_log10"] - p0["coefficient_term_log10"]
            cube = by_tau[t1][3]
            ratio = mpf(dcoef) / cube
            jumps.append({
                "between": [[p0["tau_from"], p0["tau_to"]], [p1["tau_from"], p1["tau_to"]]],
                "delta_c": dc,
                "delta_coefficient_term_log10": dcoef,
                "factor_in_R_per_step": nstr(mpf(10) ** mpf(dcoef), 12),
                "tau_first_step_after": t1,
                "cube_term_log10_at_that_step": sci(cube, 12),
                "log10_R_at_that_step": sci(by_tau[t1][4], 12),
                "delta_coefficient_over_cube_term": sci(ratio, 6),
                "log10_of_that_ratio": nstr(log10(ratio), 8),
            })
            P(f"    τ = {p0['tau_to']} → {t1}:")
            P(f"      Δc = {dc:.12f}")
            P(f"      係数の項の変化 (Δc/2)·log10 2 = {dcoef:.13f}   （R にかかる係数が 1 歩あたり {nstr(mpf(10) ** mpf(dcoef), 12)} 倍）")
            P(f"      τ = {t1} の 3 乗の項 3·log10 R(τ−1) = {sci(cube, 12)}")
            P(f"      τ = {t1} の log10 R = {sci(by_tau[t1][4], 12)}")
            P(f"      係数の項の変化 ÷ 3 乗の項 = {sci(ratio, 6)}   （log10 で {nstr(log10(ratio), 8)}）")
        P()
        P("  係数の項 ÷ 3 乗の項 の大きさ（毎歩。絶対値の log10）")
        P("    tau     |係数の項|         3 乗の項              log10(|係数の項| ÷ 3 乗の項)")
        marks = [1, 2, 3, 5, 10, 20, 33, 100, 360, 362, 1000, 1779, 1781, 3000, 5000]
        samples = []
        for t in marks:
            _, c, coef, cube, _ = by_tau[t]
            lr = log10(abs(mpf(coef)) / cube)
            samples.append({"tau": t, "coefficient_term_log10": coef, "cube_term_log10": sci(cube, 8),
                            "log10_abs_ratio": nstr(lr, 8)})
            P(f"    {t:4d}   {abs(coef):14.10f}    {sci(cube, 8):24s}  {nstr(lr, 8)}")
        P()
        res["runs"][f"N={n}"] = {"plateaus": plats, "jumps": jumps, "samples": samples}

    # ---- 図 ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.6), dpi=200)
    fig.patch.set_facecolor("white")
    for ax in (ax1, ax2):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color("#b5b5b5")
        ax.tick_params(colors=INK2, labelsize=10)
        ax.grid(True, color=GRID, lw=0.8, zorder=0)
        ax.set_axisbelow(True)
        ax.set_xlim(0, 5000)
        ax.set_xlabel("step τ", fontsize=11, color=INK)

    # 左：2 つの項の大きさ（縦は log10 を取った値を等間隔に置く＝対数軸）
    for n in (512, 64):
        d = data[n]
        ts = [r[0] for r in d]
        ax1.plot(ts, [float(log10(r[3])) for r in d], color=COL[n], lw=2.0, zorder=3,
                 label=f"N = {n}:  cube term  3·log10 R(τ−1)")
        ax1.plot(ts, [float(log10(abs(mpf(r[2])))) for r in d], color=COL[n], lw=1.2, ls=(0, (4, 2)), zorder=3,
                 label=f"N = {n}:  coefficient term  |(c/2)·log10 2|")
    ax1.set_ylim(-100, 2500)
    ax1.yaxis.set_major_formatter(FuncFormatter(
        lambda v, _: "1" if v == 0 else f"$10^{{{int(round(v)):,}}}$".replace(",", "{,}")))
    ax1.set_ylabel("size of each term of log10 R(τ)   (logarithmic axis)", fontsize=10.5, color=INK)
    ax1.legend(loc="upper left", frameon=False, fontsize=9.5)
    ax1.set_title("The two terms of  log10 R(τ)", loc="left", fontsize=12, color=INK)
    ax1.text(0.97, 0.30,
             "The coefficient term stays between\n"
             f"{min(abs(r[2]) for n in (64, 512) for r in data[n]):.2f} and "
             f"{max(abs(r[2]) for n in (64, 512) for r in data[n]):.2f}; "
             "on this axis it is\nthe dashed lines along the bottom.",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=9.5, color=INK2)

    # 右：係数の項だけ（そのままの軸）
    for n in (512, 64):
        d = data[n]
        ax2.plot([r[0] for r in d], [r[2] for r in d], color=COL[n], lw=2.0, zorder=3, label=f"N = {n}")
    ax2.set_ylabel("coefficient term  (c/2)·log10 2   (linear axis)", fontsize=10.5, color=INK)
    ax2.legend(loc="lower right", frameon=False, fontsize=9.5)
    ax2.set_title("The coefficient term alone: the jumps of c", loc="left", fontsize=12, color=INK)
    j512 = res["runs"]["N=512"]["jumps"][-1]
    ax2.text(0.97, 0.30,
             f"Last jump of N = 512 (τ = {j512['between'][0][1]} → {j512['tau_first_step_after']}):\n"
             f"the coefficient term changes by {j512['delta_coefficient_term_log10']:.4f},\n"
             f"while the cube term is {j512['cube_term_log10_at_that_step'].split('×')[0][:5]}×"
             f"{j512['cube_term_log10_at_that_step'].split('×')[1]}.",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=9.5, color=INK2)

    fig.suptitle("Why the jumps of c do not show in R:   log10 R(τ) = 3·log10 R(τ−1) + (c(τ)/2)·log10 2",
                 x=0.012, ha="left", fontsize=13.5, color=INK)
    fig.text(0.012, 0.012,
             "From the run records (log2 R = E + norm_log2, E exact integer).  R = sqrt(Σ x²),  R(τ) = 2^(c/2) · R(τ−1)³.",
             ha="left", va="bottom", fontsize=8.5, color=INK2)
    fig.tight_layout(rect=(0, 0.035, 1, 0.93))
    fig.savefig(OUT + ".svg", facecolor="white")
    fig.savefig(OUT + ".png", facecolor="white")
    plt.close(fig)

    P("出力")
    for ext in (".txt", ".json", "_per_step.tsv", ".svg", ".png"):
        P(f"  results/{os.path.basename(OUT)}{ext}")
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
