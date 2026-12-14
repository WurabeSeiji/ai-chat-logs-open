#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
c と R の図を、種の入れ方をそろえた 7 本すべてについて同じ様式で描く（比較用）。2026-12-14

元の図（N = 64 種 1 と N = 512 種 2 の 2 本だけ）:
  plot_sum_of_squares_step_increment_c_vs_tau_N64_N512_20261214.py          c を τ に対して
  plot_sum_of_squares_step_increment_c_jumps_zoom_N64_N512_20261214.py      ジャンプを 1 歩ごとに拡大
  plot_R_from_sum_of_squares_vs_tau_linear_and_log_N64_N512_20261214.py     R（そのまま・対数軸・log10 R を対数軸）
  readout_R_cube_term_vs_coefficient_term_at_jumps_N64_N512_20261214.py     3 乗の項と係数の項
ここでは同じ量を、7 本
  N = 8  : 種なし / 種 1 / 種 2        N = 64 : 種なし / 種 1 / 種 2        N = 512: 種 2
について描く。パネルは N ごと（左から N = 8, 64, 512）、種は色と線種（種 2 青の実線、種 1 橙の実線、種なし 灰の破線）。
  種なし = 表だけ。種 1 = (0,1,0) の 1 か所に 1/10000。種 2 = 8×8×8 の区画ごとに (0,1,0) へ 1/640000。
走行の一覧（フォルダ）は readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214.py の RUNS を使う。

量（軌跡の記録だけを使う。走行はしない。乱数・正規化なし）:
  c(τ) = L(τ) − 3 L(τ−1)、L = log2 Σx²。 c = 2 (k_tri(τ) + norm_log2(τ) − 3 norm_log2(τ−1))。倍精度の記録なので 12〜13 桁。
  Σx² = R² と読んだ R。log2 R(τ) = E(τ) + norm_log2(τ)、E ← 3E + k_tri（E(0) = 0）を Python の整数で厳密に積む。
  log10 R(τ) = 3·log10 R(τ−1) + (c(τ)/2)·log10 2      （3 乗の項 ＋ 係数の項）
  大きい数は mpmath（精度 400 ビット）で先頭 20 桁と 10 の指数を出す。元の R の図は 12000 ビットで計算したが、
  図と 20 桁の表には 400 ビットで足りる（τ が大きい歩では log10 R の 20 桁に norm_log2 は届かない。E が決める）。
  「係数の項 ÷ 3 乗の項」は 2 つの大きさを比べるための読出し側の割り算（状態には入れない）。
  c が一定の区間は上記の読出しと同じ規則（隣の歩との差が 1e-9 未満が 20 歩以上）で自動で拾う。手打ちしない。

元の図と変えた点:
  ・ジャンプの拡大図の 3 つ目の窓を τ = 1740–1790 から 1725–1790 に広げた（N = 64 種なしが τ = 1733 から動くため）。
  ・ジャンプの拡大図は 1 パネルに種を重ねるので、窓の端の値は図に書かず txt に出す。
  ・R の図は N ごとにパネルを分け、縦軸もパネルごと（N で R の桁が違うため）。

出力（results/、名前の頭は plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214）:
  …_c_vs_tau.svg / .png                 c を τ に対して（τ = 0〜5000、縦軸は 3 パネル共通）
  …_c_jumps_zoom.svg / .png             ジャンプの拡大（1 点 = 1 歩）
  …_R_linear_axis.svg / .png            R そのまま（倍精度で表せる歩まで）
  …_R_log_axis.svg / .png               R の対数軸（τ = 0〜12）
  …_R_double_log_axis.svg / .png        log10 R を対数軸（τ = 0〜5000）
  …_cube_term_vs_coefficient_term.svg / .png   3 乗の項と係数の項
  …_per_step.tsv                        7 本の毎歩の c、係数の項、3 乗の項、log10 R、log10(log10 R)
  …_c_jumps_zoom_values.tsv             拡大図の窓の毎歩の c
  ….txt / .json                         平らな区間、ジャンプ、R の値、実行記録
使い方: python3 plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator
from mpmath import mp, mpf, log10, floor, nstr

import readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214 as S

mp.prec = 400

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(RES, "plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214")

NS = (8, 64, 512)
SEEDS = ("seed 2", "seed 1", "no seed")          # 描く順（凡例の順）
STYLE = S.STYLE
INK, INK2, GRID = S.INK, S.INK2, S.GRID
WINDOWS = [(15, 60), (345, 372), (1725, 1790)]
FLOAT_MAX_LOG10 = 308.25                # 倍精度で表せる上限 1.797…×10^308 の log10
TAU_LOG_MAX = 12                        # 対数軸の図で描く最後の歩
LOG10_2 = log10(mpf(2))
LOG10_2_F = float(LOG10_2)
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def load(dirs):
    """τ -> (k_tri, norm_log2)。同じ τ が 2 つの段にあるときは先の段の行を使う。"""
    rows = {}
    for d in dirs:
        with open(os.path.join(d, "trajectory.tsv"), encoding="utf-8") as f:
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


def series(dirs):
    """log10 R の列 L[τ]（mpf、τ ≥ 0）と、毎歩の (τ, c, 係数の項, 3 乗の項(mpf))（τ ≥ 1）。"""
    rows = load(dirs)
    L = [mpf(rows[0][1]) * LOG10_2]
    steps, E_prev = [], 0
    for t in range(1, len(rows)):
        k, norm = rows[t]
        norm_prev = rows[t - 1][1]
        half_c = k + norm - 3 * norm_prev            # = c/2
        cube = 3 * (mpf(E_prev) + mpf(norm_prev)) * LOG10_2
        E = 3 * E_prev + k
        L.append((mpf(E) + mpf(norm)) * LOG10_2)
        steps.append((t, 2 * half_c, half_c * LOG10_2_F, cube))
        E_prev = E
    return L, steps


def sci(l10, digits=4):
    """log10 の値（mpf）から「m×10^e」の文字列。"""
    e = int(floor(l10))
    return f"{nstr(mpf(10) ** (l10 - e), digits)}×10^{e}"


def sci_of(x, digits=6):
    """正の mpf を「m×10^e」の文字列に。"""
    return sci(log10(x), digits)


def pow10_label(v, _):
    return "1" if v == 0 else f"$10^{{{int(round(v)):,}}}$".replace(",", "{,}")


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#b5b5b5")
    ax.tick_params(colors=INK2, labelsize=9.5)
    ax.grid(True, color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)


def seed_legend(fig, y=0.945):
    hs = [Line2D([0], [0], **STYLE[s]) for s in SEEDS]
    labels = ["seed 2  (1/640000 at (0,1,0) of every 8×8×8 block)", "seed 1  (1/10000 at one cell (0,1,0))",
              "no seed  (table only)"]
    fig.legend(hs, labels, loc="upper left", bbox_to_anchor=(0.008, y), ncol=3, frameon=False,
               fontsize=9.5, labelcolor=INK, handlelength=2.6, columnspacing=2.2)


def save(fig, key):
    fig.savefig(f"{OUT}_{key}.svg", facecolor="white")
    fig.savefig(f"{OUT}_{key}.png", facecolor="white")
    plt.close(fig)
    P(f"  -> results/{os.path.basename(OUT)}_{key}.svg / .png")


def runs_of(n):
    """N = n の走行を描く順（種 2、種 1、種なし）で。"""
    by = {seed: name for name, nn, seed, _ in S.RUNS if nn == n}
    return [(by[s], s) for s in SEEDS if s in by]


def main():
    Ls, steps, cs, plats = {}, {}, {}, {}
    for name, n, seed, dirs in S.RUNS:
        Ls[name], steps[name] = series(dirs)
        cs[name] = {t: c for t, c, _, _ in steps[name]}
        plats[name] = S.plateaus(cs[name])
    tmax = len(Ls["n512_seed2"]) - 1
    res = {"log10_2": nstr(LOG10_2, 20), "mp_prec_bits": mp.prec, "windows": WINDOWS, "runs": {}}

    # ---- 毎歩の表 ----
    with open(OUT + "_per_step.tsv", "w", encoding="utf-8") as f:
        f.write("run\tN\tseed\ttau\tc\tcoefficient_term_log10\tcube_term_log10\tlog10_R\tlog10_log10_R\n")
        for name, n, seed, _ in S.RUNS:
            f.write(f"{name}\t{n}\t{seed}\t0\t\t\t\t{nstr(Ls[name][0], 20)}\t{nstr(log10(Ls[name][0]), 17)}\n")
            for t, c, coef, cube in steps[name]:
                f.write(f"{name}\t{n}\t{seed}\t{t}\t{c:.12f}\t{coef:.13f}\t{nstr(cube, 20)}"
                        f"\t{nstr(Ls[name][t], 20)}\t{nstr(log10(Ls[name][t]), 17)}\n")

    # ---- 記録：平らな区間とジャンプ ----
    P("log10 R(τ) = 3·log10 R(τ−1) + (c(τ)/2)·log10 2    （3 乗の項 ＋ 係数の項）")
    P(f"log10 2 = {nstr(LOG10_2, 20)}    mpmath の精度 {mp.prec} ビット")
    P(f"c が一定の区間：隣の歩との c の差が {S.TOL:g} 未満が {S.MIN_LEN} 歩以上続くところ（区間内の中央値）")
    P()
    for name, n, seed, _ in S.RUNS:
        by_tau = {r[0]: r for r in steps[name]}
        P(f"== {name}（N = {n}, {seed}）==")
        P("    τ の範囲        c                 係数の項 (c/2)·log10 2    1 歩あたり R にかかる係数 2^(c/2)")
        pl = []
        for a, b, cv in plats[name]:
            coef = cv / 2 * LOG10_2_F
            pl.append({"tau_from": a, "tau_to": b, "c": cv, "coefficient_term_log10": coef,
                       "factor_2_pow_half_c": nstr(mpf(10) ** mpf(coef), 12)})
            P(f"    {a:4d}–{b:<4d}   {cv:18.12f}   {coef:18.13f}        {nstr(mpf(10) ** mpf(coef), 12)}")
        jumps = []
        for p0, p1 in zip(pl, pl[1:]):
            t1 = p1["tau_from"]
            dc = p1["c"] - p0["c"]
            dcoef = p1["coefficient_term_log10"] - p0["coefficient_term_log10"]
            cube = by_tau[t1][3]
            ratio = abs(mpf(dcoef)) / cube
            jumps.append({"between": [[p0["tau_from"], p0["tau_to"]], [p1["tau_from"], p1["tau_to"]]],
                          "delta_c": dc, "delta_coefficient_term_log10": dcoef,
                          "factor_in_R_per_step": nstr(mpf(10) ** mpf(dcoef), 12),
                          "tau_first_step_after": t1, "cube_term_log10_at_that_step": sci_of(cube, 12),
                          "abs_delta_coefficient_over_cube_term": sci_of(ratio, 6)})
            P(f"    τ = {p0['tau_to']} → {t1}:  Δc = {dc:.12f}、係数の項の変化 {dcoef:.13f}"
              f"（R に 1 歩あたり {nstr(mpf(10) ** mpf(dcoef), 12)} 倍）")
            P(f"        τ = {t1} の 3 乗の項 = {sci_of(cube, 12)}、|係数の項の変化| ÷ 3 乗の項 = {sci_of(ratio, 6)}")
        absco = [abs(r[2]) for r in steps[name]]
        cmin = min(steps[name], key=lambda r: r[1])
        P(f"    |係数の項| の範囲（全歩）: {min(absco):.6f} 〜 {max(absco):.6f}    c の最小: τ = {cmin[0]} で {cmin[1]:.9f}")
        last = max(t for t, v in enumerate(Ls[name]) if v < FLOAT_MAX_LOG10)
        P(f"    倍精度で表せる最後の歩 τ = {last}（R = {sci(Ls[name][last])}）、τ = {TAU_LOG_MAX} で R = {sci(Ls[name][TAU_LOG_MAX])}")
        P(f"    τ = {tmax} で log10 R = {sci(log10(Ls[name][tmax]))}、log10(log10 R) = {nstr(log10(Ls[name][tmax]), 15)}")
        P()
        res["runs"][name] = {
            "N": n, "seed": seed, "plateaus": pl, "jumps": jumps,
            "abs_coefficient_term_min": min(absco), "abs_coefficient_term_max": max(absco),
            "c_min": {"tau": cmin[0], "c": cmin[1]},
            "last_step_in_double_precision": last, "R_at_that_step": sci(Ls[name][last]),
            "R_at_tau_%d" % TAU_LOG_MAX: sci(Ls[name][TAU_LOG_MAX]),
            "log10_R_at_tau_max": sci(log10(Ls[name][tmax]), 12),
            "log10_log10_R_at_tau_max": nstr(log10(Ls[name][tmax]), 15),
        }
    P("初めの歩の R")
    P("  tau  " + "".join(f"{name:22s}" for name, *_ in S.RUNS))
    for t in range(TAU_LOG_MAX + 1):
        P(f"  {t:3d}  " + "".join(f"{sci(Ls[name][t]):22s}" for name, *_ in S.RUNS))
    P()
    P(f"τ = {tmax} での log10(log10 R) の差（同じ N の中で、種 2 を基準に）と N のあいだの差")
    for n in NS:
        rs = runs_of(n)
        for name, seed in rs[1:]:
            d = log10(Ls[name][tmax]) - log10(Ls[rs[0][0]][tmax])
            P(f"  N = {n}: {seed} − {rs[0][1]} = {nstr(d, 8)}")
    for na, nb in (("n8_seed2", "n64_seed2"), ("n64_seed2", "n512_seed2")):
        P(f"  {nb} − {na} = {nstr(log10(Ls[nb][tmax]) - log10(Ls[na][tmax]), 12)}")
    slope = log10(Ls["n512_seed2"][tmax]) - log10(Ls["n512_seed2"][tmax - 1])
    P(f"  最後の 1 歩での log10(log10 R) の増分（n512_seed2）= {nstr(slope, 15)}（log10 3 = {nstr(log10(mpf(3)), 15)}）")
    P()
    P("図")

    # ---- 図 1：c を τ に対して ----
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 6.0), dpi=200, sharey=True)
    fig.patch.set_facecolor("white")
    for ax, n in zip(axes, NS):
        note = []
        for name, seed in runs_of(n):
            ts = sorted(cs[name])
            ax.plot(ts, [cs[name][t] for t in ts], zorder=3, solid_joinstyle="round", **STYLE[seed])
            for a, b, cv in plats[name]:
                note.append(f"{seed + ':':10s} c = {cv:.6f}   (τ = {a}–{b})")
        style(ax)
        ax.set_xlim(0, tmax)
        ax.set_ylim(-25, 0.8)
        ax.set_xlabel("step  τ", fontsize=10.5, color=INK)
        ax.set_title(f"N = {n}", fontsize=11.5, color=INK, loc="left")
        ax.text(0.34, 0.025, "\n".join(note), transform=ax.transAxes, ha="left", va="bottom",
                fontsize=8.2, color=INK, family="monospace", linespacing=1.35)
    axes[0].set_ylabel("per-step increment  c(τ) = L(τ) − 3 L(τ−1)", fontsize=10.5, color=INK)
    fig.suptitle("Per-step increment c of log₂ Σx²:   Σx²(τ) = 2^c · (Σx²(τ−1))³     —  all seed placements",
                 fontsize=13, color=INK, x=0.012, ha="left")
    seed_legend(fig, 0.935)
    fig.text(0.012, 0.012,
             "L = log₂ Σx² over all cells.  512-bit engine; τ = 1 … 5000, every step.  Same vertical axis in the three panels.  "
             "Listed values: median of c on each stretch where c is constant (steps differ by < 1e-9 for ≥ 20 steps).",
             fontsize=8.3, color=INK2, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.03, 1, 0.90))
    save(fig, "c_vs_tau")

    # ---- 図 2：ジャンプの拡大（1 点 = 1 歩）----
    fig, axes = plt.subplots(3, 3, figsize=(15.0, 11.0), dpi=200)
    fig.patch.set_facecolor("white")
    zoom_rows = []
    for r, n in enumerate(NS):
        for k, (a, b) in enumerate(WINDOWS):
            ax = axes[r][k]
            taus = list(range(a, b + 1))
            allv = []
            for name, seed in reversed(runs_of(n)):          # 種なしを下に、種 2 を上に
                v = [cs[name][t] for t in taus]
                allv += v
                st = STYLE[seed]
                ax.plot(taus, v, color=st["color"], lw=1.2, ls=st["ls"], zorder=2)
                ax.plot(taus, v, ls="none", marker="o", ms=4.0, mfc=st["color"], mec="white", mew=0.6, zorder=3)
                zoom_rows += [(name, n, seed, t, c) for t, c in zip(taus, v)]
            lo, hi = min(allv), max(allv)
            pad = max((hi - lo) * 0.08, 0.02)
            ax.set_ylim(lo - pad, hi + pad)
            ax.set_xlim(a - 0.8, b + 0.8)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=7))
            ax.ticklabel_format(axis="y", useOffset=False)
            style(ax)
            ax.set_title(f"N = {n},  τ = {a}–{b}", fontsize=10.5, color=INK, loc="left")
            if k == 0:
                ax.set_ylabel("c(τ)", fontsize=10.5, color=INK)
            if r == 2:
                ax.set_xlabel("step  τ   (one dot = one step)", fontsize=10, color=INK)
    fig.suptitle("Per-step increment c(τ) = L(τ) − 3 L(τ−1),  L = log₂ Σx²:  the jumps, one step per dot  —  all seed placements",
                 fontsize=12.5, color=INK, x=0.012, ha="left")
    seed_legend(fig, 0.965)
    fig.text(0.012, 0.008,
             "Each panel has its own vertical scale.  Rows: N = 8, 64, 512.  Columns: the same three windows of τ for every run "
             "(third window widened to 1725–1790).  Values of every dot are in the _c_jumps_zoom_values.tsv file.",
             fontsize=8.3, color=INK2, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.02, 1, 0.935))
    save(fig, "c_jumps_zoom")
    with open(OUT + "_c_jumps_zoom_values.tsv", "w", encoding="utf-8") as f:
        f.write("run\tN\tseed\ttau\tc\n")
        f.writelines(f"{name}\t{n}\t{seed}\t{t}\t{c:.12f}\n" for name, n, seed, t, c in zoom_rows)
    P(f"  -> results/{os.path.basename(OUT)}_c_jumps_zoom_values.tsv")

    # ---- 図 3：R そのまま ----
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 6.0), dpi=200)
    fig.patch.set_facecolor("white")
    for ax, n in zip(axes, NS):
        note, tl = [], 0
        for name, seed in runs_of(n):
            ts = [t for t in range(40) if Ls[name][t] < FLOAT_MAX_LOG10]
            ts = ts[:ts[-1] + 1]
            tl = max(tl, ts[-1])
            st = STYLE[seed]
            ax.plot(ts, [float(mpf(10) ** Ls[name][t]) for t in ts], marker="o", ms=5.5, mec="white", mew=1.0,
                    zorder=3, clip_on=False, **st)
            note.append(f"{seed + ':':10s} R = {sci(Ls[name][ts[-1]], 7)}  at τ = {ts[-1]}")
        style(ax)
        ax.set_xlim(-0.2, tl + 0.2)
        ax.set_ylim(bottom=0)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel("step τ", fontsize=10.5, color=INK)
        ax.set_title(f"N = {n}", fontsize=11.5, color=INK, loc="left")
        ax.text(0.03, 0.95, "\n".join(note) + f"\n\nτ = {tl + 1} is beyond the largest\ndouble-precision number (1.8×10^308).",
                transform=ax.transAxes, ha="left", va="top", fontsize=8.6, color=INK, family="monospace", linespacing=1.35)
    axes[0].set_ylabel("R  (linear axis)", fontsize=10.5, color=INK)
    fig.suptitle("R read from  Σ xₙ² = R²,  linear axis  —  all seed placements", x=0.012, ha="left", fontsize=13.5, color=INK)
    seed_legend(fig, 0.935)
    fig.text(0.012, 0.012,
             "R = sqrt(Σ x²) from the run records (log2 R = E + norm_log2, E exact integer).  R(τ+1) = 2^(c/2) · R(τ)³ at every step.  "
             "Each panel has its own vertical scale.  Where lines of different seeds coincide, the listed values show the difference.",
             ha="left", va="bottom", fontsize=8.3, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 0.90))
    save(fig, "R_linear_axis")

    # ---- 図 4：R の対数軸 ----
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 6.0), dpi=200)
    fig.patch.set_facecolor("white")
    ts = list(range(TAU_LOG_MAX + 1))
    for ax, n in zip(axes, NS):
        note = []
        for name, seed in runs_of(n):
            ax.plot(ts, [float(Ls[name][t]) for t in ts], marker="o", ms=5.5, mec="white", mew=1.0,
                    zorder=3, clip_on=False, **STYLE[seed])
            note.append(f"{seed + ':':10s} R = {sci(Ls[name][TAU_LOG_MAX], 7)}  at τ = {TAU_LOG_MAX}")
        style(ax)
        ax.set_xlim(-0.2, TAU_LOG_MAX + 0.2)
        ax.set_ylim(bottom=0)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.yaxis.set_major_formatter(FuncFormatter(pow10_label))
        ax.set_xlabel("step τ", fontsize=10.5, color=INK)
        ax.set_title(f"N = {n}", fontsize=11.5, color=INK, loc="left")
        ax.text(0.03, 0.95, "\n".join(note), transform=ax.transAxes, ha="left", va="top", fontsize=8.6, color=INK,
                family="monospace", linespacing=1.35)
    axes[0].set_ylabel("R  (logarithmic axis)", fontsize=10.5, color=INK)
    fig.suptitle("R read from  Σ xₙ² = R²,  logarithmic axis  —  all seed placements", x=0.012, ha="left", fontsize=13.5, color=INK)
    seed_legend(fig, 0.935)
    fig.text(0.012, 0.012,
             f"On a logarithmic axis the height is log R, which itself grows about threefold per step, so only τ = 0–{TAU_LOG_MAX} is drawn.  "
             "Each panel has its own vertical scale.",
             ha="left", va="bottom", fontsize=8.3, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 0.90))
    save(fig, "R_log_axis")

    # ---- 図 5：log10 R を対数軸に（全体）----
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 6.0), dpi=200, sharey=True)
    fig.patch.set_facecolor("white")
    ts = list(range(tmax + 1))
    for ax, n in zip(axes, NS):
        note = []
        for name, seed in runs_of(n):
            ax.plot(ts, [float(log10(Ls[name][t])) for t in ts], zorder=3, **STYLE[seed])
            note.append(f"{seed + ':':10s} log10 R = {sci(log10(Ls[name][tmax]), 10)}")
        style(ax)
        ax.set_xlim(0, tmax)
        ax.set_ylim(0, None)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"$10^{{{int(round(v)):,}}}$".replace(",", "{,}")))
        ax.set_xlabel("step τ", fontsize=10.5, color=INK)
        ax.set_title(f"N = {n}", fontsize=11.5, color=INK, loc="left")
        ax.text(0.03, 0.95, f"at τ = {tmax}:\n" + "\n".join(note), transform=ax.transAxes, ha="left", va="top",
                fontsize=8.6, color=INK, family="monospace", linespacing=1.35)
    axes[0].set_ylabel("log10 R  (logarithmic axis)", fontsize=10.5, color=INK)
    fig.suptitle("R read from  Σ xₙ² = R²,  whole run:  log10 R on a logarithmic axis  —  all seed placements",
                 x=0.012, ha="left", fontsize=13.5, color=INK)
    seed_legend(fig, 0.935)
    fig.text(0.012, 0.012,
             f"Tick label 10^k on this axis means R = 10^(10^k).  Slope: {nstr(slope, 6)} per step (log10 3 = {nstr(log10(mpf(3)), 6)}).  "
             "Lines of different seeds lie on top of each other on this axis; the listed values show the difference.",
             ha="left", va="bottom", fontsize=8.3, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 0.90))
    save(fig, "R_double_log_axis")

    # ---- 図 6：3 乗の項と係数の項 ----
    fig, axes = plt.subplots(2, 3, figsize=(16.0, 10.0), dpi=200)
    fig.patch.set_facecolor("white")
    nan = float("nan")
    for k, n in enumerate(NS):
        ax1, ax2 = axes[0][k], axes[1][k]
        lo_hi = []
        for name, seed in runs_of(n):
            d = steps[name]
            tt = [r[0] for r in d]
            st = STYLE[seed]
            ax1.plot(tt, [float(log10(r[3])) for r in d], color=st["color"], lw=2.0, ls=st["ls"], zorder=3)
            # 係数の項が 0 の歩（c = 0）は対数軸に置けないので描かない
            ax1.plot(tt, [float(log10(abs(mpf(r[2])))) if r[2] != 0 else nan for r in d],
                     color=st["color"], lw=1.0, ls=(0, (1, 1.5)), zorder=3)
            ax2.plot(tt, [r[2] for r in d], zorder=3, **st)
            lo_hi += [abs(r[2]) for r in d]
        for ax in (ax1, ax2):
            style(ax)
            ax.set_xlim(0, tmax)
        ax1.set_ylim(-100, 2500)
        ax1.yaxis.set_major_formatter(FuncFormatter(pow10_label))
        ax1.set_title(f"N = {n}:  the two terms of  log10 R(τ)", loc="left", fontsize=11, color=INK)
        ax1.text(0.97, 0.22,
                 "rising lines:  cube term  3·log10 R(τ−1)\n"
                 "dotted lines along the bottom:  |coefficient term|\n"
                 f"|coefficient term| stays between {min(lo_hi):.2f} and {max(lo_hi):.2f}",
                 transform=ax1.transAxes, ha="right", va="bottom", fontsize=8.8, color=INK2)
        ax2.set_title(f"N = {n}:  the coefficient term alone  (the jumps of c)", loc="left", fontsize=11, color=INK)
        ax2.set_xlabel("step τ", fontsize=10.5, color=INK)
    axes[0][0].set_ylabel("size of each term of log10 R(τ)   (logarithmic axis)", fontsize=10, color=INK)
    axes[1][0].set_ylabel("coefficient term  (c/2)·log10 2   (linear axis)", fontsize=10, color=INK)
    fig.suptitle("Why the jumps of c do not show in R:   log10 R(τ) = 3·log10 R(τ−1) + (c(τ)/2)·log10 2   —  all seed placements",
                 x=0.012, ha="left", fontsize=13, color=INK)
    seed_legend(fig, 0.962)
    fig.text(0.012, 0.008,
             "From the run records (log2 R = E + norm_log2, E exact integer).  R = sqrt(Σ x²),  R(τ) = 2^(c/2) · R(τ−1)³.  "
             "Steps where the coefficient term is exactly 0 cannot be placed on the logarithmic axis and are left out of the top row.  "
             "Lower panels: own vertical scale each.",
             ha="left", va="bottom", fontsize=8.3, color=INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 0.93))
    save(fig, "cube_term_vs_coefficient_term")

    P(f"  -> results/{os.path.basename(OUT)}_per_step.tsv / .txt / .json")
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
