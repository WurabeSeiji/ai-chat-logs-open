#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N = 8：落ち着いた 8 個の状態（τ = 5000）に強い種を足した 20 本の読出し。2026-12-15

走行: unified_engine_v2/bigexp_v0_3_sparse_fullsave/run_n8_add_strong_seed_at_tau5000_strength_series_20261215.py
  背景 2（種 1・種 2 の τ = 5000 の状態）× 比 5（種 ÷ 最大のマス = 1/1000, 1/100, 1/10, 1, 10）× 符号 2。場所 (0,1,0)。
読むもの（走行はしない。乱数・正規化なし）。s = τ − 5000（種を足してからの歩数）:
  毎歩の c(τ) = L(τ) − 3 L(τ−1)（軌跡の記録から）：s = 1 の c、c の最小とその歩、c が一定の区間
  （隣の歩との差が 1e-9 未満が 20 歩以上）、s = 5000 の c。
  保存した歩で、最大から 8 ビット以内のマスの数。s = 5000 で残るマスの添字・符号・何ビット下か。
  添字は名札で、場所や距離と読む意図はない。
出力（results/）: readout_n8_add_strong_seed_at_tau5000_strength_series_20261215.txt / .json
  …_c_per_step.tsv  …_cells_per_saved_step.tsv  ….svg / .png（背景ごと、比ごとの c。上段 s = 0〜5000、下段 s = 0〜450）
使い方: python3 readout_n8_add_strong_seed_at_tau5000_strength_series_20261215.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214 as S
import readout_n8_add_seed_again_at_tau5000_all_combinations_20261215 as R

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(S.V03, "n8_add_strong_seed_at_tau5000_strength_series_20261215")
OUT = os.path.join(HERE, "results", "readout_n8_add_strong_seed_at_tau5000_strength_series_20261215")
TAU0 = 5000
BGS = ("seed1", "seed2")
RATIOS = ("1over1000", "1over100", "1over10", "1", "10")
LABEL = {"1over1000": "1/1000", "1over100": "1/100", "1over10": "1/10", "1": "1", "10": "10"}
SIGNS = ("plus", "minus")
# 比は順序のある量なので、1 色相の濃淡（薄い → 濃い）
SHADE = {"1over1000": "#a9cdf5", "1over100": "#74aeee", "1over10": "#3f8de3", "1": "#1c63b8", "10": "#0c3a73"}
LS = {"plus": "-", "minus": (0, (4, 2))}
MARKS = [0, 1, 2, 10, 20, 30, 33, 40, 60, 100, 200, 300, 350, 375, 400, 1000, 5000]
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def main():
    res = {"tau_start": TAU0, "runs": {}}
    P("N = 8：落ち着いた 8 個の状態（τ = 5000）に強い種 (0,1,0) を足して、さらに 5000 歩。s = τ − 5000。")
    P(f"c が一定の区間：隣の歩との差が {S.TOL:g} 未満が {S.MIN_LEN} 歩以上。")
    P()
    cs, cell_rows = {}, []
    names = [(f"bg_{bg}__ratio_{rn}__{sn}", bg, rn, sn) for bg in BGS for rn in RATIOS for sn in SIGNS]
    for bg in BGS:
        bgc = R.top_cells(os.path.join(R.BG_DIR[bg], "states", f"state_tau_{TAU0:06d}.tri2"))
        bgset = R.index_sets(bgc)
        P(f"==== 背景 {bg}（足す前：8 ビット以内 {len(bgc)} 個、i {list(bgset[0])} j {list(bgset[1])} k {list(bgset[2])}）====")
        P("  種÷最大のマス 符号    s=1 の c        c の最小（s）             s=5000 の c      c が一定の区間（s の範囲: c）")
        for name, b, rn, sn in names:
            if b != bg:
                continue
            d = os.path.join(RUNS, name)
            c = R.load_c(d)
            cs[name] = c
            smin = min(c, key=c.get)
            pl = S.plateaus(c)
            P(f"  {LABEL[rn]:>8s}    {sn:5s}  {c[1]:14.9f}  {c[smin]:14.9f} ({smin:4d})  {c[max(c)]:14.9f}   "
              + "  ".join(f"{a}–{bb}: {v:.9f}" for a, bb, v in pl))
            states = S.state_files([d])
            counts = {}
            for t in sorted(states):
                counts[t - TAU0] = sum(1 for dd, _, _ in S.bits_below_max(states[t], 8) if dd <= 8)
                cell_rows.append((name, t - TAU0, counts[t - TAU0]))
            first, last = R.top_cells(states[TAU0]), R.top_cells(states[max(states)])
            res["runs"][name] = {
                "background": bg, "seed_over_largest_cell": LABEL[rn], "sign": sn,
                "c_at_s1": c[1], "c_min": {"s": smin, "c": c[smin]}, "c_at_s5000": c[max(c)],
                "plateaus": [{"s_from": a, "s_to": bb, "c": v} for a, bb, v in pl],
                "cells_within_8_bits_by_s": counts,
                "after_adding_seed": {"cells_within_8_bits": len(first)},
                "final": {"cells_within_8_bits": len(last), "index_sets": [list(x) for x in R.index_sets(last)],
                          "same_index_sets_as_background": R.index_sets(last) == bgset,
                          "cells": [{"ijk": list(k), "sign": sg, "bits_below_largest": dd} for dd, sg, k in last[:16]]}}
        P()
        P("  最大から 8 ビット以内のマスの数（s = " + ", ".join(map(str, MARKS)) + "）と、s = 5000 で残る添字の集合")
        for name, b, rn, sn in names:
            if b != bg:
                continue
            r = res["runs"][name]
            fs = r["final"]["index_sets"]
            same = "背景と同じ" if r["final"]["same_index_sets_as_background"] else "背景と違う"
            P(f"  {LABEL[rn]:>8s} {sn:5s}  " + " ".join(f"{r['cells_within_8_bits_by_s'][m]:3d}" for m in MARKS)
              + f"   i {fs[0]} j {fs[1]} k {fs[2]}  （{same}）")
        P()
        P("  s = 5000 で残るマス（最大から 8 ビット以内。添字 / 符号 / 何ビット下か）")
        for name, b, rn, sn in names:
            if b != bg:
                continue
            cells = res["runs"][name]["final"]["cells"]
            P(f"  {LABEL[rn]:>8s} {sn:5s}  " + "  ".join(
                f"{tuple(x['ijk'])}{'+' if x['sign'] > 0 else '-'}{x['bits_below_largest']:.3f}" for x in cells))
        P()

    with open(OUT + "_c_per_step.tsv", "w", encoding="utf-8") as f:
        f.write("s\t" + "\t".join(n for n, *_ in names) + "\n")
        for s in range(1, 5001):
            f.write(f"{s}\t" + "\t".join(f"{cs[n][s]:.12f}" for n, *_ in names) + "\n")
    with open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8") as f:
        f.write("run\ts\tcells_within_8_bits\n")
        f.writelines(f"{n}\t{s}\t{v}\n" for n, s, v in cell_rows)

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5), dpi=200)
    fig.patch.set_facecolor("white")
    for k, bg in enumerate(BGS):
        for r, xmax in enumerate((5000, 450)):
            ax = axes[r][k]
            for name, b, rn, sn in names:
                if b != bg:
                    continue
                ss = [s for s in sorted(cs[name]) if s <= xmax]
                ax.plot(ss, [cs[name][s] for s in ss], color=SHADE[rn], ls=LS[sn], lw=1.6, zorder=3)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"):
                ax.spines[sp].set_color("#b5b5b5")
            ax.tick_params(colors=S.INK2, labelsize=9.5)
            ax.grid(True, color=S.GRID, lw=0.8, zorder=0)
            ax.set_axisbelow(True)
            ax.set_xlim(0, xmax)
            ax.set_title(f"background: {bg} state at τ = 5000 (8 cells)   (s = 0–{xmax})", loc="left", fontsize=10.5, color=S.INK)
            if r == 1:
                ax.set_xlabel("steps after adding the seed,  s = τ − 5000", fontsize=10, color=S.INK)
            if k == 0:
                ax.set_ylabel("c(τ)", fontsize=10.5, color=S.INK)
    hs = [Line2D([0], [0], color=SHADE[rn], lw=2.2) for rn in RATIOS] + \
         [Line2D([0], [0], color=S.INK2, lw=1.6, ls=LS["plus"]), Line2D([0], [0], color=S.INK2, lw=1.6, ls=LS["minus"])]
    fig.legend(hs, [f"seed / largest cell = {LABEL[rn]}" for rn in RATIOS] + ["sign +", "sign −"],
               loc="upper left", bbox_to_anchor=(0.008, 0.955), ncol=7, frameon=False, fontsize=9, labelcolor=S.INK)
    fig.suptitle("N = 8:  a strong seed added at (0,1,0) to the settled 8-cell state at τ = 5000  —  per-step increment c",
                 x=0.012, ha="left", fontsize=13, color=S.INK)
    fig.text(0.012, 0.008, "c(τ) = L(τ) − 3 L(τ−1), L = log₂ Σx².  512-bit engine, no normalization.  Each panel has its own vertical scale.",
             ha="left", va="bottom", fontsize=8.3, color=S.INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 0.925))
    fig.savefig(OUT + ".svg", facecolor="white")
    fig.savefig(OUT + ".png", facecolor="white")
    plt.close(fig)
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
