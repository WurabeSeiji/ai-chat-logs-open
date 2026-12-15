#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N = 8：種 3（8×8×8 の全マスに薄い種）の 18 本の読出し。2026-12-15

走行: unified_engine_v2/bigexp_v0_3_sparse_fullsave/run_n8_seed3_thin_seed_on_every_cell_20261215.py
  A. τ = 0 の表に入れる 6 本（形 all512 / empty448 × ε 1/10000, 1/640000, 1/40960000）
  B. τ = 5000 の状態に入れる 12 本（背景 種なし・種 1・種 2 × 比 1/640000, 1/10000, 1/100, 1。形 all512）
読むもの（走行はしない。乱数・正規化なし）。s = 種を入れてからの歩数:
  毎歩の c(τ) = L(τ) − 3 L(τ−1)（軌跡の記録から）：s = 1 の c、c の最小とその歩、s = 5000 の c、c が一定の区間
  （隣の歩との差が 1e-9 未満が 20 歩以上）。保存した歩で、非零のマスの数と、最大から 8 ビット以内のマスの数。
  s = 5000 で残るマス（最大から 8 ビット以内）の添字・符号・何ビット下か。添字は名札で、場所や距離と読む意図はない。
出力（results/）: readout_n8_seed3_thin_seed_on_every_cell_20261215.txt / .json / _c_per_step.tsv
  / _cells_per_saved_step.tsv / .svg / .png（c を s に対して。A と、B の背景ごと。上段 s = 0〜5000、下段 s = 0〜450）
使い方: python3 readout_n8_seed3_thin_seed_on_every_cell_20261215.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214 as S
import readout_n8_add_seed_again_at_tau5000_all_combinations_20261215 as R

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(S.V03, "n8_seed3_thin_seed_on_every_cell_20261215")
OUT = os.path.join(HERE, "results", "readout_n8_seed3_thin_seed_on_every_cell_20261215")
MARKS = [0, 1, 2, 10, 20, 30, 33, 40, 60, 100, 200, 300, 350, 375, 400, 1000, 5000]
GROUPS = [
    ("A: seed 3 put into the table at τ = 0",
     [(f"tau0__{f}__eps_{e}", f"{f}, ε = {e.replace('over', '/')}") for f in ("all512", "empty448")
      for e in ("1over10000", "1over640000", "1over40960000")]),
] + [
    (f"B: seed 3 (all 512 cells) added to the {bg} state at τ = 5000",
     [(f"tau5000_bg_{bg}__all512__ratio_{r}", f"seed / largest cell = {r.replace('over', '/')}")
      for r in ("1over640000", "1over10000", "1over100", "1")])
    for bg in ("noseed", "seed1", "seed2")
]
SHADES = ["#74aeee", "#1c63b8", "#0c3a73", "#f7a97c", "#f47230", "#a8420f"]   # A: 青 3 段 = all512、橙 3 段 = empty448
SHADES_B = ["#a9cdf5", "#5b9de8", "#1c63b8", "#0c3a73"]
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def main():
    res = {"runs": {}}
    cs, cell_rows = {}, []
    P("N = 8：種 3（8×8×8 の全マスに薄い種）。s = 種を入れてからの歩数。")
    P(f"a = {S.A:.12f}。c が一定の区間：隣の歩との差が {S.TOL:g} 未満が {S.MIN_LEN} 歩以上。")
    P()
    for title, runs in GROUPS:
        P(f"==== {title} ====")
        P("  走行                                         s=1 の c        c の最小（s）             s=5000 の c      c が一定の区間（s の範囲: c）")
        for name, label in runs:
            d = os.path.join(RUNS, name)
            c = R.load_c(d)
            cs[name] = c
            smin = min(c, key=c.get)
            pl = S.plateaus(c)
            P(f"  {label:42s} {c[1]:14.9f}  {c[smin]:14.9f} ({smin:4d})  {c[max(c)]:14.9f}   "
              + "  ".join(f"{a}–{b}: {v:.9f}" for a, b, v in pl))
            states = S.state_files([d])
            t0 = min(states)
            counts, nonzero = {}, {}
            for t in sorted(states):
                bb = S.bits_below_max(states[t], 8)
                counts[t - t0] = sum(1 for dd, _, _ in bb if dd <= 8)
                nonzero[t - t0] = len(bb)
                cell_rows.append((name, t - t0, len(bb), counts[t - t0]))
            last = R.top_cells(states[max(states)])
            res["runs"][name] = {
                "group": title, "label": label, "c_at_s1": c[1], "c_min": {"s": smin, "c": c[smin]},
                "c_at_s5000": c[max(c)], "plateaus": [{"s_from": a, "s_to": b, "c": v} for a, b, v in pl],
                "cells_nonzero_by_s": nonzero, "cells_within_8_bits_by_s": counts,
                "final": {"cells_within_8_bits": len(last), "index_sets": [list(x) for x in R.index_sets(last)],
                          "cells": [{"ijk": list(k), "sign": sg, "bits_below_largest": dd} for dd, sg, k in last[:64]]}}
        P()
        P("  最大から 8 ビット以内のマスの数（s = " + ", ".join(map(str, MARKS)) + "）")
        for name, label in runs:
            r = res["runs"][name]
            P(f"  {label:42s} " + " ".join(f"{r['cells_within_8_bits_by_s'][m]:3d}" for m in MARKS))
        P()
        P("  s = 5000 で残るマス（最大から 8 ビット以内。16 個まで表示。添字 / 符号 / 何ビット下か）")
        for name, label in runs:
            f = res["runs"][name]["final"]
            P(f"  {label:42s} {f['cells_within_8_bits']} 個  i {f['index_sets'][0]} j {f['index_sets'][1]} k {f['index_sets'][2]}")
            P("      " + "  ".join(f"{tuple(x['ijk'])}{'+' if x['sign'] > 0 else '-'}{x['bits_below_largest']:.3f}"
                                   for x in f["cells"][:16]))
        P()

    names = [n for _, runs in GROUPS for n, _ in runs]
    with open(OUT + "_c_per_step.tsv", "w", encoding="utf-8") as f:
        f.write("s\t" + "\t".join(names) + "\n")
        for s in range(1, 5001):
            f.write(f"{s}\t" + "\t".join(f"{cs[n][s]:.12f}" for n in names) + "\n")
    with open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8") as f:
        f.write("run\ts\tcells_nonzero\tcells_within_8_bits\n")
        f.writelines(f"{n}\t{s}\t{a}\t{b}\n" for n, s, a, b in cell_rows)

    fig, axes = plt.subplots(2, 4, figsize=(20.0, 9.5), dpi=200)
    fig.patch.set_facecolor("white")
    for k, (title, runs) in enumerate(GROUPS):
        shades = SHADES if k == 0 else SHADES_B
        for r, xmax in enumerate((5000, 450)):
            ax = axes[r][k]
            for (name, label), col in zip(runs, shades):
                ss = [s for s in sorted(cs[name]) if s <= xmax]
                ax.plot(ss, [cs[name][s] for s in ss], color=col, lw=1.6, zorder=3, label=label)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"):
                ax.spines[sp].set_color("#b5b5b5")
            ax.tick_params(colors=S.INK2, labelsize=9.5)
            ax.grid(True, color=S.GRID, lw=0.8, zorder=0)
            ax.set_axisbelow(True)
            ax.set_xlim(0, xmax)
            ax.set_title(f"{title}\n(s = 0–{xmax})", loc="left", fontsize=9.5, color=S.INK)
            if r == 0:
                ax.legend(frameon=False, fontsize=8, labelcolor=S.INK, loc="best")
            else:
                ax.set_xlabel("steps after putting the seed,  s", fontsize=10, color=S.INK)
            if k == 0:
                ax.set_ylabel("c(τ)", fontsize=10.5, color=S.INK)
    fig.suptitle("N = 8:  seed 3 = the same thin value on every cell of the 8×8×8 array  —  per-step increment c",
                 x=0.012, ha="left", fontsize=13, color=S.INK)
    fig.text(0.012, 0.008, "c(τ) = L(τ) − 3 L(τ−1), L = log₂ Σx².  512-bit engine, no normalization.  Each panel has its own vertical scale.",
             ha="left", va="bottom", fontsize=8.3, color=S.INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    fig.savefig(OUT + ".svg", facecolor="white")
    fig.savefig(OUT + ".png", facecolor="white")
    plt.close(fig)
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
