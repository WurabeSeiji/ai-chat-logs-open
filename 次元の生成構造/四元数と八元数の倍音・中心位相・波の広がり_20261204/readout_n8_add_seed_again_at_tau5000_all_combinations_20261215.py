#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N = 8：τ = 5000 の状態に種をもう一度足した 36 本の読出し。2026-12-15

走行: unified_engine_v2/bigexp_v0_3_sparse_fullsave/run_n8_add_seed_again_at_tau5000_all_combinations_20261215.py
  背景 3（noseed / seed1 / seed2 の τ = 5000 の状態）× ε 2（1/10000, 1/640000）× 大きさの取り方 3（unit / maxcell / R）
  × 符号 2。種の場所は (0,1,0)。さらに 5000 歩（τ = 5000 → 10000）。
比べる相手: 12/14 の 3 本（種を足さずに τ = 0 から 5000 まで走らせたもの）。

読むもの（走行はしない。乱数・正規化なし）。以下 s = τ − 5000（種を足してからの歩数）:
  (1) 毎歩の c(τ) = L(τ) − 3 L(τ−1)、L = log2 Σx²（軌跡の記録から。12〜13 桁）。
      c の最小とその歩、c が一定の区間（隣の歩との差が 1e-9 未満が 20 歩以上）、s = 1 と s = 5000 の c。
  (2) 保存した歩の状態で、最大のマスから 8 ビット以内にあるマスの数。
  (3) τ = 5000（種を足した直後）と τ = 10000 の状態で、最大から 8 ビット以内のマスの添字の集合と符号、
      何ビット下か。添字は名札で、場所や距離と読む意図はない。
  (4) 種を足す前の背景（12/14 の τ = 5000）と比べて、残る 8 個の添字の集合が同じか。
  図: 背景ごとのパネルに、36 本の c を s に対して（上段 s = 0〜5000、下段 s = 0〜450）。

出力（results/）:
  readout_n8_add_seed_again_at_tau5000_all_combinations_20261215.txt / .json
  …_c_per_step.tsv（36 本の毎歩の c）  …_cells_per_saved_step.tsv  ….svg / .png
使い方: python3 readout_n8_add_seed_again_at_tau5000_all_combinations_20261215.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214 as S

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
RUNS = os.path.join(S.V03, "n8_add_seed_again_at_tau5000_all_combinations_20261215")
OUT = os.path.join(RES, "readout_n8_add_seed_again_at_tau5000_all_combinations_20261215")
TAU0 = 5000
BGS = ("noseed", "seed1", "seed2")
BG_DIR = {"noseed": os.path.join(S.NOSEED, "n8_no_seed"),
          "seed1": os.path.join(S.SEEDED, "n8_form_of_n64_eps_1over10000"),
          "seed2": os.path.join(S.SEEDED, "n8_form_of_n512_eps_1over640000")}
EPS = ("1over10000", "1over640000")
SCALES = ("unit", "maxcell", "R")
SIGNS = ("plus", "minus")
COL = {"1over10000": S.ORANGE, "1over640000": S.BLUE}
LS = {"plus": "-", "minus": (0, (4, 2))}
LW = {"unit": 2.2, "maxcell": 1.5, "R": 0.9}
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def load_c(d):
    """s（= τ − 走行の最初の τ）→ c。"""
    rows = {}
    with open(os.path.join(d, "trajectory.tsv"), encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        ik, inorm = head.index("k_tri"), head.index("norm_log2")
        for line in f:
            q = line.rstrip("\n").split("\t")
            if len(q) >= len(head):
                rows.setdefault(int(q[0]), (int(q[ik]), float(q[inorm])))
    ts = sorted(rows)
    assert ts == list(range(ts[0], ts[-1] + 1)), "歩が抜けている"
    return {t - ts[0]: 2 * (rows[t][0] + rows[t][1] - 3 * rows[t - 1][1]) for t in ts[1:]}


def top_cells(path, within=8):
    cells = sorted((d, sg, key) for d, sg, key in S.bits_below_max(path, 8) if d <= within)
    return cells


def index_sets(cells):
    return tuple(sorted({k[a] for _, _, k in cells}) for a in range(3))


def main():
    res = {"tau_start": TAU0, "runs": {}, "backgrounds": {}}
    P("N = 8：τ = 5000 の状態に種 (0,1,0) をもう一度足して、さらに 5000 歩。s = τ − 5000。")
    P(f"a = {S.A:.12f}。c が一定の区間：隣の歩との差が {S.TOL:g} 未満が {S.MIN_LEN} 歩以上。")
    P()
    P("種を足す前の背景（12/14 の τ = 5000 の状態）で、最大から 8 ビット以内のマス")
    bg_sets = {}
    for bg in BGS:
        cells = top_cells(os.path.join(BG_DIR[bg], "states", f"state_tau_{TAU0:06d}.tri2"))
        bg_sets[bg] = index_sets(cells)
        res["backgrounds"][bg] = {"cells_within_8_bits": len(cells), "index_sets": [list(x) for x in bg_sets[bg]]}
        P(f"  {bg}: {len(cells)} 個   i {list(bg_sets[bg][0])}  j {list(bg_sets[bg][1])}  k {list(bg_sets[bg][2])}")
    P()

    cs, cell_rows = {}, []
    names = [(f"bg_{bg}__eps_{en}__{sc}__{sn}", bg, en, sc, sn)
             for bg in BGS for en in EPS for sc in SCALES for sn in SIGNS]
    seedval = {}
    with open(os.path.join(RUNS, "seed_values.tsv"), encoding="utf-8") as f:
        f.readline()
        for line in f:
            q = line.rstrip("\n").split("\t")
            seedval[q[0]] = float(q[6])
    for bg in BGS:
        P(f"==== 背景 {bg} ====")
        P("  走行（ε / 取り方 / 符号）              種÷最大のマス   s=1 の c        c の最小（s）            c が一定の区間（s の範囲: c）")
        for name, b, en, sc, sn in names:
            if b != bg:
                continue
            d = os.path.join(RUNS, name)
            c = load_c(d)
            cs[name] = c
            smin = min(c, key=c.get)
            pl = S.plateaus(c)
            pls = "  ".join(f"{a}–{bb}: {v:.9f}" for a, bb, v in pl)
            P(f"  {en:11s} {sc:7s} {sn:5s}   {seedval[name]:.6e}   {c[1]:14.9f}  {c[smin]:14.9f} ({smin:4d})   {pls}")
            states = S.state_files([d])
            counts = {}
            for t in sorted(states):
                n8 = sum(1 for dd, _, _ in S.bits_below_max(states[t], 8) if dd <= 8)
                counts[t - TAU0] = n8
                cell_rows.append((name, t - TAU0, n8))
            first = top_cells(states[TAU0])
            last = top_cells(states[max(states)])
            res["runs"][name] = {
                "background": bg, "eps": en, "scale": sc, "sign": sn, "seed_over_largest_cell": seedval[name],
                "c_at_s1": c[1], "c_min": {"s": smin, "c": c[smin]}, "c_at_s5000": c[max(c)],
                "plateaus": [{"s_from": a, "s_to": bb, "c": v} for a, bb, v in pl],
                "cells_within_8_bits_by_s": counts,
                "after_adding_seed": {"cells_within_8_bits": len(first), "index_sets": [list(x) for x in index_sets(first)]},
                "final": {"cells_within_8_bits": len(last), "index_sets": [list(x) for x in index_sets(last)],
                          "same_index_sets_as_background": index_sets(last) == bg_sets[bg],
                          "cells": [{"ijk": list(k), "sign": sg, "bits_below_largest": dd} for dd, sg, k in last[:16]]}}
        P()
        P("  最大から 8 ビット以内のマスの数（s = 0, 1, 2, 10, 20, 30, 33, 40, 60, 100, 200, 300, 350, 375, 400, 1000, 5000）と、"
          "s = 5000 で残る添字の集合")
        marks = [0, 1, 2, 10, 20, 30, 33, 40, 60, 100, 200, 300, 350, 375, 400, 1000, 5000]
        for name, b, en, sc, sn in names:
            if b != bg:
                continue
            r = res["runs"][name]
            cnt = " ".join(f"{r['cells_within_8_bits_by_s'][m]:3d}" for m in marks)
            fs = r["final"]["index_sets"]
            same = "背景と同じ" if r["final"]["same_index_sets_as_background"] else "背景と違う"
            P(f"  {en:11s} {sc:7s} {sn:5s}  {cnt}   i {fs[0]} j {fs[1]} k {fs[2]}  （{same}）")
        P()

    with open(OUT + "_c_per_step.tsv", "w", encoding="utf-8") as f:
        f.write("s\t" + "\t".join(n for n, *_ in names) + "\n")
        for s in range(1, 5001):
            f.write(f"{s}\t" + "\t".join(f"{cs[n][s]:.12f}" for n, *_ in names) + "\n")
    with open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8") as f:
        f.write("run\ts\tcells_within_8_bits\n")
        f.writelines(f"{n}\t{s}\t{v}\n" for n, s, v in cell_rows)

    fig, axes = plt.subplots(2, 3, figsize=(16.0, 9.5), dpi=200)
    fig.patch.set_facecolor("white")
    for k, bg in enumerate(BGS):
        for r, xmax in enumerate((5000, 450)):
            ax = axes[r][k]
            for name, b, en, sc, sn in names:
                if b != bg:
                    continue
                ss = [s for s in sorted(cs[name]) if s <= xmax]
                ax.plot(ss, [cs[name][s] for s in ss], color=COL[en], ls=LS[sn], lw=LW[sc], zorder=3)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"):
                ax.spines[sp].set_color("#b5b5b5")
            ax.tick_params(colors=S.INK2, labelsize=9.5)
            ax.grid(True, color=S.GRID, lw=0.8, zorder=0)
            ax.set_axisbelow(True)
            ax.set_xlim(0, xmax)
            ax.set_title(f"background: {bg} state at τ = 5000   (s = 0–{xmax})", loc="left", fontsize=10.5, color=S.INK)
            if r == 1:
                ax.set_xlabel("steps after adding the seed,  s = τ − 5000", fontsize=10, color=S.INK)
            if k == 0:
                ax.set_ylabel("c(τ)", fontsize=10.5, color=S.INK)
    from matplotlib.lines import Line2D
    hs = [Line2D([0], [0], color=COL["1over640000"], lw=2), Line2D([0], [0], color=COL["1over10000"], lw=2),
          Line2D([0], [0], color=S.INK2, lw=1.5, ls=LS["plus"]), Line2D([0], [0], color=S.INK2, lw=1.5, ls=LS["minus"]),
          Line2D([0], [0], color=S.INK2, lw=LW["unit"]), Line2D([0], [0], color=S.INK2, lw=LW["maxcell"]),
          Line2D([0], [0], color=S.INK2, lw=LW["R"])]
    fig.legend(hs, ["ε = 1/640000", "ε = 1/10000", "sign +", "sign −", "size: ε·2^E", "size: ε·|largest cell|", "size: ε·R/8"],
               loc="upper left", bbox_to_anchor=(0.008, 0.955), ncol=7, frameon=False, fontsize=9.5, labelcolor=S.INK)
    fig.suptitle("N = 8:  a seed added again at (0,1,0) to the state at τ = 5000, then 5000 more steps  —  per-step increment c",
                 x=0.012, ha="left", fontsize=13, color=S.INK)
    fig.text(0.012, 0.008, "c(τ) = L(τ) − 3 L(τ−1), L = log₂ Σx².  512-bit engine, no normalization.  Each panel has its own vertical scale.  "
             "12 runs per panel (2 sizes of ε × 3 ways of scaling × 2 signs).", ha="left", va="bottom", fontsize=8.3, color=S.INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 0.925))
    fig.savefig(OUT + ".svg", facecolor="white")
    fig.savefig(OUT + ".png", facecolor="white")
    plt.close(fig)

    P("出力")
    for ext in (".txt", ".json", "_c_per_step.tsv", "_cells_per_saved_step.tsv", ".svg", ".png"):
        P(f"  results/{os.path.basename(OUT)}{ext}")
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
