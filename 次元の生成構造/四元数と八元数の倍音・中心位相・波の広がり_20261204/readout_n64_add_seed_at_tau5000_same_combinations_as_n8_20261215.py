#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N = 64：τ = 5000 の状態に種 (0,1,0) を足した 56 本の読出し（N = 8 と同じ組み合わせ）。2026-12-15

走行: unified_engine_v2/bigexp_v0_3_sparse_fullsave/run_n64_add_seed_at_tau5000_same_combinations_as_n8_20261215.py
  系列 again（36 本）: 背景 3（種なし・種 1・種 2 の τ = 5000）× ε 2 × 大きさの取り方 3 × 符号 2
  系列 strong（20 本）: 背景 2（種 1・種 2）× 比 5（種 ÷ 最大のマス = 1/1000 … 10）× 符号 2
読むもの（走行はしない。乱数・正規化なし）。s = τ − 5000（種を足してからの歩数）:
  毎歩の c(τ) = L(τ) − 3 L(τ−1)（軌跡の記録から）：s = 1 の c、c の最小とその歩、s = 5000 の c、c が一定の区間
  （隣の歩との差が 1e-9 未満が 20 歩以上）。
  保存した歩のうち MARKS の歩で、最大から 8 ビット以内のマスの数。
  s = 5000 で残るマス（最大から 8 ビット以内）：個数、区画（添字を 8 で割った商の組）の数、
  区画の中の添字（8 で割った余り）の集合。添字は名札で、場所や距離と読む意図はない。
出力（results/）: readout_n64_add_seed_at_tau5000_same_combinations_as_n8_20261215.txt / .json / _c_per_step.tsv
  / _cells_per_saved_step.tsv / .svg / .png
使い方: python3 readout_n64_add_seed_at_tau5000_same_combinations_as_n8_20261215.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214 as S
import readout_n8_add_seed_again_at_tau5000_all_combinations_20261215 as R

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(S.V03, "n64_add_seed_at_tau5000_same_combinations_as_n8_20261215")
OUT = os.path.join(HERE, "results", "readout_n64_add_seed_at_tau5000_same_combinations_as_n8_20261215")
N, TAU0 = 64, 5000
MARKS = [0, 1, 2, 10, 20, 30, 33, 40, 60, 100, 200, 300, 350, 375, 400, 1000, 5000]
BG_DIR = {"noseed": os.path.join(S.NOSEED, "n64_no_seed"), "seed1": S.N64OLD,
          "seed2": os.path.join(S.SEEDED, "n64_form_of_n512_eps_1over640000")}
EPS, SCALES, SIGNS = ("1over10000", "1over640000"), ("unit", "maxcell", "R"), ("plus", "minus")
STRONG = ("1over1000", "1over100", "1over10", "1", "10")
GROUPS = [(f"again: background {bg}", [(f"again__bg_{bg}__eps_{e}__{sc}__{sn}", f"ε={e.replace('over', '/')} {sc} {sn}")
                                       for e in EPS for sc in SCALES for sn in SIGNS]) for bg in ("noseed", "seed1", "seed2")] \
       + [(f"strong: background {bg}", [(f"strong__bg_{bg}__ratio_{r}__{sn}", f"ratio={r.replace('over', '/')} {sn}")
                                        for r in STRONG for sn in SIGNS]) for bg in ("seed1", "seed2")]
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def shape(path):
    cells = [key for d, _, key in S.bits_below_max(path, N) if d <= 8]
    blocks = {(i // 8, j // 8, k // 8) for i, j, k in cells}
    inner = [sorted({key[a] % 8 for key in cells}) for a in range(3)]
    return len(cells), len(blocks), inner


def main():
    res = {"N": N, "tau_start": TAU0, "backgrounds": {}, "runs": {}}
    P("N = 64：τ = 5000 の状態に種 (0,1,0) を足して、さらに 5000 歩。s = τ − 5000。")
    P(f"a = {S.A:.12f}。c が一定の区間：隣の歩との差が {S.TOL:g} 未満が {S.MIN_LEN} 歩以上。")
    P()
    P("種を足す前の背景（τ = 5000）：最大から 8 ビット以内のマスの数 / 区画の数 / 区画の中の添字の集合")
    for bg, d in BG_DIR.items():
        n8, nb, inner = shape(os.path.join(d, "states", f"state_tau_{TAU0:06d}.tri2"))
        res["backgrounds"][bg] = {"cells_within_8_bits": n8, "blocks": nb, "inner_index_sets": inner}
        P(f"  {bg}: {n8} 個 / {nb} 区画 / a {inner[0]} b {inner[1]} c {inner[2]}")
    P()
    cs, cell_rows = {}, []
    for title, runs in GROUPS:
        P(f"==== {title} ====")
        P("  走行                              種÷最大のマス    s=1 の c        c の最小（s）             s=5000 の c      c が一定の区間（s の範囲: c）")
        seedval = {}
        with open(os.path.join(RUNS, "seed_values.tsv"), encoding="utf-8") as f:
            f.readline()
            for line in f:
                q = line.rstrip("\n").split("\t")
                seedval[q[0]] = float(q[2])
        for name, label in runs:
            d = os.path.join(RUNS, name)
            c = R.load_c(d)
            cs[name] = c
            smin = min(c, key=c.get)
            pl = S.plateaus(c)
            P(f"  {label:32s} {seedval[name]:.6e}  {c[1]:14.9f}  {c[smin]:14.9f} ({smin:4d})  {c[max(c)]:14.9f}   "
              + "  ".join(f"{a}–{b}: {v:.9f}" for a, b, v in pl))
            states = S.state_files([d])
            counts = {}
            for m in MARKS:
                counts[m] = sum(1 for dd, _, _ in S.bits_below_max(states[TAU0 + m], N) if dd <= 8)
                cell_rows.append((name, m, counts[m]))
            n8, nb, inner = shape(states[max(states)])
            bgname = name.split("__bg_")[1].split("__")[0]
            res["runs"][name] = {
                "group": title, "label": label, "seed_over_largest_cell": seedval[name],
                "c_at_s1": c[1], "c_min": {"s": smin, "c": c[smin]}, "c_at_s5000": c[max(c)],
                "plateaus": [{"s_from": a, "s_to": b, "c": v} for a, b, v in pl],
                "cells_within_8_bits_by_s": counts,
                "final": {"cells_within_8_bits": n8, "blocks": nb, "inner_index_sets": inner,
                          "same_as_background": {"cells_within_8_bits": n8, "blocks": nb, "inner_index_sets": inner}
                          == res["backgrounds"][bgname]}}
        P()
        P("  最大から 8 ビット以内のマスの数（s = " + ", ".join(map(str, MARKS)) + "）｜ s = 5000：区画の数 / 区画の中の添字")
        for name, label in runs:
            r = res["runs"][name]
            f = r["final"]
            same = "背景と同じ" if f["same_as_background"] else "背景と違う"
            P(f"  {label:32s} " + " ".join(f"{r['cells_within_8_bits_by_s'][m]:4d}" for m in MARKS)
              + f" ｜ {f['blocks']} 区画 a {f['inner_index_sets'][0]} b {f['inner_index_sets'][1]} c {f['inner_index_sets'][2]}（{same}）")
        P()

    names = [n for _, runs in GROUPS for n, _ in runs]
    with open(OUT + "_c_per_step.tsv", "w", encoding="utf-8") as f:
        f.write("s\t" + "\t".join(names) + "\n")
        for s in range(1, 5001):
            f.write(f"{s}\t" + "\t".join(f"{cs[n][s]:.12f}" for n in names) + "\n")
    with open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8") as f:
        f.write("run\ts\tcells_within_8_bits\n")
        f.writelines(f"{n}\t{s}\t{v}\n" for n, s, v in cell_rows)

    fig, axes = plt.subplots(2, 5, figsize=(25.0, 9.5), dpi=160)
    fig.patch.set_facecolor("white")
    for k, (title, runs) in enumerate(GROUPS):
        cmap = plt.get_cmap("Blues")
        for r, xmax in enumerate((5000, 450)):
            ax = axes[r][k]
            for idx, (name, label) in enumerate(runs):
                ss = [s for s in sorted(cs[name]) if s <= xmax]
                ax.plot(ss, [cs[name][s] for s in ss], color=cmap(0.35 + 0.6 * (idx // 2) / max(1, len(runs) // 2 - 1)),
                        ls="-" if idx % 2 == 0 else (0, (4, 2)), lw=1.4, zorder=3, label=label)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"):
                ax.spines[sp].set_color("#b5b5b5")
            ax.tick_params(colors=S.INK2, labelsize=9)
            ax.grid(True, color=S.GRID, lw=0.8, zorder=0)
            ax.set_axisbelow(True)
            ax.set_xlim(0, xmax)
            ax.set_title(f"{title}  (s = 0–{xmax})", loc="left", fontsize=10, color=S.INK)
            if r == 0:
                ax.legend(frameon=False, fontsize=6.5, labelcolor=S.INK, loc="best")
            else:
                ax.set_xlabel("steps after adding the seed,  s = τ − 5000", fontsize=9.5, color=S.INK)
            if k == 0:
                ax.set_ylabel("c(τ)", fontsize=10.5, color=S.INK)
    fig.suptitle("N = 64:  a seed added at (0,1,0) to the states at τ = 5000 (same combinations as N = 8)  —  per-step increment c",
                 x=0.012, ha="left", fontsize=13, color=S.INK)
    fig.text(0.012, 0.008, "c(τ) = L(τ) − 3 L(τ−1), L = log₂ Σx².  512-bit engine, no normalization.  Each panel has its own vertical scale.  "
             "Solid: sign +, dashed: sign −.", ha="left", va="bottom", fontsize=8.3, color=S.INK2)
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
