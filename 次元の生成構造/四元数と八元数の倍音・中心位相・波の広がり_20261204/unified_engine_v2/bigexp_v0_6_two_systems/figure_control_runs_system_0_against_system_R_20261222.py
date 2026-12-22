#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：対照走行の、系 0（正規化なし）と系 R（板ごとに正規化）の違い。readout_<名前>.tsv だけを読む。数の手打ちなし。2026-12-22
列 1: 2 つの系の状態の間の角（系 0 も板ごとに大きさ 1 にそろえて比べる。度、対数の軸。0 は軸の下端に置く）
列 2: その歩の最大の値から 64 ビット以内にあるマスの数
列 3: 1 歩ごとの全体の伸び g = log2(|Tri(T)|/|T|³)
出力: figures/figure_control_runs_n8_20261222.png、figure_control_runs_n64_20261222.png（英語版は _en）
"""
import csv, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
D = HERE / "runs" / "control_past_runs_20261222"; F = HERE / "figures"; F.mkdir(exist_ok=True)
plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False
C0, CR, INK, SUB = "#257de0", "#f47230", "#191919", "#666666"
N8 = [("n8_table_no_seed", "八元数の表、種なし", "Octonion table, no seed"), ("n8_table_seed_1over10000", "八元数の表、種 1/10000", "Octonion table, seed 1/10000"),
      ("n8_packed_no_seed", "全部のマスに詰めた状態、種なし", "Packed state, no seed"), ("n8_packed_equal_seeds", "詰めた状態、同じ種 1/16", "Packed state, equal seeds 1/16"),
      ("n8_packed_different_seeds", "詰めた状態、違う種 1/16, 1/32, 1/64", "Packed state, seeds 1/16, 1/32, 1/64")]
N64 = [("n64_table_no_seed", "表の積、種なし", "Product of tables, no seed"), ("n64_table_thin_seed", "表の積、薄い種 1/640000", "Product of tables, thin seed 1/640000"),
       ("n64_base_point_no_seed", "基点の状態、種なし", "Base-point state, no seed"), ("n64_base_point_one_cell_17over16", "基点の状態、1 マスだけ 17/16 倍", "Base-point state, one cell times 17/16"),
       ("n64_32_pairs_diagonal", "32 対の対角", "32 pairs, diagonal"), ("n64_32_cycle_no_seed", "32 の巡回、種なし", "32-cycle, no seed"), ("n64_32_cycle_equal_seeds", "32 の巡回、種 1/16", "32-cycle, seeds 1/16")]
FLOOR = 1e-9


def draw(cases, tag, en):
    cases = [c for c in cases if (D / f"readout_{c[0]}.tsv").exists()]
    fig, ax = plt.subplots(len(cases), 3, figsize=(13.5, 2.05 * len(cases) + 1.2), squeeze=False)
    head = ["Angle between the two systems (deg)", "Cells within 64 bits of the largest", "Growth per step, log2(|Tri T| / |T|³)"] if en else ["2 つの系の状態の間の角（度）", "最大から 64 ビット以内のマスの数", "1 歩ごとの伸び log2(|Tri T| / |T|³)"]
    for r, (name, ja, eng) in enumerate(cases):
        q = list(csv.DictReader(open(D / f"readout_{name}.tsv", encoding="utf-8"), delimiter="\t")); t = np.array([int(x["tau"]) for x in q]); g = lambda k: np.array([float(x[k]) for x in q])
        a = ax[r, 0]; y = g("angle_deg"); a.plot(t, np.maximum(y, FLOOR), color=INK, lw=1.6); a.set_yscale("log"); a.set_ylim(FLOOR / 2, 400); a.set_yticks([FLOOR, 1e-6, 1e-3, 1, 100]); a.set_yticklabels(["0", "1e-6", "1e-3", "1", "100"])
        a.set_title(eng if en else ja, loc="left", fontsize=11, color=INK)
        if y.max() == 0:
            a.text(.5, .5, "exactly 0 at every saved step" if en else "保存した全部の歩でちょうど 0", transform=a.transAxes, ha="center", va="center", fontsize=10, color=SUB)
        for c, k, log in ((1, "cells64_system", True), (2, "g_system", False)):
            b = ax[r, c]
            b.plot(t, g(k + "0"), color=C0, lw=3.2, label="System 0: Tri only" if en else "系 0：Tri のまま"); b.plot(t, g(k + "R"), color=CR, lw=1.4, label="System R: every plate set to size 1" if en else "系 R：板ごとに大きさ 1")
            if log:
                b.set_yscale("log"); m = np.concatenate([g(k + "0"), g(k + "R")]); b.set_ylim(max(m.min() / 2, .8), m.max() * 2)
        for c in range(3):
            b = ax[r, c]; b.grid(color="#e8e8e8", lw=.7); b.set_axisbelow(True); b.tick_params(labelsize=8.5, colors=SUB)
            for s in ("top", "right"):
                b.spines[s].set_visible(False)
            for s in ("left", "bottom"):
                b.spines[s].set_color("#bbbbbb")
    for c in range(3):
        ax[0, c].annotate(head[c], (0, 1), xytext=(0, 26), xycoords="axes fraction", textcoords="offset points", fontsize=11.5, fontweight="bold", color=INK)
        ax[-1, c].set_xlabel("step τ" if en else "歩 τ", fontsize=10, color=SUB)
    h, l = ax[0, 1].get_legend_handles_labels(); fig.legend(h, l, loc="upper right", ncol=2, frameon=False, fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 1 - .42 / fig.get_figheight())); p = F / f"figure_control_runs_{tag}_20261222{'_en' if en else ''}.png"; fig.savefig(p, dpi=150, facecolor="white"); plt.close(fig); print(p.name)


for en in (False, True):
    draw(N8, "n8", en); draw(N64, "n64", en)
