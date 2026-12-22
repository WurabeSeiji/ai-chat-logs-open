#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図と表：正規化 5 通りの 30 本。runs/five_ways_20261222/readout_*.tsv と summary.tsv だけを読む。数の手打ちなし。2026-12-22
図（種あり 3 状態）: 横 = 歩（対数）、縦 = マスの大きさのばらつき（最大 ÷ 最小 − 1、対数）。値は 2 歩で行き来するので偶数の歩だけを描く（× の歩だけは奇数でも描く）。
  × = 特異値の数が初めて 1,1,1 になった保存した歩（偶数・奇数を問わない）。cell はそこから先を描かない（512 ビットを使い切った後の値のため）。
  全体は「なし」との角が全部の歩で 1e-9 度未満なら「なし」の線にまとめる。8×8×8 ごとも同じ。
表: 30 本を 1 行ずつ、最後の状態と、初めて 1,1,1 になった保存した歩とその直前の保存した歩。
出力: figures/figure_five_ways_seeded_20261222.png（英語 _en）、runs/five_ways_20261222/table_30_runs.tsv
"""
import csv, math, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent; D = HERE / "runs" / "five_ways_20261222"; F = HERE / "figures"; F.mkdir(exist_ok=True)
plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False
INK, SUB = "#191919", "#666666"; MODES = ("none", "whole", "block8", "cell", "triangle")
COL = {"none": "#257de0", "triangle": "#f47230", "block8": "#00b894", "cell": "#8a8a8a"}
JA = {"none": "なし", "whole": "全体", "block8": "8×8×8 ごと", "cell": "マスごと", "triangle": "三角形ごと"}
EN = {"none": "none", "whole": "whole array", "block8": "each 8×8×8 block", "cell": "each cell", "triangle": "each triangle"}
ST = (("sparse_n8", "スカスカ N=8", "Sparse N=8"), ("packed_n8", "ギチギチ N=8", "Packed N=8"), ("sparse_n64", "スカスカ N=64", "Sparse N=64"))


def read(name):
    R = {m: [] for m in MODES}
    for r in csv.DictReader(open(D / f"readout_{name}.tsv", encoding="utf-8"), delimiter="\t"):
        R[r["normalize"]].append((int(r["tau"]), float(r["spread"]) - 1, r["parts_i_j_k"], float(r["angle_to_none_deg"]), int(r["cells"])))
    return R


def broke(q):
    for a, b in zip(q, q[1:]):
        if b[2] == "1,1,1":
            return a[0], b[0], b[1]
    return None


def table():
    S = {(r["normalize"], r["state"]): r for r in csv.DictReader(open(D / "summary.tsv", encoding="utf-8"), delimiter="\t")}
    out = ["state\tnormalize\tfinal_tau\tstopped\tparts_at_the_last_saved_step\tspread_minus_1_at_the_last_saved_step\tbecame_1_1_1_after_step\tand_not_later_than_step\tsame_bytes_as_the_past_run"]
    for sd in ("noseed", "seed"):
        for s, _, _ in ST:
            R = read(f"{s}__{sd}")
            for m in MODES:
                x = S[m, f"{s}__{sd}"]; q = [r for r in R[m] if r[4]]; b = broke(q); out.append("\t".join(map(str, (f"{s}__{sd}", m, x["final_tau"], x["stopped"], q[-1][2], f"{q[-1][1]:.4g}", *(b[:2] if b else ("-", "-")), x["same_bytes_as_the_past_run"]))))
    (D / "table_30_runs.tsv").write_text("\n".join(out) + "\n", encoding="utf-8"); print("\n".join(out))


def draw(en):
    L = EN if en else JA; fig, ax = plt.subplots(1, 3, figsize=(14, 4.9), sharey=True); hs = {}
    for a, (s, ja, eng) in zip(ax, ST):
        R = read(f"{s}__seed"); same = [m for m in ("whole", "block8") if max(r[3] for r in R[m]) < 1e-9]
        for m in ("none", "block8", "cell", "triangle"):
            if m in same:
                continue
            q = [r for r in R[m] if r[4]]; b = broke(q)
            p = [r for r in q if (r[0] % 2 == 0 or (b and r[0] == b[1])) and r[0] > 0 and r[1] > 0 and not (m == "cell" and b and r[0] > b[1])]
            hs[m], = a.plot([r[0] for r in p], [r[1] for r in p], color=COL[m], lw=2, zorder=3 if m != "none" else 2)
            if b:
                a.plot(b[1], b[2], "x", color=COL[m], ms=10, mew=2.5, zorder=5)
        a.set_xscale("log"); a.set_yscale("log"); a.set_title(eng if en else ja, loc="left", fontsize=13, fontweight="bold", color=INK, pad=26)
        a.text(0, 1.025, (("same line as none: " if en else "「なし」と同じ線：") + (", " if en else "・").join(L[m] for m in same)), transform=a.transAxes, fontsize=9.5, color=SUB)
        a.set_xlabel("step τ" if en else "歩 τ", color=SUB); a.grid(color="#e8e8e8", lw=.7); a.set_axisbelow(True); a.tick_params(labelsize=9, colors=SUB)
        for k, v in a.spines.items():
            v.set_visible(k in ("left", "bottom")); v.set_color("#bbbbbb")
    ax[0].set_ylabel("spread of cell sizes, largest ÷ smallest − 1" if en else "マスの大きさのばらつき（最大 ÷ 最小 − 1）", color=SUB)
    x, = ax[0].plot([], [], "x", color=INK, ms=9, mew=2.5); o = ("none", "block8", "cell", "triangle")
    fig.legend([hs[m] for m in o] + [x], [L[m] for m in o] + ["form lost (rank 1)" if en else "形が壊れた歩（1 方向だけの形になった）"], loc="upper center", ncol=5, frameon=False, fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, .92)); p = F / f"figure_five_ways_seeded_20261222{'_en' if en else ''}.png"; fig.savefig(p, dpi=150, facecolor="white"); plt.close(fig); print(p.name)


table(); draw(False); draw(True)
