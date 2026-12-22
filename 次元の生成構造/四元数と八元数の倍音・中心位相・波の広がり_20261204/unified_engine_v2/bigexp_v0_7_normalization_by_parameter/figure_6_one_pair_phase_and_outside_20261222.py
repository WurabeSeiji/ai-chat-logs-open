#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：粒 1 つの 6 本。readout.tsv だけを読む。左 = 位相の角 Ω（0〜100 歩）、右 = 粒の外の割合（全部の保存歩、乱れありだけ）。出力: figures/figure_6_one_pair_20261222.png、_en。2026-12-22"""
import csv, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parent; R = list(csv.DictReader(open(H / "runs/one_pair_6_runs_20261222/readout.tsv"), delimiter="\t")); plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False
C = {"none": "#257de0", "triangle": "#f47230"}; INK, SUB = "#191919", "#666666"
for en in (False, True):
    L = {"none": "none", "triangle": "each triangle"} if en else {"none": "正規化なし", "triangle": "三角形ごと"}
    fig, ax = plt.subplots(3, 2, figsize=(13, 8.2), gridspec_kw={"width_ratios": [1.5, 1]})
    for r, (k, ja, eng) in enumerate((("none", "乱れなし", "No disturbance"), ("2p14", "粒の外に乱れ 2⁻¹⁴", "Disturbance 2^-14 outside"), ("2p10", "粒の外に乱れ 2⁻¹⁰", "Disturbance 2^-10 outside"))):
        for m in ("none", "triangle"):
            q = [(int(x["tau"]), float(x["Omega_deg"]), float(x["outside"])) for x in R if x["run"] == f"{m}__{k}"]; p = [x for x in q if x[0] <= 100]
            ax[r, 0].plot([x[0] for x in p], [x[1] for x in p], "-", color=C[m], lw=3.4 if m == "none" and k == "none" else 1.6, label=L[m], zorder=2 if m == "none" else 3)
            if k != "none":
                ax[r, 1].plot([max(x[0], .5) for x in q], [x[2] for x in q], color=C[m], lw=2)
        ax[r, 0].set_title(eng if en else ja, loc="left", fontsize=12, fontweight="bold", color=INK); ax[r, 0].set_ylim(0, 180); ax[r, 0].set_yticks([0, 90, 180])
        if k == "none":
            ax[r, 1].text(.5, .5, "outside is 0 in both\n(the two angle curves are the same)" if en else "どちらも粒の外は 0\n（角の 2 本の線は重なっている）", transform=ax[r, 1].transAxes, ha="center", va="center", color=SUB); ax[r, 1].set_axis_off()
        else:
            ax[r, 1].set_xscale("log"); ax[r, 1].set_yscale("log"); ax[r, 1].set_ylim(1e-7, 3); ax[r, 1].set_title("share outside the pair" if en else "粒の外の割合", loc="left", fontsize=11, color=INK)
        for a in ax[r]:
            a.grid(color="#e8e8e8", lw=.7); a.tick_params(labelsize=9, colors=SUB)
            for s, v in a.spines.items():
                v.set_visible(s in ("left", "bottom")); v.set_color("#bbbbbb")
        ax[r, 0].set_ylabel("Ω (deg)" if en else "位相の角 Ω（度）", color=SUB)
    for a in ax[2]:
        a.set_xlabel("step τ" if en else "歩 τ", color=SUB)
    h, l = ax[0, 0].get_legend_handles_labels(); fig.legend(h, l, loc="upper right", ncol=2, frameon=False, fontsize=11); fig.tight_layout(rect=(0, 0, 1, .96)); p = H / "figures" / f"figure_6_one_pair_20261222{'_en' if en else ''}.png"; fig.savefig(p, dpi=130, facecolor="white"); plt.close(fig); print(p)
