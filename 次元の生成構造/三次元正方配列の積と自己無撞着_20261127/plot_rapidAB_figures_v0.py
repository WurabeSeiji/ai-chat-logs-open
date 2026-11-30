#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 A（シュア・カシミール安定性定理と E8 の直積分裂）・速報 B（別の 3 次自己縮約との比較）の図
（各 2 枚 × 日英 = 8 枚）。数値はすべて results/ の実測ログの値をそのまま使う（乱数なし）。
"""
import os

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = ["Hiragino Sans", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
OUT = "results"
os.makedirs(OUT, exist_ok=True)

T = {
    "ja": {
        "a1_title": "(a) シュア・カシミール安定性公式 $\\mu(R) = 3 - C_2(R)/h^\\vee$",
        "a1_x": "$C_2(R)\\,/\\,h^\\vee$",
        "a1_y": "接空間乗数 $\\mu$",
        "unstable": "不安定 ($\\mu>1$)",
        "stable": "安定",
        "a1b_title": "(b) $E_8$ の正則極大部分群方向の最大乗数",
        "a1b_y": "最大乗数 $|\\mu|$",
        "simple": "単純な部分群",
        "product": "積の部分群",
        "a2_title": "同じ土俵（$\\mathrm{Sym}^2(\\mathfrak{g})$ 上の $C_2$）で閾値が 2 倍違う：$E_8$",
        "ricci": "リッチ流：不安定 $C_2 < h^\\vee$",
        "tri": "Tri：不安定 $C_2 < 2h^\\vee$",
        "band": "Tri だけが不安定な帯",
        "b1_title": "(a) Hurwitz 選別（第 1 速報と同じ判定）",
        "b1b_title": "(b) 三角形ループ族 216 変種の内訳",
        "b1b_x": "変種数",
        "ops": ["A  Tri", "C  四面体型 $\\frac{1}{4}\\nabla I_{K_4}$", "D  メロン型"],
        "cells": {"F": "不動", "Z": "消滅", "P2": "周期2", "X": "崩れる"},
        "b2_title": "$E_8$ 結晶まわりの最大乗数：Tri（＝四面体型）とメロン型",
        "b2_y": "最大乗数 $|\\mu|$",
    },
    "en": {
        "a1_title": "(a) Schur–Casimir stability formula $\\mu(R) = 3 - C_2(R)/h^\\vee$",
        "a1_x": "$C_2(R)\\,/\\,h^\\vee$",
        "a1_y": "tangent multiplier $\\mu$",
        "unstable": "unstable ($\\mu>1$)",
        "stable": "stable",
        "a1b_title": "(b) Largest multiplier along regular maximal subgroups of $E_8$",
        "a1b_y": "largest multiplier $|\\mu|$",
        "simple": "simple subgroup",
        "product": "product subgroup",
        "a2_title": "Same arena ($C_2$ on $\\mathrm{Sym}^2(\\mathfrak{g})$), threshold differs by 2: $E_8$",
        "ricci": "Ricci flow: unstable iff $C_2 < h^\\vee$",
        "tri": "Tri: unstable iff $C_2 < 2h^\\vee$",
        "band": "band unstable only under Tri",
        "b1_title": "(a) Hurwitz selection (same test as Rapid Report 1)",
        "b1b_title": "(b) Breakdown of the 216 triangle-loop variants",
        "b1b_x": "number of variants",
        "ops": ["A  Tri", "C  tetrahedral $\\frac{1}{4}\\nabla I_{K_4}$", "D  melonic"],
        "cells": {"F": "fixed", "Z": "vanish", "P2": "period 2", "X": "breaks"},
        "b2_title": "Largest multiplier around the $E_8$ crystal: Tri (= tetrahedral) vs melonic",
        "b2_y": "largest multiplier $|\\mu|$",
    },
}


def fig_a1(lang):
    t = T[lang]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=200)
    ax = axes[0]
    x = np.linspace(0, 2.72, 100)
    ax.plot(x, 3 - x, color="#333333", lw=1.4)
    ax.axhline(1, color="#888888", ls="--", lw=1)
    ax.axvline(2, color="#D9534F", ls=":", lw=1)
    pts = [  # (C2/h, label, color)  — schur_casimir_theorem results
        (0.0, "1", "#888888"), (3 / 3, "SU(3): 8", "#3B7DDD"), (8 / 3, "SU(3): 27", "#3B7DDD"),
        (8 / 6, "SO(8): 35", "#5CB85C"), (14 / 6, "SO(8): 300", "#5CB85C"),
        (48 / 30, "E8: 3875", "#D9534F"), (62 / 30, "E8: 27000", "#D9534F"),
    ]
    for c, lab, col in pts:
        ax.plot(c, 3 - c, "o", color=col, ms=8, mec="black", mew=0.6)
        ax.annotate(lab, (c, 3 - c), textcoords="offset points", xytext=(6, 6), fontsize=8.5)
    ax.fill_between([0, 2], 1, 3.2, color="#F2DEDE", alpha=0.5, label=t["unstable"])
    ax.set_xlim(-0.1, 2.75)
    ax.set_ylim(0, 3.2)
    ax.set_xlabel(t["a1_x"])
    ax.set_ylabel(t["a1_y"])
    ax.set_title(t["a1_title"], fontsize=11)
    ax.legend(loc="upper right", fontsize=9)

    ax = axes[1]
    names = ["SO(16)", "SU(9)", "E7×SU(2)", "E6×SU(3)", "SU(5)×SU(5)", "G2×F4"]
    vals = [14 / 15, 14 / 15, 7 / 5, 7 / 5, 7 / 5, 7 / 5]
    cols = ["#3B7DDD", "#3B7DDD", "#D9534F", "#D9534F", "#D9534F", "#D9534F"]
    b = ax.bar(range(6), vals, color=cols, edgecolor="#222222")
    for i, v in enumerate(vals):
        ax.text(i, v + 0.03, "7/5" if v > 1 else "14/15", ha="center", fontsize=10, fontweight="bold")
    ax.axhline(1, color="#888888", ls="--", lw=1)
    ax.set_xticks(range(6))
    ax.set_xticklabels(names, rotation=20, ha="right")
    ax.set_ylim(0, 1.65)
    ax.set_ylabel(t["a1b_y"])
    ax.set_title(t["a1b_title"], fontsize=11)
    ax.legend([b[0], b[2]], [t["simple"], t["product"]], loc="upper left", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rA_schur_casimir_and_e8_subgroups_{lang}.png")
    plt.close(fig)


def fig_a2(lang):
    t = T[lang]
    fig, ax = plt.subplots(figsize=(11, 4.2), dpi=200)
    ax.set_xlim(0, 75)
    ax.set_ylim(0, 3)
    ax.axvspan(0, 30, ymin=0.52, ymax=0.9, color="#F2DEDE")
    ax.axvspan(0, 60, ymin=0.1, ymax=0.48, color="#F2DEDE")
    ax.axvspan(30, 60, ymin=0.1, ymax=0.48, color="#F0AD4E", alpha=0.55)
    ax.text(1, 2.45, t["ricci"], fontsize=11, va="center")
    ax.text(1, 1.05, t["tri"], fontsize=11, va="center")
    ax.text(45, 0.55, t["band"], fontsize=10, ha="center", color="#8A4B00")
    for c, lab in [(0, "1"), (48, "3875\n$C_2=48$"), (62, "27000\n$C_2=62$")]:
        ax.axvline(c, color="#333333", lw=1.2)
        ax.text(c + 0.6, 2.85, lab, fontsize=9.5, va="top")
    for c, lab in [(30, "$h^\\vee=30$"), (60, "$2h^\\vee=60$")]:
        ax.axvline(c, color="#D9534F", ls="--", lw=1.2)
        ax.text(c + 0.6, 0.1, lab, fontsize=9.5, color="#D9534F")
    ax.set_yticks([])
    ax.set_xlabel("$C_2(R)$  ($E_8$, long-root normalization)")
    ax.set_title(t["a2_title"], fontsize=11.5)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rA_ricci_vs_tri_threshold_{lang}.png")
    plt.close(fig)


def fig_b1(lang):
    t = T[lang]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.0), dpi=200, gridspec_kw={"width_ratios": [1.1, 1]})
    ax = axes[0]
    grid = [["F", "Z", "P2", "P2", "X"], ["F", "P2", "F", "X", "X"], ["F", "F", "F", "F", "F"]]
    cmap = {"F": "#5CB85C", "Z": "#777777", "P2": "#3B7DDD", "X": "#D9534F"}
    for r, row in enumerate(grid):
        for c, v in enumerate(row):
            ax.add_patch(plt.Rectangle((c, 2 - r), 1, 1, color=cmap[v], ec="white", lw=2))
            ax.text(c + 0.5, 2.5 - r, t["cells"][v], ha="center", va="center", color="white", fontsize=10, fontweight="bold")
    ax.set_xlim(0, 5)
    ax.set_ylim(0, 3)
    ax.set_xticks(np.arange(5) + 0.5)
    ax.set_xticklabels(["$\\mathbb{R}$", "$\\mathbb{C}$", "$\\mathbb{H}$", "$\\mathbb{O}$", "$\\mathbb{S}$"], fontsize=12)
    ax.set_yticks([2.5, 1.5, 0.5])
    ax.set_yticklabels(t["ops"], fontsize=10)
    ax.set_title(t["b1_title"], fontsize=11)
    ax = axes[1]
    labels = ["F 0 X X X", "F X X X X", "F F X X X", "F 0 2 X X", "F 0 F X X",
              "F 2 X X X", "F 0 2 2 X  (Tri)", "F F 2 X X", "F F F X X", "F 0 F F X"]
    counts = [112, 24, 24, 20, 10, 8, 7, 4, 4, 3]
    keepO = [False] * 6 + [True, False, False, True]
    cols = ["#D9534F" if k else "#AAAAAA" for k in keepO]
    ax.barh(range(10)[::-1], counts, color=cols, edgecolor="#222222")
    for i, cnum in enumerate(counts):
        ax.text(cnum + 1.5, 9 - i, str(cnum), va="center", fontsize=9)
    ax.set_yticks(range(10)[::-1])
    ax.set_yticklabels(labels, fontsize=9, family="DejaVu Sans Mono")
    ax.set_xlabel(t["b1b_x"])
    ax.set_title(t["b1b_title"] + "\n(R C H O S: F=fixed, 0=vanish, 2=period 2, X=breaks)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rB_hurwitz_selection_and_216_variants_{lang}.png")
    plt.close(fig)


def fig_b2(lang):
    t = T[lang]
    fig, ax = plt.subplots(figsize=(10.5, 4.6), dpi=200)
    names = ["SO(16)", "SU(9)", "E7×SU(2)", "E6×SU(3)", "SU(5)×SU(5)"]
    tri = [14 / 15, 14 / 15, 7 / 5, 7 / 5, 7 / 5]
    mel = [73 / 45, 73 / 45, 29 / 15, 29 / 15, 29 / 15]
    x = np.arange(5)
    ax.bar(x - 0.2, tri, 0.38, color="#3B7DDD", edgecolor="#222222", label="Tri = $\\frac{1}{4}\\nabla I_{K_4}$")
    ax.bar(x + 0.2, mel, 0.38, color="#AAAAAA", edgecolor="#222222", label="melonic" if lang == "en" else "メロン型")
    for i in range(5):
        ax.text(i - 0.2, tri[i] + 0.03, "14/15" if tri[i] < 1 else "7/5", ha="center", fontsize=9)
        ax.text(i + 0.2, mel[i] + 0.03, "73/45" if mel[i] < 1.7 else "29/15", ha="center", fontsize=9)
    ax.axhline(1, color="#D9534F", ls="--", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels(names)
    ax.set_ylim(0, 2.25)
    ax.set_ylabel(t["b2_y"])
    ax.set_title(t["b2_title"], fontsize=11)
    ax.legend(fontsize=9, loc="upper left")
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rB_e8_tri_vs_melonic_{lang}.png")
    plt.close(fig)


for lg in ("ja", "en"):
    fig_a1(lg)
    fig_a2(lg)
    fig_b1(lg)
    fig_b2(lg)
print("8 figures written to results/")
