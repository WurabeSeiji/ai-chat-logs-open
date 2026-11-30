#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 D の図（2 枚 × 日英 = 4 枚）。
図 1：テンソル全体での絶対値最大の 2 モードが、単位元型の方向 v_a δ_bc にどれだけ入っているか
      （値は results/cmp_ops_unit_element_share_v0.txt と results/cmp_ops_g2_phi_spectrum_v0.txt の実測値）。
図 2：φ（G2 3 形式）＋ε·(e0 を含む成分) から純粋 Tri で反復したときの、八元数の積表の周期 2 軌道への距離
      （このスクリプト内で cmp_ops_g2_phi_spectrum_v0.py と同じ計算をやり直して描く）。
乱数なし。
"""
import os

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cmp_ops_common_v0 import cd_table, op_tri, proj_dist
from cmp_ops_g2_phi_spectrum_v0 import g2_phi

plt.rcParams["font.family"] = ["Hiragino Sans", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
OUT = "results"
os.makedirs(OUT, exist_ok=True)
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#1f1f1f", "#5c5c5c", "#e3e3e3"

# 実測値（results/ のログから転記）
ALG = ["su(2)", "su(3)", "so(5)", "su(4)", "E$_8$", "G$_2$ 3-form φ"]
TOP = [("+3.70", 1.000), ("+3.12", 0.742), ("+3.11", 0.625), ("+2.83", 0.671), ("+2.12", 0.813), ("−2.62", 1.000)]
SEC = [("−2.70", 1.000), ("−2.36", 0.971), ("−2.33", 0.937), ("−2.22", 0.973), ("−2.01", 0.998), ("+2.29", 1.000)]

T = {
    "ja": dict(f1_title="テンソル全体で最も強い 2 つの不安定モードは「単位元型」の方向 $v_a\\delta_{bc}$",
               f1_y="単位元型の方向に入る割合", top="絶対値最大のモード", sec="2 番目のモード",
               f1_note="棒の上の数字は乗数 μ",
               f2_title="φ（G$_2$ 3 形式）に実単位 $e_0$ の成分を少し足すと、八元数の積表の近くへ流れる",
               f2_x="ステップ τ", f2_y="八元数の積表の周期 2 軌道への距離"),
    "en": dict(f1_title="The two strongest full-space modes lie in the unit-element directions $v_a\\delta_{bc}$",
               f1_y="share in unit-element span", top="largest |μ| mode", sec="second mode",
               f1_note="numbers above bars: multiplier μ",
               f2_title="Adding a small $e_0$ part to φ (G$_2$ 3-form) flows toward the octonion table",
               f2_x="step τ", f2_y="distance to octonion period-2 orbit"),
}


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def fig1(lang):
    t = T[lang]
    fig, ax = plt.subplots(figsize=(9.0, 4.4))
    x = np.arange(len(ALG))
    w = 0.36
    for off, data, col, lab in ((-w / 2 - 0.01, TOP, C1, t["top"]), (w / 2 + 0.01, SEC, C2, t["sec"])):
        vals = [d[1] for d in data]
        ax.bar(x + off, vals, w, color=col, label=lab, edgecolor="white", linewidth=1.0)
        for xi, (m, v) in zip(x + off, data):
            ax.text(xi, v + 0.015, m, ha="center", va="bottom", fontsize=8.5, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(ALG, color=INK)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel(t["f1_y"], color=INK)
    ax.set_title(t["f1_title"], fontsize=11, color=INK)
    style(ax)
    ax.legend(frameon=False, loc="lower left", fontsize=9)
    ax.text(1.0, -0.16, t["f1_note"], transform=ax.transAxes, ha="right", fontsize=8.5, color=INK2)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rapidD_unit_element_share_{lang}.png", dpi=200)
    plt.close(fig)


def series():
    O = cd_table(8)
    phi8 = np.zeros((8, 8, 8))
    phi8[1:, 1:, 1:] = g2_phi()
    unit = O - phi8
    TO = op_tri(O)
    out = {}
    for eps in (1e-3, 1e-1, 0.5):
        T_ = phi8 / np.linalg.norm(phi8) + eps * unit / np.linalg.norm(unit)
        T_ /= np.linalg.norm(T_)
        d = []
        for _ in range(3200):
            P = op_tri(T_)
            T_ = P / np.linalg.norm(P)
            d.append(min(proj_dist(T_, O), proj_dist(T_, TO)))
        out[eps] = np.array(d)
    return out


def fig2(lang, data):
    t = T[lang]
    fig, ax = plt.subplots(figsize=(9.0, 4.4))
    steps = np.arange(1, 3201)
    for (eps, d), col in zip(data.items(), (C1, C2, C3)):
        ax.plot(steps, d, color=col, lw=2, label=f"ε = {eps:g}")
        ax.text(3300, d[-1], f"ε = {eps:g}", color=INK, fontsize=9, va="center")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1, 7000)
    ax.set_xlabel(t["f2_x"], color=INK)
    ax.set_ylabel(t["f2_y"], color=INK)
    ax.set_title(t["f2_title"], fontsize=11, color=INK)
    style(ax)
    ax.legend(frameon=False, loc="upper right", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rapidD_phi_to_octonion_{lang}.png", dpi=200)
    plt.close(fig)


def main():
    data = series()
    for lang in ("ja", "en"):
        fig1(lang)
        fig2(lang, data)
    print("saved 4 figures")


if __name__ == "__main__":
    main()
