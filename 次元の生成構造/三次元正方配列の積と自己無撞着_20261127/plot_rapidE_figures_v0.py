#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 E の図（3 枚 × 日英 = 6 枚）。
図 1：φ（G2 3 形式）＋ε·(e0 を含む成分) から純粋 Tri で 10^7 ステップ反復したときの、八元数の積表の
      周期 2 軌道への距離（値は results/cmp_ops_phi_to_octonion_flow_E_v0.txt の V5 3 次写像の記録）と、
      厳密な漸近形 (√42/32) τ^(-1/2)。
図 2：G2 不変部分空間 V5 の中立面上、O のまわりの円（72 方向）から 4×10^5 ステップ反復した終点の、
      O への距離と族 {O_s} への距離（実測と、τ=100 の値からの τ^(-1/2) 則の予測）、および着地点の s
      （値は results/cmp_ops_phi_to_octonion_family_E_v0.txt）。
図 3：同じ流れ（ε = 0.1）に G2 を破る微小な揺らぎ η·P（P = sin(1+i+2j+3k) を V5 の外へ射影、単位ノルム）を
      足したときの距離（このスクリプト内で計算し直す）。
乱数なし。
"""
import os
import re

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cmp_ops_common_v0 import cd_table, op_tri, proj_dist
from cmp_ops_g2_phi_spectrum_v0 import g2_phi
from cmp_ops_phi_to_octonion_flow_E_v0 import basis_v5

plt.rcParams["font.family"] = ["Hiragino Sans", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
OUT = "results"
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#8e44ad"
INK, INK2, GRID = "#1f1f1f", "#5c5c5c", "#e3e3e3"

T = {
    "ja": dict(f1_title="φ からの流れは八元数の積表に τ$^{-1/2}$ で近づき続ける（有限ステップではロックしない）",
               f1_x="ステップ τ", f1_y="八元数の積表の周期 2 軌道への距離",
               f1_ref="厳密な漸近形 (√42/32) τ$^{-1/2}$",
               f2_title="G$_2$ を破る微小な揺らぎがあると、積表の近くで離れて $\\mathbb{R}$ 型（階数 1）の結晶へ落ちる",
               f2_x="ステップ τ", f2_y="八元数の積表の周期 2 軌道への距離",
               eta0="η = 0（G$_2$ 不変）",
               f3_title="族 {O$_s$} への距離は τ$^{-1/2}$ 則どおりに縮む（左）。着く点 O$_s$ は出発方向で決まる（右）",
               f3_x="出発方向の角度（度）", f3_yl="4×10$^5$ ステップ後の距離", f3_yr="着地点の s",
               f3_dO="O そのものへの距離", f3_dorb="族 {O$_s$} への距離（実測）",
               f3_pred="τ=100 の値からの τ$^{-1/2}$ 則の予測", f3_ref="(√42/32)/√τ"),
    "en": dict(f1_title="The flow from φ keeps approaching the octonion table as τ$^{-1/2}$ (no lock at finite τ)",
               f1_x="step τ", f1_y="distance to octonion period-2 orbit",
               f1_ref="exact asymptote (√42/32) τ$^{-1/2}$",
               f2_title="With a tiny G$_2$-breaking perturbation the flow leaves near O and falls to the rank-1 ($\\mathbb{R}$) crystal",
               f2_x="step τ", f2_y="distance to octonion period-2 orbit",
               eta0="η = 0 (G$_2$-invariant)",
               f3_title="The distance to the family {O$_s$} shrinks by the τ$^{-1/2}$ law (left); the landing O$_s$ depends on the start (right)",
               f3_x="start angle (deg)", f3_yl="distance after 4×10$^5$ steps", f3_yr="landing s",
               f3_dO="distance to O itself", f3_dorb="distance to family {O$_s$} (measured)",
               f3_pred="τ$^{-1/2}$-law prediction from τ = 100", f3_ref="(√42/32)/√τ"),
}


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def read_flow():
    txt = open(f"{OUT}/cmp_ops_phi_to_octonion_flow_E_v0.txt").read()
    red = txt.split("reduced V5 cubic map")[1]
    data = {}
    for block in re.split(r"\n  ε = ", red)[1:]:
        eps = float(block.split("\n")[0])
        pts = re.findall(r"τ =\s+(\d+): d = ([0-9.e+-]+)", block)
        data[eps] = np.array([(int(a), float(b)) for a, b in pts])
    return data


def series_break():
    O = cd_table(8)
    TO = op_tri(O)
    phi8 = np.zeros((8, 8, 8))
    phi8[1:, 1:, 1:] = g2_phi()
    unit = O - phi8
    i, j, k = np.indices((8, 8, 8))
    P = np.sin(1 + i + 2 * j + 3 * k)
    B = basis_v5()
    Pq = P - np.einsum("a,aijk->ijk", np.einsum("aijk,ijk->a", B, P), B)
    Pq /= np.linalg.norm(Pq)
    out = {}
    for eta in (0.0, 1e-14, 1e-10, 1e-6):
        T_ = phi8 / np.linalg.norm(phi8) + 0.1 * unit / np.linalg.norm(unit) + eta * Pq
        T_ /= np.linalg.norm(T_)
        d = []
        for _ in range(150):
            Pn = op_tri(T_)
            T_ = Pn / np.linalg.norm(Pn)
            d.append(min(proj_dist(T_, O), proj_dist(T_, TO)))
        out[eta] = np.array(d)
    return out


def fig1(lang, data):
    t = T[lang]
    fig, ax = plt.subplots(figsize=(9.0, 4.4))
    for (eps, arr), col in zip(sorted(data.items()), (C1, C2, C3)):
        ax.plot(arr[:, 0], arr[:, 1], "o-", color=col, lw=2, ms=4.5, label=f"ε = {eps:g}")
    tt = np.logspace(1, 7, 100)
    ax.plot(tt, np.sqrt(42) / 32 / np.sqrt(tt), "--", color=INK2, lw=1.2, label=t["f1_ref"])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(t["f1_x"], color=INK)
    ax.set_ylabel(t["f1_y"], color=INK)
    ax.set_title(t["f1_title"], fontsize=10.5, color=INK)
    style(ax)
    ax.legend(frameon=False, loc="lower left", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rapidE_power_law_{lang}.png", dpi=200)
    plt.close(fig)


def fig2(lang, data):
    t = T[lang]
    fig, ax = plt.subplots(figsize=(9.0, 4.4))
    steps = np.arange(1, 151)
    for (eta, d), col in zip(data.items(), (INK2, C1, C2, C4)):
        lab = t["eta0"] if eta == 0 else f"η = {eta:g}"
        ax.plot(steps, d, color=col, lw=2, label=lab)
    ax.set_yscale("log")
    ax.set_xlim(0, 150)
    ax.set_xlabel(t["f2_x"], color=INK)
    ax.set_ylabel(t["f2_y"], color=INK)
    ax.set_title(t["f2_title"], fontsize=10, color=INK)
    style(ax)
    ax.legend(frameon=False, loc="center right", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rapidE_g2_breaking_{lang}.png", dpi=200)
    plt.close(fig)


def read_ring():
    txt = open(f"{OUT}/cmp_ops_phi_to_octonion_family_E_v0.txt").read()
    rows = re.findall(r"angle\s+([0-9.]+)°: δ\(τ=100\) = ([0-9.e+-]+), predicted δ\(4e5\) = ([0-9.e+-]+); "
                      r"dist to O = ([0-9.e+-]+), dist to orbit \{O_s\} = ([0-9.e+-]+).*?s = x1/x2 = ([0-9.]+)", txt)
    # 列：角度, δ(100), 予測, O への距離, 族への距離, 着地点の s
    return np.array([[float(v) for v in r] for r in rows])


def fig3(lang, arr):
    t = T[lang]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 5.0))
    ax1.plot(arr[:, 0], arr[:, 3], "o-", color=C1, lw=1.5, ms=3.5, label=t["f3_dO"])
    ax1.plot(arr[:, 0], arr[:, 4], "o", color=C2, ms=4.0, label=t["f3_dorb"])
    ax1.plot(arr[:, 0], arr[:, 2], "-", color=C2, lw=1.0, alpha=0.8, label=t["f3_pred"])
    ax1.axhline(np.sqrt(42) / 32 / np.sqrt(4e5), color=INK2, ls="--", lw=1.0, label=t["f3_ref"])
    ax1.set_yscale("log")
    ax1.set_xlabel(t["f3_x"], color=INK)
    ax1.set_ylabel(t["f3_yl"], color=INK)
    ax1.set_xticks(range(0, 361, 60))
    style(ax1)
    ax1.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    ax2.plot(arr[:, 0], arr[:, 5], "o-", color=C3, lw=1.5, ms=3.5)
    ax2.axhline(1.0, color=INK2, ls=":", lw=1.0)
    ax2.set_xlabel(t["f3_x"], color=INK)
    ax2.set_ylabel(t["f3_yr"], color=INK)
    ax2.set_xticks(range(0, 361, 60))
    style(ax2)
    fig.suptitle(t["f3_title"], fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rapidE_ring_family_{lang}.png", dpi=200)
    plt.close(fig)


def main():
    d1 = read_flow()
    d2 = series_break()
    d3 = read_ring()
    assert len(d3) == 72, len(d3)
    for lang in ("ja", "en"):
        fig1(lang, d1)
        fig2(lang, d2)
        fig3(lang, d3)
    print("saved 6 figures")


if __name__ == "__main__":
    main()
