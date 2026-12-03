#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Plot 6 publication-quality figures (JA + EN = 12 PNGs) for Rapid Report J
from structured data in results/rapidJ_data/.

Usage: /usr/bin/python3 plot_rapidJ_figures_v0.py
"""
import csv
import json
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "results" / "rapidJ_data"
OUT = HERE / "results"

# Fonts: Hiragino Sans for JA on macOS, DejaVu Sans for EN
plt.rcParams["axes.unicode_minus"] = False


def set_style(lang):
    if lang == "ja":
        plt.rcParams["font.family"] = ["Hiragino Sans", "Hiragino Kaku Gothic ProN", "DejaVu Sans"]
    else:
        plt.rcParams["font.family"] = ["DejaVu Sans"]
    plt.rcParams["font.size"] = 10
    plt.rcParams["axes.titlesize"] = 11.5
    plt.rcParams["axes.labelsize"] = 10.5
    plt.rcParams["legend.fontsize"] = 8.8
    plt.rcParams["figure.dpi"] = 180


def load_csv(name):
    with (DATA / name).open("r", encoding="utf-8") as fp:
        return list(csv.DictReader(fp))


# ---------------------------------------------------------------------------
# Fig 1: General Casimir Representation Selection Theorem (4 groups, 8 reps)
# ---------------------------------------------------------------------------
def plot_fig1(lang):
    set_style(lang)
    rows = load_csv("fig1_casimir_selection.csv")
    names = [r["name"] for r in rows]
    c3_meas = [float(r["c3_meas"]) for r in rows]
    c3_pred = [float(r["c3_pred"]) for r in rows]
    colors = ["#1f77b4" if v > 0 else "#d62728" for v in c3_meas]

    fig, ax = plt.subplots(figsize=(7.6, 4.3))
    x = np.arange(len(names))
    bars = ax.bar(x, c3_meas, width=0.58, color=colors, alpha=0.85, edgecolor="#222222", linewidth=0.8,
                  label=("直接 Tri 実測値" if lang == "ja" else "Direct Tri measurement"))
    ax.scatter(x, c3_pred, color="#111111", marker="D", s=42, zorder=5,
               label=(r"理論 $\frac{1}{2}(C_2(\mathrm{adj})-2C_2(R))$" if lang == "ja"
                      else r"Theory $\frac{1}{2}(C_2(\mathrm{adj})-2C_2(R))$"))
    ax.axhline(0.0, color="#222222", linewidth=1.1, linestyle="-")
    ax.axhspan(0.0, 0.58, color="#1f77b4", alpha=0.07)
    ax.axhspan(-2.35, 0.0, color="#d62728", alpha=0.05)

    for xi, val in zip(x, c3_meas):
        va = "bottom" if val > 0 else "top"
        dy = 0.035 if val > 0 else -0.045
        ax.text(xi, val + dy, f"{val:+.3f}", ha="center", va=va, fontsize=8.5, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=20, ha="right")
    ax.set_ylim(-2.35, 0.58)
    ax.set_ylabel(r"自己 3 次係数 $c_3(R)$" if lang == "ja" else r"Self-cubic coefficient $c_3(R)$")
    ax.set_title(
        "図1：一般 Casimir 表現選択定理（4群8表現；最大誤差 $2.22\\times 10^{-15}$）"
        if lang == "ja" else
        "Fig. 1: General Casimir Selection Theorem (4 Groups, 8 Reps; max err $2.22\\times 10^{-15}$)"
    )
    ax.text(0.02, 0.92,
            "自己強化領域 $c_3 > 0$（複素表現は $SU(N)$ 基本表現のみ）" if lang == "ja"
            else "Self-reinforcing $c_3 > 0$ (complex irreps: $SU(N)$ fund. only)",
            transform=ax.transAxes, fontsize=8.8, color="#1f4e79", fontweight="bold")
    ax.text(0.02, 0.03,
            "反強化領域 $c_3 < 0$（$SU(5)\\,\\mathbf{10},\\; SO(10)\\,\\mathbf{16}$ を含む）" if lang == "ja"
            else "Self-damping $c_3 < 0$ (includes $SU(5)\\,\\mathbf{10}$ and $SO(10)\\,\\mathbf{16}$)",
            transform=ax.transAxes, fontsize=8.8, color="#8b1a1a", fontweight="bold")
    ax.grid(axis="y", alpha=0.3, linestyle="--")
    ax.legend(loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(OUT / f"fig_rapidJ_1_{lang}.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 2: 114D E8-type 4-var 7 symmetry-distinct fixed points (norm shares & lambda)
# ---------------------------------------------------------------------------
def plot_fig2(lang):
    set_style(lang)
    rows = load_csv("fig2_114d_fixed_points.csv")
    if lang == "ja":
        short_labels = [
            "FP1: h≠0 反ヤコビ共存", "FP2: h≠0 ヤコビ共存(E8型)",
            "FP3: 純5 反ヤコビ結晶", "FP4: 純10 反ヤコビ結晶",
            "FP5: 5-10 分水嶺鞍点", "FP6: 5-10 ヤコビ鞍点", "FP7: 純su(5) ヤコビ",
        ]
    else:
        short_labels = [
            "FP1: h!=0 Anti-Jacobi", "FP2: h!=0 Jacobi (E8-type)",
            "FP3: Pure-5 Anti-Jacobi", "FP4: Pure-10 Anti-Jacobi",
            "FP5: 5-10 Separatrix", "FP6: 5-10 Jacobi Saddle", "FP7: Pure su(5) Jacobi",
        ]
    y = np.arange(len(rows))
    sa = np.array([float(r["share_a"]) for r in rows])
    s5 = np.array([float(r["share_5"]) for r in rows])
    s10 = np.array([float(r["share_10"]) for r in rows])
    sh = np.array([float(r["share_h"]) for r in rows])
    lams = np.array([float(r["lambda"]) for r in rows])
    e1 = np.array([float(r["eig1"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 4.4), gridspec_kw={"width_ratios": [1.35, 1.0]}, sharey=True)
    ax1.barh(y, sa, color="#4e79a7", label=r"$\mathfrak{su}(5)$ ($a$)")
    ax1.barh(y, s5, left=sa, color="#59a14f", label=r"$\mathbf{5}\oplus\bar{\mathbf{5}}$ ($y_5$)")
    ax1.barh(y, s10, left=sa + s5, color="#f28e2b", label=r"$\mathbf{10}\oplus\overline{\mathbf{10}}$ ($y_{10}$)")
    ax1.barh(y, sh, left=sa + s5 + s10, color="#b07aa1", label=r"$T_{\mathrm{yuk}}$ ($h$)")
    ax1.set_yticks(y)
    ax1.set_yticklabels(short_labels, fontsize=9.2)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 1.0)
    ax1.set_xlabel("ノルム二乗配分" if lang == "ja" else "Squared-norm share")
    ax1.set_title("(a) 4 成分ノルム配分" if lang == "ja" else "(a) 4-Component Norm Shares")
    ax1.grid(axis="x", alpha=0.3, linestyle="--")

    # Panel (b): signed log10(|lambda|) * sign(lambda) or linear bar with annotation
    lam_cols = ["#1f77b4" if l > 0 else "#d62728" for l in lams]
    ax2.barh(y, lams * 1e3, color=lam_cols, alpha=0.85, edgecolor="#222222", linewidth=0.7)
    ax2.axvline(0.0, color="#222222", linewidth=1.0)
    ax2.set_xlim(-25, 20.5)
    ax2.set_xlabel(r"固有値 $\lambda \times 10^3$" if lang == "ja" else r"Eigenvalue $\lambda \times 10^3$")
    ax2.set_title("(b) 固有値 $\\lambda$ と安定性" if lang == "ja" else "(b) Eigenvalue $\\lambda$ & Stability")
    for yi, l, eigmax in zip(y, lams, e1):
        tag = ("安定" if lang == "ja" else "Stable") if (l > 0 and eigmax < 1e-3) else ("鞍点" if lang == "ja" else "Saddle")
        if yi == 6:
            tag = "ヤコビ" if lang == "ja" else "Jacobi"
        txt = f"{l*1e3:+.2f} ({tag})"
        xpos = l * 1e3 + 0.5 if l >= 0 else l * 1e3 + 0.5
        if l * 1e3 < -15:
            ax2.text(l * 1e3 + 0.8, yi, txt, va="center", ha="left", fontsize=8.2, color="white", fontweight="bold")
        else:
            ax2.text(max(l * 1e3, 0) + 0.5, yi, txt, va="center", ha="left", fontsize=8.2, color="#222222")
    ax2.grid(axis="x", alpha=0.3, linestyle="--")

    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.01), ncol=4, framealpha=0.95)
    fig.suptitle(
        "図2：114D $E_8$ 型 4 変数厳密閉包（誤差 $2.92\\times 10^{-16}$）の全 7 対称性非等価不動点"
        if lang == "ja" else
        "Fig. 2: All 7 Symmetry-Distinct Fixed Points on the 114D $E_8$-Type 4-Var Slice (err $2.92\\times 10^{-16}$)",
        fontsize=11.5, y=0.98
    )
    fig.tight_layout(rect=[0, 0.11, 1, 0.93])
    fig.savefig(OUT / f"fig_rapidJ_2_{lang}.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 3: (a) 2-root algebraic obstruction, (b) 3-gen plateau trajectories
# ---------------------------------------------------------------------------
def plot_fig3(lang):
    set_style(lang)
    r3a = load_csv("fig3a_2root_obstruction.csv")
    r3b = load_csv("fig3b_3gen_plateau_trajectories.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.2))
    # Panel (a)
    for sec, col in [("SU(5) 10", "#1f77b4"), ("SO(10) 16", "#d62728")]:
        sub = [x for x in r3a if x["sector"] == sec]
        rr = np.array([float(x["r"]) for x in sub])
        lhs = np.array([float(x["lhs_matter"]) for x in sub])
        rhs = np.array([float(x["rhs_gauge"]) for x in sub])
        ax1.plot(rr, rhs, color=col, linestyle="-", linewidth=2.0,
                 label=f"{sec} " + ("右辺(ゲージ)" if lang == "ja" else "RHS (gauge)"))
        ax1.plot(rr, lhs, color=col, linestyle="--", linewidth=1.8,
                 label=f"{sec} " + ("左辺(物質)" if lang == "ja" else "LHS (matter)"))
        ax1.fill_between(rr, lhs, rhs, color=col, alpha=0.10)
    ax1.set_ylim(0, 14)
    ax1.set_xlabel(r"$r = y_+ / |a|$")
    ax1.set_ylabel(r"無次元固有値 $\lambda / |a|^2$" if lang == "ja" else r"Dimensionless eigenvalue $\lambda / |a|^2$")
    ax1.set_title("(a) 2 正根 $(y_+,y_-,0)$ 整合条件の不成立" if lang == "ja" else "(a) Algebraic Obstruction to $(y_+,y_-,0)$")
    ax1.text(0.04, 0.86,
             "常に 右辺 > 左辺（交点なし）\n最小ギャップ: 0.482 (10), 0.996 (16)" if lang == "ja"
             else "Always RHS > LHS (no crossing)\nMin gap: 0.482 (10), 0.996 (16)",
             transform=ax1.transAxes, fontsize=8.4, bbox=dict(boxstyle="round", facecolor="white", alpha=0.88))
    ax1.grid(alpha=0.3, linestyle="--")
    ax1.legend(loc="upper left", bbox_to_anchor=(0.0, 0.72), fontsize=8.0, framealpha=0.9)

    # Panel (b)
    n = np.array([int(x["n"]) for x in r3b])
    ax2.semilogy(n, [max(float(x["y21_5"]), 1e-32) for x in r3b], color="#2ca02c", lw=1.9,
                 label=r"$SU(5)\,\mathbf{5}$ ($y_2/y_1$)")
    ax2.semilogy(n, [max(float(x["y31_5"]), 1e-32) for x in r3b], color="#2ca02c", lw=1.4, ls="--",
                 label=r"$SU(5)\,\mathbf{5}$ ($y_3/y_1$)")
    ax2.semilogy(n, [max(float(x["y21_10"]), 1e-32) for x in r3b], color="#1f77b4", lw=2.1,
                 label=r"$SU(5)\,\mathbf{10}$ ($y_2/y_1$)")
    ax2.semilogy(n, [max(float(x["y31_10"]), 1e-32) for x in r3b], color="#1f77b4", lw=1.5, ls="--",
                 label=r"$SU(5)\,\mathbf{10}$ ($y_3/y_1$)")
    ax2.semilogy(n, [max(float(x["y21_16"]), 1e-32) for x in r3b], color="#d62728", lw=1.7, ls=":",
                 label=r"$SO(10)\,\mathbf{16}$ ($y_2/y_1$)")
    ax2.set_xlim(0, 500)
    ax2.set_ylim(1e-26, 2.0)
    ax2.set_xlabel("反復段数 $n$ ($\\kappa=0.15$)" if lang == "ja" else "Iteration step $n$ ($\\kappa=0.15$)")
    ax2.set_ylabel(r"世代比 $y_2/y_1,\; y_3/y_1$" if lang == "ja" else r"Generation ratios $y_2/y_1,\; y_3/y_1$")
    ax2.set_title("(b) $c_3<0$ の 2-deg 準停止プラトーと急峻スプレッド" if lang == "ja"
                  else "(b) 2-deg Quasi-Plateau & Steep Spread for $c_3<0$")
    ax2.annotate("2-deg 準停止\n(固有値 +1.073)" if lang == "ja" else "2-deg plateau\n(eig +1.073)",
                 xy=(210, 0.96), xytext=(255, 1e-4),
                 arrowprops=dict(arrowstyle="->", color="#1f77b4"), fontsize=8.3, color="#1f77b4", fontweight="bold")
    ax2.grid(alpha=0.3, linestyle="--")
    ax2.legend(loc="lower left", fontsize=7.8, framealpha=0.92)

    fig.suptitle(
        "図3：単一セクター有限比アトラクタの不存在証明と $c_3 < 0$ 表現の 2 段階階層構造"
        if lang == "ja" else
        "Fig. 3: Non-Existence of Single-Sector Finite-Ratio Attractors & Two-Stage Hierarchy for $c_3 < 0$",
        fontsize=11.3, y=0.98
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT / f"fig_rapidJ_3_{lang}.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 4: 114D Pure-10 SM breaking at n=15 (e^c instant freeze, Q decay freeze, u^c evolve)
# ---------------------------------------------------------------------------
def plot_fig4(lang):
    set_style(lang)
    rows = load_csv("fig4_114d_pure10_sm_breaking.csv")
    n = np.array([int(r["n"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 4.1))
    ax1.semilogy(n, [float(r["ec_y21"]) for r in rows], color="#9467bd", lw=2.2,
                 label=r"$e^c(\mathbf{1},\mathbf{1})_{+1}$ (瞬間凍結)" if lang == "ja" else r"$e^c(\mathbf{1},\mathbf{1})_{+1}$ (frozen)")
    ax1.semilogy(n, [float(r["Q_y21"]) for r in rows], color="#ff7f0e", lw=2.1,
                 label=r"$Q(\mathbf{3},\mathbf{2})_{+1/6}$ (減衰凍結)" if lang == "ja" else r"$Q(\mathbf{3},\mathbf{2})_{+1/6}$ (decay-frozen)")
    ax1.semilogy(n, [float(r["uc_y21"]) for r in rows], color="#1f77b4", lw=2.2,
                 label=r"$u^c(\bar{\mathbf{3}},\mathbf{1})_{-2/3}$ (単独進化)" if lang == "ja" else r"$u^c(\bar{\mathbf{3}},\mathbf{1})_{-2/3}$ (evolving)")
    ax1.axvline(15.5, color="#333333", ls="--", lw=1.3)
    ax1.text(16.5, 0.12, "SM 破れ\n($X,Y=0$)" if lang == "ja" else "SM breaking\n($X,Y=0$)", fontsize=8.4)
    ax1.set_xlabel("反復段数 $n$" if lang == "ja" else "Iteration step $n$")
    ax1.set_ylabel(r"第 2/第 1 世代比 $y_2 / y_1$" if lang == "ja" else r"2nd/1st generation ratio $y_2 / y_1$")
    ax1.set_title("(a) 3 セクターの世代比分岐" if lang == "ja" else "(a) Generation-Ratio Branching")
    ax1.grid(alpha=0.3, linestyle="--")
    ax1.legend(loc="lower left", fontsize=8.5, framealpha=0.92)

    ax2.plot(n, [float(r["nuc"]) for r in rows], color="#1f77b4", lw=2.1, label=r"$\|Y_{u^c}\|$")
    ax2.plot(n, [float(r["nQ"]) for r in rows], color="#ff7f0e", lw=2.0, label=r"$\|Y_Q\|$")
    ax2.plot(n, [float(r["nec"]) for r in rows], color="#9467bd", lw=2.0, label=r"$\|Y_{e^c}\|$")
    ax2.plot(n, [abs(float(r["a3"])) for r in rows], color="#2ca02c", lw=1.6, ls="--", label=r"$|a_3|$ ($SU(3)_C$)")
    ax2.plot(n, [abs(float(r["a2"])) for r in rows], color="#d62728", lw=1.6, ls=":", label=r"$|a_2|$ ($SU(2)_L$)")
    ax2.axvline(15.5, color="#333333", ls="--", lw=1.3)
    ax2.set_xlabel("反復段数 $n$" if lang == "ja" else "Iteration step $n$")
    ax2.set_ylabel("セクターノルム・ゲージ振幅" if lang == "ja" else "Sector norm / gauge amplitude")
    ax2.set_title("(b) ノルム競合と $SU(2)_L$ 減衰" if lang == "ja" else "(b) Norm Competition & $SU(2)_L$ Decay")
    ax2.grid(alpha=0.3, linestyle="--")
    ax2.legend(loc="upper right", fontsize=8.2, framealpha=0.92)

    fig.suptitle(
        "図4：114D 純 $\\mathbf{10}$ 表現結晶における $SU(5)\\to G_{\\mathrm{SM}}$ 破れ分岐（$e^c$ 瞬間凍結・$Q$ 減衰凍結・$u^c$ 単独進化）"
        if lang == "ja" else
        "Fig. 4: $SU(5)\\to G_{\\mathrm{SM}}$ Branching in the 114D Pure-$\\mathbf{10}$ Crystal ($e^c$ Frozen, $Q$ Decay-Frozen, $u^c$ Evolving)",
        fontsize=10.8, y=0.98
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT / f"fig_rapidJ_4_{lang}.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 5: Full 114D (5 + 10 + T_yuk): Competition Freeze (no-break control) vs SM-Breaking Freeze
# ---------------------------------------------------------------------------
def plot_fig5(lang):
    set_style(lang)
    rows = load_csv("fig5_114d_full_sm_breaking_ckm.csv")
    rows_c = load_csv("fig5_114d_control_nobreak.csv")
    n = np.array([int(r["n"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.8, 4.3))
    if lang == "ja":
        ax1.semilogy(n, [float(r["ec_y21"]) for r in rows], color="#9467bd", lw=1.9, label=r"$e^c$ 破れあり (0.601)")
        ax1.semilogy(n, [float(r["Q_y21"]) for r in rows], color="#ff7f0e", lw=1.9, label=r"$Q, u^c$ 破れあり (0.576/0.572)")
        ax1.semilogy(n, [float(r["Q_y21"]) for r in rows_c], color="#222222", lw=1.8, ls=":", label=r"$\mathbf{10}$ 破れなし対照 (0.567)")
        ax1.semilogy(n, [float(r["L_y21"]) for r in rows], color="#2ca02c", lw=2.3, label=r"$L$ 破れあり (凍結: 0.0512)")
        ax1.semilogy(n, [float(r["L_y21"]) for r in rows_c], color="#2ca02c", lw=1.8, ls="--", label=r"$L$ 破れなし対照 (1.88e-4)")
        ax1.semilogy(n, [float(r["dc_y21"]) for r in rows], color="#d62728", lw=2.2, label=r"$d^c$ 破れあり (唯一 $c_3>0$ 進化)")
    else:
        ax1.semilogy(n, [float(r["ec_y21"]) for r in rows], color="#9467bd", lw=1.9, label=r"$e^c$ broken (0.601)")
        ax1.semilogy(n, [float(r["Q_y21"]) for r in rows], color="#ff7f0e", lw=1.9, label=r"$Q, u^c$ broken (0.576/0.572)")
        ax1.semilogy(n, [float(r["Q_y21"]) for r in rows_c], color="#222222", lw=1.8, ls=":", label=r"$\mathbf{10}$ no-break ctrl (0.567)")
        ax1.semilogy(n, [float(r["L_y21"]) for r in rows], color="#2ca02c", lw=2.3, label=r"$L$ broken (frozen: 0.0512)")
        ax1.semilogy(n, [float(r["L_y21"]) for r in rows_c], color="#2ca02c", lw=1.8, ls="--", label=r"$L$ no-break ctrl (1.88e-4)")
        ax1.semilogy(n, [float(r["dc_y21"]) for r in rows], color="#d62728", lw=2.2, label=r"$d^c$ broken (sole $c_3>0$)")
    ax1.legend(loc="lower left", fontsize=7.6, framealpha=0.93)
    ax1.axvline(10.5, color="#333333", ls="--", lw=1.2)
    ax1.text(11.3, 0.16, "SM 破れ\n($X,Y=0$)\n→ $L$ のみ分岐" if lang == "ja" else "SM breaking\n($X,Y=0$)\n→ only $L$ splits", fontsize=8.0)
    ax1.set_xlabel("反復段数 $n$" if lang == "ja" else "Iteration step $n$")
    ax1.set_ylabel(r"第 2/第 1 世代比 $y_2 / y_1$" if lang == "ja" else r"2nd/1st generation ratio $y_2 / y_1$")
    ax1.set_title("(a) 破れあり vs 破れなし対照（$L$ のみ破れ依存）" if lang == "ja"
                  else "(a) Broken vs. No-Break Control (Only $L$ Splits)")
    ax1.grid(alpha=0.3, linestyle="--")

    # Panel (b): CKM angle (break vs no-break identical) & norms |h|, ||Y10|| decaying to 0
    ax2_r = ax2.twinx()
    l1, = ax2.plot(n, [float(r["ckm12_deg"]) for r in rows], color="#1f77b4", lw=2.4,
                   label=r"CKM $\theta_{12}$ 破れあり ($19.4829^\circ$)" if lang == "ja" else r"CKM $\theta_{12}$ broken ($19.4829^\circ$)")
    l2, = ax2.plot(n, [float(r["ckm12_deg"]) for r in rows_c], color="#111111", lw=1.7, ls=":",
                   label=r"CKM $\theta_{12}$ 破れなし対照 (一致)" if lang == "ja" else r"CKM $\theta_{12}$ no-break ctrl (identical)")
    l3, = ax2_r.plot(n, [float(r["h_norm"]) for r in rows_c], color="#8c564b", lw=1.7, ls="--",
                     label=r"$|h|$ ノルム (対照, $\to 0$)" if lang == "ja" else r"$|h|$ norm (ctrl, $\to 0$)")
    l4, = ax2_r.plot(n, [float(r["nQ"]) for r in rows_c], color="#ff7f0e", lw=1.7, ls="-.",
                     label=r"$\|Y_{10}\|$ ノルム (対照, $\to 0$)" if lang == "ja" else r"$\|Y_{10}\|$ norm (ctrl, $\to 0$)")
    ax2.axvline(10.5, color="#333333", ls="--", lw=1.2)
    ax2.set_ylim(19.35, 19.60)
    ax2_r.set_ylim(-0.005, 0.21)
    ax2.set_xlabel("反復段数 $n$" if lang == "ja" else "Iteration step $n$")
    ax2.set_ylabel(r"CKM 混合角 $\theta_{12}$ (deg)" if lang == "ja" else r"CKM mixing angle $\theta_{12}$ (deg)", color="#1f77b4")
    ax2_r.set_ylabel(r"振幅ノルム $|h|,\; \|Y_{10}\|$" if lang == "ja" else r"Amplitude norms $|h|,\; \|Y_{10}\|$", color="#8c564b")
    ax2.set_title("(b) 破れ前からの競合減衰による CKM 内部凍結" if lang == "ja"
                  else "(b) Internal CKM Freeze via Competition Decay")
    ax2.grid(alpha=0.3, linestyle="--")
    ax2.legend([l1, l2, l3, l4], [x.get_label() for x in (l1, l2, l3, l4)], loc="center right", fontsize=7.6, framealpha=0.93)

    fig.suptitle(
        "図5：フル 114D（$\\mathbf{5}+\\mathbf{10}+T_{\\mathrm{yuk}}$）破れあり vs 破れなし対照：競合による $\\mathbf{10}$・CKM 内部凍結と SM 破れによる $L$ 凍結"
        if lang == "ja" else
        "Fig. 5: Full 114D Broken vs. No-Break Control: Competition Freeze of $\\mathbf{10}$/CKM and SM-Breaking Freeze of $L$",
        fontsize=10.2, y=0.98
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT / f"fig_rapidJ_5_{lang}.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 6: 122D su(3)_F 7-var closure: bifundamental Casimir suppression & Jacobi saddle
# ---------------------------------------------------------------------------
def plot_fig6(lang):
    set_style(lang)
    d = json.loads((DATA / "fig6_122d_su3f_summary.json").read_text(encoding="utf-8"))
    fp = d["jacobi_h_nonzero_fp"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.1))
    # Panel (a): Norm shares of 122D 7-component Jacobi coexistence saddle
    names_short = ["aG\n(su5)", "aF\n(su3F)", "y5\n(su5-5)", "y10\n(su5-10)", "z5\n(F-5)", "z10\n(F-10)", "h\n(T_yuk)"]
    shares = fp["shares"]
    cols = ["#4e79a7", "#76b7b2", "#59a14f", "#f28e2b", "#edc948", "#e15759", "#b07aa1"]
    x = np.arange(7)
    ax1.bar(x, shares, color=cols, edgecolor="#222222", linewidth=0.75)
    for xi, sv in zip(x, shares):
        ax1.text(xi, sv + 0.012, f"{sv*100:.1f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(names_short, fontsize=8.5)
    ax1.set_ylim(0, 0.55)
    ax1.set_ylabel("ノルム二乗配分" if lang == "ja" else "Squared-norm share")
    ax1.set_title("(a) 122D 7 成分共存ヤコビ鞍点 ($\\lambda=-1.98\\times 10^{-3}$)" if lang == "ja"
                  else "(a) 122D 7-Component Jacobi Saddle ($\\lambda=-1.98\\times 10^{-3}$)")
    ax1.grid(axis="y", alpha=0.3, linestyle="--")

    # Panel (b): Bifundamental cross-suppression coefficients (all negative = -C2)
    b_labels = [
        r"$y_5 z_5^2$" + "\n" + r"($-C_2(\mathbf{3}_F)$)",
        r"$y_{10} z_{10}^2$" + "\n" + r"($-C_2(\mathbf{3}_F)$)",
        r"$z_5 y_5^2$" + "\n" + r"($-C_2(\mathbf{5}_G)$)",
        r"$z_{10} y_{10}^2$" + "\n" + r"($-C_2(\mathbf{10}_G)$)",
    ]
    b_vals = [d["bifund_coeffs"][k] for k in ("y5_z5^2", "y10_z10^2", "z5_y5^2", "z10_y10^2")]
    xb = np.arange(4)
    ax2.bar(xb, b_vals, width=0.55, color="#d62728", alpha=0.82, edgecolor="#222222", linewidth=0.8)
    ax2.axhline(0.0, color="#222222", lw=1.0)
    for xi, bv in zip(xb, b_vals):
        ax2.text(xi, bv - 0.14, f"{bv:.3f}", ha="center", va="top", fontsize=8.8, fontweight="bold", color="#8b1a1a")
    ax2.set_xticks(xb)
    ax2.set_xticklabels(b_labels, fontsize=8.8)
    ax2.set_ylim(-4.3, 0.35)
    ax2.set_ylabel("双表現交差項係数" if lang == "ja" else "Bifundamental cross-term coeff.")
    ax2.set_title("(b) 双表現 Casimir 相互抑制（すべて負）" if lang == "ja"
                  else "(b) Bifundamental Casimir Suppression (All Negative)")
    ax2.text(0.04, 0.10,
             "122D 閉包漏れ: $1.52\\times 10^{-15}$\n多項式誤差: $2.60\\times 10^{-16}$\n接空間実部: $[-5.15, +2.14]$ (鞍点)"
             if lang == "ja" else
             "122D closure leak: $1.52\\times 10^{-15}$\nPoly rel. err: $2.60\\times 10^{-16}$\nTangent Re(eigs): $[-5.15, +2.14]$ (Saddle)",
             transform=ax2.transAxes, fontsize=8.2, bbox=dict(boxstyle="round", facecolor="white", alpha=0.9))
    ax2.grid(axis="y", alpha=0.3, linestyle="--")

    fig.suptitle(
        "図6：122D 世代ゲージ $\\mathfrak{su}(3)_F$ 拡張の厳密 7 変数閉包と双表現 Casimir 相互抑制則"
        if lang == "ja" else
        "Fig. 6: 122D $\\mathfrak{su}(3)_F$ Exact 7-Var Closure & Bifundamental Casimir Mutual Suppression",
        fontsize=11.0, y=0.98
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT / f"fig_rapidJ_6_{lang}.png", dpi=180)
    plt.close(fig)


def main():
    for lang in ("ja", "en"):
        plot_fig1(lang)
        plot_fig2(lang)
        plot_fig3(lang)
        plot_fig4(lang)
        plot_fig5(lang)
        plot_fig6(lang)
    print("Generated all 12 figures (fig_rapidJ_{1..6}_{ja,en}.png) successfully.")


if __name__ == "__main__":
    main()
