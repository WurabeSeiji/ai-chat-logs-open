#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 F の図（3 枚 × 日英 = 6 枚）生成スクリプト（乱数なし・完全決定論）。

生成ファイル（results/）：
  1. fig_rapidF_structure_{ja,en}.png       : 2 ブロック反ヤコビ構造 T(x,y) = x f_{h^3} + y T_{h∧V∧V} と統一見取り図
  2. fig_rapidF_universal_curve_{ja,en}.png : 普遍方程式 (11)-(12b) による λ 符号境界・実測点（G_2, E_8 3分解, su(2) j=3/2,5/2）と理論一致
  3. fig_rapidF_fibonacci_flat_{ja,en}.png  : 平坦グラム条件のフィボナッチ無限族 (N,k) = (2,1),(5,3),(13,8),(34,21) と λ_flat

数値はすべて保存済みログ（results/tri_loop_part14_*.txt）の実測値と普遍方程式 (11)-(18) に基づく。
使い方: python3 plot_rapidF_figures_v0.py
"""
import os
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

plt.rcParams["font.family"] = ["Hiragino Sans", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)

C_BLUE = "#257de0"
C_ORANGE = "#f47230"
C_GREEN = "#00b894"
C_RED = "#d63031"
C_PURPLE = "#6c5ce7"
C_GRAY = "#636e72"
INK = "#1f1f1f"
GRID = "#e3e3e3"


def solve_universal(d_h, h_v, d_v, I_V):
    C2 = d_h * I_V / d_v
    rts = np.roots([h_v / 2.0, -h_v / 2.0, h_v / 2.0 - C2, I_V / 2.0])
    real_rts = sorted([x.real for x in rts if abs(x.imag) < 1e-10])
    r = real_rts[0]
    n0, n1 = d_h * h_v, 3.0 * d_h * I_V
    nrm2 = n0 * r * r + n1
    lam = (-(h_v / 2.0) * r + (h_v / 2.0 - C2)) / nrm2
    r0 = 1.0 - 2.0 * C2 / h_v
    crit = h_v * (r0 ** 3) + I_V
    gh = (h_v * r * r + I_V) / nrm2
    gv = (2.0 * C2) / nrm2
    return r, lam, C2 / h_v, crit, gh / gv


# ==============================================================================
# 図 1：2 ブロック構造図（ヤコビ型 r>0 vs 反ヤコビ型 r<0、および統一見取り図）
# ==============================================================================
def make_fig1(lang: str):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.8), gridspec_kw={"width_ratios": [1.15, 1.0]})
    for ax in (ax1, ax2):
        ax.set_xlim(0, 10)
        ax.set_ylim(0, 10)
        ax.axis("off")

    if lang == "ja":
        fig.suptitle("図 1：2 ブロック完全反対称テンソル $T(x,y) = x\\,f_{\\mathfrak{h}^3} + y\\,T_{\\mathfrak{h}\\wedge V\\wedge V}$ の反ヤコビ構造と統一見取り図",
                     fontsize=11.5, fontweight="bold", color=INK, y=0.98)
        l_title = "(a) 2 ブロック分解と相対符号 $r = x/y$ の反転"
        r_title = "(b) 同一の 3 次方程式 (11) が統一する結晶族"
        box_h = "ブロック 1：$\\mathfrak{h}^3$（構造定数）\n係数 $x$，$\\|f\\|^2 = d_h h^\\vee$"
        box_v = "ブロック 2：$\\mathfrak{h}\\wedge V\\wedge V$（表現行列）\n係数 $y$，$\\|T_{\\mathfrak{h}VV}\\|^2 = 3 d_h I_V$"
        jac_txt = "ヤコビ型（通常のリー代数）：$r = x/y > 0$\n→ 構造定数と表現が同符号 → 固有値 $\\lambda < 0$"
        ant_txt = "反ヤコビ型（本速報の結晶）：$r = x/y < 0$\n→ 相対符号を反転 → 条件 (12b) 下で固有値 $\\lambda > 0$"
        eq_txt = "Tri 閉包方程式 (10)：\n$P_0 = -\\frac{h^\\vee}{2}x^3 - \\frac{I_V}{2}y^3$\n$P_1 = -\\frac{h^\\vee}{2}xy^2 + (\\frac{h^\\vee}{2} - C_2)y^3$"
        rows = [
            ("$G_2$ 3 形式 $\\varphi$", "$\\mathfrak{su}(2)\\oplus 1\\cdot\\mathbb{R}^4$", "$r=-1/2$", "$\\lambda=+1/14$", "平坦 (1.00)"),
            ("$E_7\\times SU(2)$ 結晶", "$\\mathfrak{su}(2)\\oplus 28\\cdot\\mathbb{R}^4$", "$r=-2.09$", "$\\lambda=+0.0084$", "2値 (24.5)"),
            ("$E_6\\times SU(3)$ 結晶", "$\\mathfrak{su}(3)\\oplus 27(\\mathbf{3}+\\bar{\\mathbf{3}})$", "$r=-1.78$", "$\\lambda=+0.0039$", "2値 (13.7)"),
            ("$SU(5)^2$ 結晶", "$\\mathfrak{su}(5)\\oplus 10(\\mathbf{5}+\\bar{\\mathbf{5}})$", "$r=-0.99$", "$\\lambda=+0.0031$", "2値 (3.11)"),
            ("54D 平坦結晶", "$\\mathfrak{su}(5)\\oplus 3(\\mathbf{5}+\\bar{\\mathbf{5}})$", "$r=-3/5$", "$\\lambda=+1/162$", "平坦 (1.00)"),
        ]
        col_hdr = ("結晶", "対 $(\\mathfrak{h}, V)$", "$r=x/y$", "固有値 $\\lambda$", "Gram 比")
    else:
        fig.suptitle("Fig. 1: Two-block anti-Jacobi structure $T(x,y) = x\\,f_{\\mathfrak{h}^3} + y\\,T_{\\mathfrak{h}\\wedge V\\wedge V}$ and unified crystal family",
                     fontsize=11.5, fontweight="bold", color=INK, y=0.98)
        l_title = "(a) Two-block decomposition and sign flip $r = x/y < 0$"
        r_title = "(b) Crystals unified by the single cubic Eq. (11)"
        box_h = "Block 1: $\\mathfrak{h}^3$ (structure constants)\ncoeff. $x$, $\\|f\\|^2 = d_h h^\\vee$"
        box_v = "Block 2: $\\mathfrak{h}\\wedge V\\wedge V$ (representation)\ncoeff. $y$, $\\|T_{\\mathfrak{h}VV}\\|^2 = 3 d_h I_V$"
        jac_txt = "Jacobi (Lie algebra): $r = x/y > 0$\n-> same relative sign -> eigenvalue $\\lambda < 0$"
        ant_txt = "Anti-Jacobi (this report): $r = x/y < 0$\n-> flipped relative sign -> $\\lambda > 0$ under Eq. (12b)"
        eq_txt = "Exact Tri closure Eq. (10):\n$P_0 = -\\frac{h^\\vee}{2}x^3 - \\frac{I_V}{2}y^3$\n$P_1 = -\\frac{h^\\vee}{2}xy^2 + (\\frac{h^\\vee}{2} - C_2)y^3$"
        rows = [
            ("$G_2$ 3-form $\\varphi$", "$\\mathfrak{su}(2)\\oplus 1\\cdot\\mathbb{R}^4$", "$r=-1/2$", "$\\lambda=+1/14$", "Flat (1.00)"),
            ("$E_7\\times SU(2)$", "$\\mathfrak{su}(2)\\oplus 28\\cdot\\mathbb{R}^4$", "$r=-2.09$", "$\\lambda=+0.0084$", "2-val (24.5)"),
            ("$E_6\\times SU(3)$", "$\\mathfrak{su}(3)\\oplus 27(\\mathbf{3}+\\bar{\\mathbf{3}})$", "$r=-1.78$", "$\\lambda=+0.0039$", "2-val (13.7)"),
            ("$SU(5)^2$", "$\\mathfrak{su}(5)\\oplus 10(\\mathbf{5}+\\bar{\\mathbf{5}})$", "$r=-0.99$", "$\\lambda=+0.0031$", "2-val (3.11)"),
            ("54D flat crystal", "$\\mathfrak{su}(5)\\oplus 3(\\mathbf{5}+\\bar{\\mathbf{5}})$", "$r=-3/5$", "$\\lambda=+1/162$", "Flat (1.00)"),
        ]
        col_hdr = ("Crystal", "Pair $(\\mathfrak{h}, V)$", "$r=x/y$", "Eigenvalue", "Gram ratio")

    ax1.text(0.2, 9.4, l_title, fontsize=10.5, fontweight="bold", color=INK)
    ax2.text(0.1, 9.4, r_title, fontsize=10.5, fontweight="bold", color=INK)

    # Left panel boxes
    ax1.add_patch(mpatches.FancyBboxPatch((0.3, 6.7), 4.2, 2.0, boxstyle="round,pad=0.15",
                                          fc="#eaf3fc", ec=C_BLUE, lw=1.6))
    ax1.text(2.4, 7.7, box_h, ha="center", va="center", fontsize=8.8, color=INK)

    ax1.add_patch(mpatches.FancyBboxPatch((5.3, 6.7), 4.4, 2.0, boxstyle="round,pad=0.15",
                                          fc="#fff1e8", ec=C_ORANGE, lw=1.6))
    ax1.text(7.5, 7.7, box_v, ha="center", va="center", fontsize=8.8, color=INK)

    ax1.text(4.9, 7.7, "+", ha="center", va="center", fontsize=16, fontweight="bold", color=INK)

    # Arrows down to Jacobi vs Anti-Jacobi
    ax1.annotate("", xy=(5.0, 5.75), xytext=(5.0, 6.55),
                 arrowprops=dict(arrowstyle="->", color=C_GRAY, lw=1.5))

    ax1.add_patch(mpatches.FancyBboxPatch((0.3, 3.85), 9.4, 1.7, boxstyle="round,pad=0.12",
                                          fc="#f5f6fa", ec=C_GRAY, lw=1.2, ls="--"))
    ax1.text(5.0, 4.7, jac_txt, ha="center", va="center", fontsize=8.8, color=C_GRAY)

    ax1.add_patch(mpatches.FancyBboxPatch((0.3, 1.85), 9.4, 1.75, boxstyle="round,pad=0.12",
                                          fc="#e6faf4", ec=C_GREEN, lw=1.8))
    ax1.text(5.0, 2.72, ant_txt, ha="center", va="center", fontsize=8.9, fontweight="bold", color="#006b54")

    ax1.add_patch(mpatches.FancyBboxPatch((1.0, 0.15), 8.0, 1.45, boxstyle="round,pad=0.10",
                                          fc="#fffdf0", ec="#c8a600", lw=1.1))
    ax1.text(5.0, 0.87, eq_txt, ha="center", va="center", fontsize=8.3, color=INK)

    # Right panel unified table-diagram
    xs = [0.1, 2.5, 5.65, 7.05, 8.65]
    y_top = 8.45
    ax2.add_patch(mpatches.Rectangle((0.0, y_top - 0.35), 10.0, 0.75, fc="#2d3436", ec="none"))
    for x, h in zip(xs, col_hdr):
        ax2.text(x + 0.08, y_top, h, va="center", fontsize=8.3, fontweight="bold", color="white")

    for i, row in enumerate(rows):
        y = 7.25 - i * 1.45
        is_flat = (i in (0, 4))
        fc = "#e6faf4" if is_flat else "#f7f9fc"
        ec = C_GREEN if is_flat else "#cfd8dc"
        ax2.add_patch(mpatches.FancyBboxPatch((0.05, y - 0.50), 9.9, 1.12, boxstyle="round,pad=0.05",
                                              fc=fc, ec=ec, lw=1.3 if is_flat else 0.9))
        for j, (x, val) in enumerate(zip(xs, row)):
            fw = "bold" if (j == 0 or (is_flat and j == 4)) else "normal"
            col = "#006b54" if (is_flat and j == 4) else INK
            ax2.text(x + 0.08, y + 0.05, val, va="center", fontsize=8.0, fontweight=fw, color=col)

    # Highlight k=1 -> k=28 link
    ax2.annotate("", xy=(0.02, 5.80), xytext=(0.02, 7.25),
                 arrowprops=dict(arrowstyle="<->", color=C_BLUE, lw=1.8, connectionstyle="arc3,rad=0.25"))
    note = "$k=1 \\leftrightarrow 28$（同じ $\\mathfrak{su}(2)$ 族）" if lang == "ja" else "$k=1 \\leftrightarrow 28$ (same $\\mathfrak{su}(2)$ family)"
    ax2.text(5.0, 0.35, note, ha="center", va="center", fontsize=8.5, color=C_BLUE, fontweight="bold")

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(OUT, f"fig_rapidF_structure_{lang}.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("saved", out)


# ==============================================================================
# 図 2：普遍方程式の曲線・正負境界 (12b) と全実測点の照合
# ==============================================================================
def make_fig2(lang: str):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7))

    # Left panel: dimensionless scaled eigenvalue lam * d_h as a function of C2 / h_v for fixed I_V / h_v
    # From Eqs. (11)-(12), dividing by h_v gives a dimensionless cubic in r depending ONLY on
    #   alpha = C_2 / h_v  and  beta = I_V / h_v :
    #     r^3 - r^2 + (1 - 2 alpha) r + beta = 0,
    #     lam * d_h = (-r + 1 - 2 alpha) / (2 (r^2 + 3 beta)).
    alphas = np.linspace(0.05, 4.6, 400)
    betas = [(0.5, C_GREEN, "$I_V/h^\\vee = 0.5$ ($G_2$)"),
             (2.0, C_BLUE, "$I_V/h^\\vee = 2.0$ ($SU(5)^2\\,\\mathbf{5}$)"),
             (5.0, C_ORANGE, "$I_V/h^\\vee = 5.0$ ($su(2)\\,j=3/2$)"),
             (14.0, C_PURPLE, "$I_V/h^\\vee = 14.0$ ($E_7\\times SU(2)$)")]

    for beta, col, lbl in betas:
        ys = []
        for al in alphas:
            rts = np.roots([1.0, -1.0, 1.0 - 2.0 * al, beta])
            r = sorted([x.real for x in rts if abs(x.imag) < 1e-10])[0]
            lam_sc = (-r + 1.0 - 2.0 * al) / (2.0 * (r * r + 3.0 * beta))
            ys.append(lam_sc)
        ax1.plot(alphas, ys, color=col, lw=1.8, label=lbl)

    ax1.axhline(0.0, color=INK, lw=1.1, ls="--")
    ax1.axhspan(-0.20, 0.0, color="#ffeaea", alpha=0.35, zorder=0)
    ax1.axhspan(0.0, 0.42, color="#e8faf4", alpha=0.35, zorder=0)

    # Empirical points from saved logs
    # (label_ja, label_en, d_h, h_v, d_v, I_V, lam_num, marker, color, offset)
    pts = [
        ("$G_2$ $\\varphi$", "$G_2$ $\\varphi$", 3, 2, 4, 1.0, +0.07142857, "o", C_GREEN, (0.35, 0.055)),
        ("$E_7\\times SU(2)$", "$E_7\\times SU(2)$", 3, 2, 112, 28.0, +0.00840773, "s", C_PURPLE, (0.28, -0.048)),
        ("$E_6\\times SU(3)$", "$E_6\\times SU(3)$", 8, 3, 162, 27.0, +0.00391710, "^", "#0984e3", (0.55, 0.012)),
        ("$SU(5)^2$ ($\\mathbf{5}$: 選択)", "$SU(5)^2$ ($\\mathbf{5}$: kept)", 24, 5, 100, 10.0, +0.00307846, "D", C_BLUE, (0.55, 0.055)),
        ("$SU(5)^2$ ($\\mathbf{10}$: 消滅)", "$SU(5)^2$ ($\\mathbf{10}$: lost)", 24, 5, 100, 15.0, +0.00160571, "D", C_GRAY, (0.48, 0.035)),
        ("54D 平坦", "54D flat", 24, 5, 30, 3.0, +0.00617284, "*", "#009432", (0.55, 0.025)),
        ("$su(2)\\ j=3/2$", "$su(2)\\ j=3/2$", 3, 2, 8, 10.0, -0.00783156, "X", C_RED, (0.20, -0.055)),
        ("$su(2)\\ j=5/2$", "$su(2)\\ j=5/2$", 3, 2, 12, 35.0, -0.01218163, "X", C_RED, (-1.10, -0.055)),
    ]
    for l_ja, l_en, d_h, h_v, d_v, I_V, lam_num, mk, col, (dx, dy) in pts:
        al = (d_h * I_V / d_v) / h_v
        y_sc = lam_num * d_h  # exact dimensionless quantity lam * d_h
        ms = 9 if mk == "*" else 6.5
        ax1.plot(al, y_sc, marker=mk, color=col, markersize=ms, markeredgecolor="white", markeredgewidth=0.6, zorder=5)
        lbl = l_ja if lang == "ja" else l_en
        if l_en in ("$G_2$ $\\varphi$", "$SU(5)^2$ ($\\mathbf{5}$: kept)", "$SU(5)^2$ ($\\mathbf{10}$: lost)",
                    "$su(2)\\ j=3/2$", "$su(2)\\ j=5/2$", "$E_7\\times SU(2)$", "54D flat"):
            ax1.annotate(lbl, (al, y_sc), xytext=(al + dx, y_sc + dy),
                         fontsize=7.5, color=col if col != C_GRAY else INK,
                         arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.7))

    ax1.set_xlim(0.0, 4.6)
    ax1.set_ylim(-0.18, 0.36)
    ax1.grid(True, color=GRID, lw=0.7)
    ax1.legend(loc="upper right", fontsize=7.5, framealpha=0.92)

    # Right panel: |lam_num| vs |lam_th| log-log exact agreement
    th_vals, num_vals = [], []
    for l_ja, l_en, d_h, h_v, d_v, I_V, lam_num, mk, col, _ in pts:
        _, lam_th, _, _, _ = solve_universal(d_h, h_v, d_v, I_V)
        th_vals.append(abs(lam_th))
        num_vals.append(abs(lam_num))
        ms = 10 if mk == "*" else 7
        ax2.loglog(abs(lam_th), abs(lam_num), marker=mk, color=col, markersize=ms,
                   markeredgecolor="white", markeredgewidth=0.6, zorder=5)

    line_x = np.logspace(-3.0, -0.9, 50)
    ax2.loglog(line_x, line_x, "--", color=INK, lw=1.1, zorder=2,
               label="$|\\lambda_{\\mathrm{num}}| = |\\lambda_{\\mathrm{th}}|$")

    # Clean non-overlapping labels on right panel
    offsets_r = [
        (0.45, 1.30),   # G2
        (0.32, 1.65),   # E7xSU2
        (0.34, 1.55),   # E6xSU3 (moved upper-left to avoid SU5 5)
        (1.35, 0.68),   # SU5 5
        (1.35, 0.78),   # SU5 10
        (1.45, 0.68),   # 54D flat
        (1.35, 0.85),   # j=3/2
        (0.35, 1.70),   # j=5/2
    ]
    for idx, (l_ja, l_en, d_h, h_v, d_v, I_V, lam_num, mk, col, _) in enumerate(pts):
        x, y = th_vals[idx], num_vals[idx]
        mx, my = offsets_r[idx]
        lbl = l_ja if lang == "ja" else l_en
        sign_tag = " ($\\lambda<0$)" if lam_num < 0 else ""
        ax2.annotate(lbl + sign_tag, (x, y), xytext=(x * mx, y * my),
                     fontsize=7.5, color=col if col != C_GRAY else INK,
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.7))

    ax2.set_xlim(1.1e-3, 1.3e-1)
    ax2.set_ylim(1.1e-3, 1.3e-1)
    ax2.grid(True, which="both", color=GRID, lw=0.6)
    ax2.legend(loc="lower right", fontsize=8.2, framealpha=0.92)

    if lang == "ja":
        fig.suptitle("図 2：普遍方程式 (11)–(12b) の理論曲線、$\\lambda > 0$ / $\\lambda < 0$ 境界、および全 8 例の実測照合",
                     fontsize=11.3, fontweight="bold", color=INK, y=0.98)
        ax1.set_title("(a) 無次元化固有値 $\\lambda\\,d_h$ と正負境界（条件 12b）", fontsize=9.8)
        ax1.set_xlabel("$C_2(V) / h^\\vee$", fontsize=9.5)
        ax1.set_ylabel("$\\lambda \\cdot d_h$", fontsize=9.5)
        ax1.text(2.35, 0.08, "$\\lambda > 0$ 領域（$h^\\vee r_0^3 + I_V > 0$）", fontsize=8.2, color="#006b54", fontweight="bold")
        ax1.text(2.25, -0.145, "$\\lambda < 0$ 領域（反例：$su(2)$ 高スピン）", fontsize=8.2, color=C_RED, fontweight="bold")
        ax2.set_title("(b) 理論値 $|\\lambda_{\\mathrm{th}}|$ と実測値 $|\\lambda_{\\mathrm{num}}|$ の一致（残差 $10^{-17}$–$10^{-19}$）", fontsize=9.8)
        ax2.set_xlabel("普遍方程式 (11)–(12) の理論値 $|\\lambda_{\\mathrm{th}}|$", fontsize=9.5)
        ax2.set_ylabel("実テンソル／閉包の実測値 $|\\lambda_{\\mathrm{num}}|$", fontsize=9.5)
    else:
        fig.suptitle("Fig. 2: Universal cubic curves Eqs. (11)–(12b), $\\lambda > 0 / \\lambda < 0$ boundary, and 8-case empirical match",
                     fontsize=11.3, fontweight="bold", color=INK, y=0.98)
        ax1.set_title("(a) Dimensionless eigenvalue $\\lambda\\,d_h$ and sign boundary Eq. (12b)", fontsize=9.8)
        ax1.set_xlabel("$C_2(V) / h^\\vee$", fontsize=9.5)
        ax1.set_ylabel("$\\lambda \\cdot d_h$", fontsize=9.5)
        ax1.text(2.3, 0.08, "$\\lambda > 0$ region ($h^\\vee r_0^3 + I_V > 0$)", fontsize=8.2, color="#006b54", fontweight="bold")
        ax1.text(2.2, -0.145, "$\\lambda < 0$ region (high-spin $su(2)$)", fontsize=8.2, color=C_RED, fontweight="bold")
        ax2.set_title("(b) Theory $|\\lambda_{\\mathrm{th}}|$ vs numerical $|\\lambda_{\\mathrm{num}}|$ (residuals $10^{-17}$–$10^{-19}$)", fontsize=9.8)
        ax2.set_xlabel("Universal equation prediction $|\\lambda_{\\mathrm{th}}|$", fontsize=9.5)
        ax2.set_ylabel("Direct tensor / closure $|\\lambda_{\\mathrm{num}}|$", fontsize=9.5)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(OUT, f"fig_rapidF_universal_curve_{lang}.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("saved", out)


# ==============================================================================
# 図 3：フィボナッチ平坦族 (N, k) と λ_flat・グラム平坦度の対比
# ==============================================================================
def make_fig3(lang: str):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Fibonacci pairs (N, k) = (F_{2m+1}, F_{2m})
    fib_pairs = [(2, 1), (5, 3), (13, 8), (34, 21), (89, 55)]
    Ns = np.array([p[0] for p in fib_pairs], dtype=float)
    ks = np.array([p[1] for p in fib_pairs], dtype=float)
    inv_phi = (np.sqrt(5.0) - 1.0) / 2.0  # 0.6180339887...

    # Left panel: k/N convergence to 1/phi_gold with integer Fibonacci points
    idx = np.arange(1, len(fib_pairs) + 1)
    ratios = ks / Ns
    ax1.plot(idx, ratios, "o-", color=C_BLUE, lw=2.0, markersize=8, markeredgecolor="white", zorder=5)
    ax1.axhline(inv_phi, color=C_ORANGE, lw=1.5, ls="--",
                label=f"$1/\\phi_{{\\mathrm{{gold}}}} = (\\sqrt{{5}}-1)/2 \\approx {inv_phi:.4f}$")
    for m, (N, k, rt) in enumerate(zip(Ns, ks, ratios), start=1):
        tag = f"$(N,k)=({int(N)},{int(k)})$"
        if m == 1:
            tag += "\n($G_2$ $\\varphi$)"
            dx, dy = 0.08, -0.022
        elif m == 2:
            tag += "\n(54D)"
            dx, dy = 0.08, -0.022
        elif m == 3:
            dx, dy = 0.0, -0.018
        elif m == 4:
            dx, dy = 0.0, 0.015
        else:
            dx, dy = -0.15, -0.018
        ax1.text(m + dx, rt + dy, tag, ha="center", va="center", fontsize=7.9, color=INK)

    ax1.set_xticks(idx)
    ax1.set_xticklabels([f"$m={m}$" for m in idx])
    ax1.set_xlim(0.55, 5.55)
    ax1.set_ylim(0.46, 0.66)
    ax1.grid(True, color=GRID, lw=0.7)
    ax1.legend(loc="lower right", fontsize=8.4, framealpha=0.92)

    # Right panel: Exact λ_flat from Eq. (18) for the Fibonacci flat family
    lams = []
    for N, k in fib_pairs:
        d_h, h_v, I_V = N * N - 1, N, k
        lam_f = (h_v + I_V) * (h_v - I_V) / (2.0 * d_h * I_V * (I_V + 3.0 * h_v))
        lams.append(lam_f)
    ax2.semilogy(idx, lams, "s-", color=C_GREEN, lw=2.0, markersize=8, markeredgecolor="white", zorder=5)
    for m, (N, k, lf) in enumerate(zip(Ns, ks, lams), start=1):
        if m == 1:
            txt = "$1/14$ ($G_2$)"
            dx = 0.08
        elif m == 2:
            txt = "$1/162$ (54D)"
            dx = 0.08
        elif m == 5:
            txt = f"${lf:.2e}$"
            dx = -0.55
        else:
            txt = f"${lf:.2e}$"
            dx = 0.08
        ax2.annotate(txt, (m, lf), xytext=(m + dx, lf * 1.55), fontsize=7.9, color="#006b54", fontweight="bold")

    # Add inset/annotation of Gram flatness = 1.000 vs E_8 decompositions
    box_ja = "1 脚 Gram 平坦度 $g_h/g_v$:\n・フィボナッチ族：1.000（厳密平坦）\n・$SU(5)^2$ (k=10)：3.11\n・$E_6\\times SU(3)$ (k=27)：13.69\n・$E_7\\times SU(2)$ (k=28)：24.48"
    box_en = "1-leg Gram ratio $g_h/g_v$:\n• Fibonacci family: 1.000 (exact flat)\n• $SU(5)^2$ (k=10): 3.11\n• $E_6\\times SU(3)$ (k=27): 13.69\n• $E_7\\times SU(2)$ (k=28): 24.48"
    ax2.text(0.05, 0.08, box_ja if lang == "ja" else box_en, transform=ax2.transAxes,
             fontsize=7.8, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.35", fc="#f7f9fc", ec=C_GRAY, lw=0.9))

    ax2.set_xticks(idx)
    ax2.set_xticklabels([f"$({int(N)},{int(k)})$" for N, k in fib_pairs])
    ax2.set_xlim(0.65, 5.65)
    ax2.set_ylim(1e-7, 3e-1)
    ax2.grid(True, which="both", color=GRID, lw=0.6)

    if lang == "ja":
        fig.suptitle("図 3：1 脚平坦（完全テンソル型）結晶のフィボナッチ無限族 $SU(N)\\oplus k(\\mathbf{N}+\\bar{\\mathbf{N}})$",
                     fontsize=11.3, fontweight="bold", color=INK, y=0.98)
        ax1.set_title("(a) 平坦条件 $k^2 + Nk - (N^2-1)=0$ の解と $k/N \\to 1/\\phi_{\\mathrm{gold}}$", fontsize=9.8)
        ax1.set_xlabel("フィボナッチ指数 $m$（$(N,k)=(F_{2m+1},F_{2m})$）", fontsize=9.3)
        ax1.set_ylabel("比 $k / N$", fontsize=9.5)
        ax2.set_title("(b) 厳密固有値 $\\lambda_{\\mathrm{flat}}$（式 18）と Gram 平坦度", fontsize=9.8)
        ax2.set_xlabel("フィボナッチ対 $(N, k)$", fontsize=9.5)
        ax2.set_ylabel("固有値 $\\lambda_{\\mathrm{flat}}$（対数軸）", fontsize=9.5)
    else:
        fig.suptitle("Fig. 3: Fibonacci infinite family of 1-leg flat crystals $SU(N)\\oplus k(\\mathbf{N}+\\bar{\\mathbf{N}})$",
                     fontsize=11.3, fontweight="bold", color=INK, y=0.98)
        ax1.set_title("(a) Solutions of $k^2 + Nk - (N^2-1)=0$ and $k/N \\to 1/\\phi_{\\mathrm{gold}}$", fontsize=9.8)
        ax1.set_xlabel("Fibonacci index $m$ ($(N,k)=(F_{2m+1},F_{2m})$)", fontsize=9.3)
        ax1.set_ylabel("Ratio $k / N$", fontsize=9.5)
        ax2.set_title("(b) Exact eigenvalue $\\lambda_{\\mathrm{flat}}$ Eq. (18) and Gram flatness", fontsize=9.8)
        ax2.set_xlabel("Fibonacci pair $(N, k)$", fontsize=9.5)
        ax2.set_ylabel("Eigenvalue $\\lambda_{\\mathrm{flat}}$ (log scale)", fontsize=9.5)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(OUT, f"fig_rapidF_fibonacci_flat_{lang}.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("saved", out)


def main():
    for lang in ("ja", "en"):
        make_fig1(lang)
        make_fig2(lang)
        make_fig3(lang)


if __name__ == "__main__":
    main()
