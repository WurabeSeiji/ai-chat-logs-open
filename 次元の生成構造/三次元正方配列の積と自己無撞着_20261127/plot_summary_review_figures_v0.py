#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
総括論文（＋補遺 18 論文自己再査読）用の図 2 枚（日本語版）を作成。
実測数値（Part I, IV, V, VII, IX, XI および 11/29 検算）をそのままプロット（乱数なし）。
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams["font.family"] = ["Hiragino Sans", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUT_DIR = "results"
os.makedirs(OUT_DIR, exist_ok=True)


def make_fig1():
    """
    図 1: xyzt 読出しに依存しない無傷の数学・数値骨格
    (a) 全 5 例外リー群を含む 10 リー代数の Tri(f) = -(h^v/2) f 厳密結晶ラダー（Part IX, XI 実測）
    (b) 248D E_8 結晶まわりの普遍接空間スペクトル（SO(16) 安定 14/15 vs E_6×SU(3)_gen・G_2×F_4 選択的 SSB 7/5）
        および G_2⊃SO(4) 100%:0% カイラル分離（Part IV, XI 実測）
    """
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4), dpi=200)

    # --- Panel (a): 10 リー代数の Tri(f) = -(h^v/2) f ---
    ax = axes[0]
    names = ["SU(2)", "SU(3)", "G2*", "SO(8)", "SO(10)", "F4*", "E6*", "SO(16)", "E7*", "E8*"]
    hv = np.array([2, 3, 4, 6, 8, 9, 12, 14, 18, 30], dtype=float)
    lam = hv / 2.0  # |lambda_Tri| = h^v / 2
    is_exc = [False, False, True, False, False, True, True, False, True, True]
    colors = ["#D9534F" if e else "#3B7DDD" for e in is_exc]

    x = np.arange(len(names))
    bars = ax.bar(x, lam, color=colors, width=0.65, edgecolor="#222222", linewidth=0.8)
    for xi, yi, h in zip(x, lam, hv):
        lbl = f"{int(yi)}" if yi.is_integer() else f"{int(h)}/2"
        ax.text(xi, yi + 0.35, lbl, ha="center", va="bottom", fontsize=9, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=30, ha="right", fontsize=9.5)
    ax.set_ylabel(r"$|\lambda_{\mathrm{Tri}}| = h^\vee / 2$  （$\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$）", fontsize=10.5)
    ax.set_title("(a) 全 5 例外リー群（*）を含む 10 リー代数の厳密結晶定理\n（相対誤差 $1.1\\times 10^{-16}$〜$5.6\\times 10^{-15}$、無パラメータ）", fontsize=10.5, pad=10)
    ax.set_ylim(0, 17.2)
    ax.grid(axis="y", linestyle="--", alpha=0.4)

    # 凡例
    from matplotlib.patches import Patch
    ax.legend(
        handles=[
            Patch(facecolor="#D9534F", edgecolor="#222", label="例外リー代数 (G2, F4, E6, E7, E8)"),
            Patch(facecolor="#3B7DDD", edgecolor="#222", label="古典リー代数 (SU(2), SU(3), SO(8,10,16))"),
        ],
        loc="upper left", fontsize=8.8, frameon=True,
    )

    # --- Panel (b): E8 選択的 SSB (7/5 vs 14/15) と主要代数・数値確立の確度バー ---
    ax = axes[1]
    modes = [
        "SO(16)\n安定モード",
        "E6×SU(3)gen\n選択的 SSB",
        "G2×F4\n選択的 SSB",
        "G2⊃SO(4)\nSD (+カイラル)",
        "G2⊃SO(4)\nASD (−カイラル)",
    ]
    vals = [14.0 / 15.0, 7.0 / 5.0, 7.0 / 5.0, 1.0, 0.0]
    cols_b = ["#4A90E2", "#E67E22", "#E67E22", "#2ECC71", "#95A5A6"]
    y = np.arange(len(modes))
    ax.barh(y, vals, color=cols_b, height=0.58, edgecolor="#222222", linewidth=0.8)
    ax.axvline(1.0, color="#C0392B", linestyle="--", linewidth=1.3, label="安定／不安定境界 ($\\mu = 1$)")

    annots = ["14/15 = 0.933 (安定)", "7/5 = 1.400 (不安定・SSB)", "7/5 = 1.400 (不安定・SSB)", "1.000000 (100% 占有)", "0.000000 (0%・空間ロック)"]
    for yi, vi, an in zip(y, vals, annots):
        ax.text(vi + 0.03, yi, an, va="center", ha="left", fontsize=9, fontweight="bold")

    ax.set_yticks(y)
    ax.set_yticklabels(modes, fontsize=9.2)
    ax.invert_yaxis()
    ax.set_xlim(0, 2.08)
    ax.set_xlabel("固有値 $\\mu$（上 3 段） / カイラル占有率（下 2 段）", fontsize=10)
    ax.set_title("(b) $E_8$ 普遍スペクトルによる 3 世代選択的 SSB（Part XI）と\n$G_2$ 100%:0% カイラル分離（Part IV）", fontsize=10.5, pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    ax.legend(loc="lower right", fontsize=8.8, frameon=True)

    fig.tight_layout()
    out = os.path.join(OUT_DIR, "fig_summary1_algebra_ladder_and_ssb_ja.png")
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print("Saved", out)


def make_fig2():
    """
    図 2: 真空固定ゲージ R_0・交差項による重力歪み・および 4 段階確度と xyzt 読出しの境界
    (a) 真空 H = O_8 ⊗ M_8 の固定半径 R_0 = 1.592072 (|sum z_C^2|/sum|z_C|^2 = 1.000000) と
        質量 P4 投入時の 4 クラス歪み（第 5 速報・Part III 実測）
    (b) 全体構成の 4 段階確度マップ（確立事実 → 仮説・新視点 → 取り下げ・本質的困難）
    """
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4), dpi=200)

    # --- Panel (a): 真空固定ゲージ R_0 と質量 P4 の 4 クラス歪み ---
    ax = axes[0]
    labels = [
        "真空 H\n|Σz²|/Σ|z|²",
        "P4: (0,0,0)\ne0·e0→e0",
        "P4: (m,n,p)\ne_m·e_n→e_p",
        "P4: (0,m,m)\n&(m,m,0)",
        "P4: (m,0,m)\n基準エッジ",
    ]
    values = [1.0000, 1.3248, 1.0719, 1.0123, 1.0000]
    cols = ["#2C3E50", "#C0392B", "#E67E22", "#F1C40F", "#7F8C8D"]
    x = np.arange(len(labels))
    ax.bar(x, values, color=cols, width=0.58, edgecolor="#222", linewidth=0.8)
    ax.axhline(1.0, color="#2C3E50", linestyle=":", linewidth=1.2)

    notes = ["1.0000\n(R0=1.5921不動)", "+32.5%\n(g00 候補)", "+7.2%\n(g_ij 候補)", "+1.2%\n(混合/ヌル)", "基準\n(1.0000)"]
    for xi, vi, nt in zip(x, values, notes):
        ax.text(xi, vi + 0.015, nt, ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.8)
    ax.set_ylim(0.85, 1.48)
    ax.set_ylabel("背景ゲージの相対比（真空基準 = 1.0）", fontsize=10)
    ax.set_title("(a) 真空固定ゲージ $R_0$（比 1.000000）と\n交差項 $HP^2$ による 4 クラス歪み（$\\epsilon=0.16, \\tau=40$）", fontsize=10.5, pad=10)
    ax.grid(axis="y", linestyle="--", alpha=0.4)

    # --- Panel (b): 4 段階確度と「状態＝作用」vs「xyzt 読出し取り下げ」構造図 ---
    ax = axes[1]
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    ax.set_title("(b) 全 18 論文の確度階層と $xyzt$ 読出しの境界（2026-11-30）", fontsize=10.5, pad=10)

    boxes = [
        (0.4, 7.2, 9.2, 2.3, "#E8F8F5", "#1ABC9C",
         "【確度：高】無傷の数学・数値事実（xyzt 読出しに非依存）",
         "• 状態＝作用 Tri(T) / Hurwitz 選別 (H, O) / 真空 H=O8⊗M8 と固定半径 R0\n"
         "• G2⊃SO(4) 100%:0% カイラル / J_off 3 世代 / 全 10 リー代数 Tri(f)=-(h∨/2)f\n"
         "• E8 普遍スペクトル 7/5 選択的 SSB / 10D アーノルドの舌 / 5D×4D 厳密閉包"),
        (0.4, 4.1, 9.2, 2.5, "#FEF9E7", "#F39C12",
         "【確度：中〜仮説・検証待ち】新視点と第 2 期の構図",
         "• ゲージ内蔵 (R0) による観測問題の自己解決・交差項 (H²P, HP²) の距離と重力\n"
         "• 標準模型＝弱曲率等間隔ゲージ近似＋間隔差の頂点重み（結合定数）調整\n"
         "• 第 2 期の新しい仮定 (κ1, κ2, SITE/SECTOR-LOCK)・指数読み直し (P15-17, P21-22)"),
        (0.4, 0.6, 9.2, 2.9, "#FDEDEC", "#E74C3C",
         "【明確な取り下げ・本質的困難】xyzt 読出し保留とバグ訂正",
         "• 「xyzt が読み出せた」とする主張の全面取り下げ（Part III 等・空間サイト読み）\n"
         "• 本質的困難：①発展問題 vs 光円錐自己無撞着逆問題 ②Stoica(2016)等でも未確立\n"
         "  ③部分投射 (S³=S³ vs S¹ 落ち込み)＋観測者基準喪失 ④局所位相空間の多様性\n"
         "• 明確な誤り訂正：E1(Part VI I/4 バグ), E2(Tri(C)=0), E3(外部 i), E4(α_em/α2), S12(1/r)"),
    ]

    for x0, y0, w, h, fc, ec, title, body in boxes:
        rect = FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.18", facecolor=fc, edgecolor=ec, linewidth=1.8)
        ax.add_patch(rect)
        ax.text(x0 + 0.25, y0 + h - 0.35, title, fontsize=9.3, fontweight="bold", color="#1A1A1A", va="top")
        ax.text(x0 + 0.25, y0 + h - 0.85, body, fontsize=8.1, color="#222222", va="top", linespacing=1.42)

    fig.tight_layout()
    out = os.path.join(OUT_DIR, "fig_summary2_gauge_r0_and_audit_map_ja.png")
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print("Saved", out)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
