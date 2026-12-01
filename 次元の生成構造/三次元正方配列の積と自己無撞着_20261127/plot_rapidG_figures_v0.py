#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 G 図 2（日英）：
  (a) O_8 まわり 512 次元 F^2 線形化スペクトルの比較（Tri vs 対称サンドイッチ S vs メロン型）
  (b) O_8 1 マス欠陥（512 通り・150 ステップ）での挙動と Spin(8) 表現分解（512 = 1 + 56 + 105 + 350）
データはすべて確立済みログ（cmp_ops_216_sandwich_classification_v0.txt,
cmp_ops_sym_sandwich_analysis_v0.txt, 速報 B）から直接転記。
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUT_DIR = "results"
os.makedirs(OUT_DIR, exist_ok=True)


def make_fig(lang="ja"):
    ja = (lang == "ja")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=220)

    # --- (a) O_8 512D F^2 spectrum comparison (Tri vs S vs Melonic) ---
    cats = (
        ["不安定\n(> 1)", "中立\n(= 1)", "安定\n(< 1, > 0)", "動径\n(= 0)"]
        if ja else
        ["Unstable\n(> 1)", "Neutral\n(= 1)", "Stable\n(0 < μ < 1)", "Radial\n(= 0)"]
    )
    x = np.arange(len(cats))
    w = 0.26

    # Multiplicities summing to 512
    # Tri: 25/9 (28), 1 (210), 1/9 (273), 0 (1)
    # S  : 0,         1 (406), 1/9 (105), 0 (1)
    # Mel: 25/9 (105),1 (406), 0,         0 (1)
    tri_v = [28, 210, 273, 1]
    sym_v = [0, 406, 105, 1]
    mel_v = [105, 406, 0, 1]

    b1 = ax1.bar(x - w, tri_v, width=w, color="#C0392B", label="Tri (基本型 I: GL(N)×O(N))" if ja else "Tri (Type I: GL(N)×O(N))")
    b2 = ax1.bar(x,     sym_v, width=w, color="#1F77B4", label="対称サンドイッチ S (基本型 II: O(N)³)" if ja else "Sym. Sandwich S (Type II: O(N)³)")
    b3 = ax1.bar(x + w, mel_v, width=w, color="#7F8C8D", label="メロン型 D (O(N)³ 対照)" if ja else "Melonic D (O(N)³ control)")

    for bars, col, lbl_extra in [
        (b1, "#922B21", ["28\n(25/9)", "210", "273\n(1/9)", "1"]),
        (b2, "#154360", ["0", "406", "105\n(1/9)", "1"]),
        (b3, "#4D5656", ["105\n(25/9)", "406", "0", "1"]),
    ]:
        for bar, txt in zip(bars, lbl_extra):
            h = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + 8,
                txt,
                ha="center", va="bottom", fontsize=7.8, color=col, fontweight="bold" if txt == "0" else "normal"
            )
    ax1.text(b2[1].get_x() + b2[1].get_width() / 2.0, 210, "56\n+\n350",
             ha="center", va="center", fontsize=7.6, color="white", fontweight="bold")

    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=9.5)
    ax1.set_ylim(0, 485)
    ax1.set_ylabel("重複度（合計 512 次元）" if ja else "Multiplicity (total 512 dimensions)", fontsize=10)
    ax1.set_title(
        "(a) O₈ まわり F² 線形化スペクトル比較（Tri vs 対称型 S vs メロン型）"
        if ja else
        "(a) Linearized F² spectrum around O₈ (Tri vs Sym. S vs Melonic)",
        fontsize=10.5, pad=10
    )
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    ax1.legend(loc="upper right", fontsize=8.3, frameon=True)

    # --- (b) 216 -> 10 filtering & 1-cell defect comparison ---
    # Horizontal stacked / grouped summary:
    # Top half: 216 variants -> 18 -> 14 -> 10 (6 Tri-type + 4 Sym-type)
    # Bottom half: O_8 1-cell defect survival (512 cells, 150 steps)
    y_pos = np.arange(4)
    if ja:
        labels = [
            "O₈ 1マス欠陥：対称型 S\n（512/512 が ≤9.0×10⁻⁵）",
            "O₈ 1マス欠陥：Tri\n（448 離脱・64 は150歩で≤10⁻³）",
            "Spin(8) 512次元分解\n（S・メロン型共通）",
            "216 変種の条件 (C) 絞り込み\n（216 → 18 → 14 → 10）",
        ]
    else:
        labels = [
            "O₈ 1-cell defect: Sym. S\n(512/512 within ≤9.0×10⁻⁵)",
            "O₈ 1-cell defect: Tri\n(448 left; 64 ≤10⁻³ at 150 steps)",
            "Spin(8) 512D decomposition\n(shared by S & Melonic)",
            "216 variants via Cond. (C)\n(216 → 18 → 14 → 10)",
        ]

    # Normalize each row to 100% width with clear annotations
    # Row 3 (top): 216 variants breakdown -> 198 non-Clifford, 8 fail (ii)/(iii), 6 Type I (Tri), 4 Type II (S)
    row3_vals = [198/216*100, 8/216*100, 6/216*100, 4/216*100]
    row3_cols = ["#D5DBDB", "#F5B7B1", "#C0392B", "#1F77B4"]
    left = 0.0
    for val, col in zip(row3_vals, row3_cols):
        ax2.barh(3, val, left=left, height=0.52, color=col, edgecolor="white", linewidth=0.8)
        left += val
    ax2.text(46, 3, "その他 198" if ja else "Other 198", ha="center", va="center", fontsize=8.3, color="#2C3E50")
    ax2.text(97.5, 3.33, "10 (Tri 6 + S 4)" if ja else "10 (Tri 6 + S 4)", ha="right", va="bottom", fontsize=8.0, color="#154360", fontweight="bold")

    # Row 2: Spin(8) 512 = 1 + 56 + 105 + 350
    row2_vals = [56/512*100, 105/512*100, 350/512*100, 1/512*100]
    row2_cols = ["#2E86C1", "#28B463", "#5DADE2", "#7F8C8D"]
    left = 0.0
    for val, col in zip(row2_vals, row2_cols):
        ax2.barh(2, val, left=left, height=0.52, color=col, edgecolor="white", linewidth=0.8)
        left += val
    ax2.text(5.5, 2, "56", ha="center", va="center", fontsize=8.2, color="white", fontweight="bold")
    ax2.text(21.2, 2, "105 (35×3)", ha="center", va="center", fontsize=8.2, color="white", fontweight="bold")
    ax2.text(65.6, 2, "350 (中立 μ=1)" if ja else "350 (neutral μ=1)", ha="center", va="center", fontsize=8.5, color="white", fontweight="bold")
    ax2.text(6.8, 2.33, "軌道2·28" if ja else "orbit 2·28", ha="center", va="bottom", fontsize=7.5, color="#1B4F72")
    ax2.text(24.5, 2.33, "S:1/9, Mel:25/9", ha="center", va="bottom", fontsize=7.5, color="#1D8348")

    # Row 1: Tri 1-cell defect (448 left, 64 kept)
    ax2.barh(1, 448/512*100, left=0, height=0.52, color="#C0392B", edgecolor="white", linewidth=0.8)
    ax2.barh(1, 64/512*100, left=448/512*100, height=0.52, color="#85C1E9", edgecolor="white", linewidth=0.8)
    ax2.text(43.75, 1, "448 離脱（融解）" if ja else "448 departed (melted)", ha="center", va="center", fontsize=8.5, color="white", fontweight="bold")
    ax2.text(93.75, 1, "64", ha="center", va="center", fontsize=8.2, color="#154360", fontweight="bold")

    # Row 0: S 1-cell defect (512 within 9.0e-5 at 150 steps)
    ax2.barh(0, 100.0, left=0, height=0.52, color="#1F77B4", edgecolor="white", linewidth=0.8)
    ax2.text(50.0, 0, "512 / 512 すべて 150 ステップ時点で O₈ から距離 ≤ 9.0×10⁻⁵" if ja else "512 / 512 within proj. dist. ≤ 9.0×10⁻⁵ of O₈ at 150 steps",
             ha="center", va="center", fontsize=8.3, color="white", fontweight="bold")

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=8.5)
    ax2.set_xlim(0, 100)
    ax2.set_ylim(-0.55, 3.68)
    ax2.set_xlabel("構成比（%）" if ja else "Share (%)", fontsize=10)
    ax2.set_title(
        "(b) 216 変種の選別・Spin(8) 分解・O₈ 1 マス欠陥の比較"
        if ja else
        "(b) 216-variant filter, Spin(8) split & O₈ 1-cell defect",
        fontsize=10.5, pad=10
    )
    ax2.grid(axis="x", linestyle=":", alpha=0.4)

    plt.tight_layout()
    for ext in ("png", "svg"):
        path = os.path.join(OUT_DIR, f"fig_rapidG_tri_vs_sym_sandwich_{lang}.{ext}")
        fig.savefig(path, dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    make_fig("ja")
    make_fig("en")
    print("Saved fig_rapidG_tri_vs_sym_sandwich_{ja,en}.{png,svg}")
