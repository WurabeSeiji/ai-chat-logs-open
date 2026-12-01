#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
A〜F 純粋数学 A0 ポスター（第 2 弾）用の専用ビジュアルおよび QR コード生成スクリプト（乱数なし）。

生成ファイル（results/）：
  - fig_poster_math_AF_unified_map_{ja,en}.png
  - qr_github_repo.png
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import qrcode

plt.rcParams["font.family"] = ["Hiragino Sans", "Arial Unicode MS", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

RES = Path(__file__).resolve().parent / "results"
RES.mkdir(parents=True, exist_ok=True)

NAVY = "#102A43"
BLUE = "#1d6fd1"
TEAL = "#0F766E"
ORANGE = "#c95314"
SLATE = "#486581"


def make_unified_map(lang: str) -> None:
    fig, ax = plt.subplots(figsize=(16.0, 3.35))
    ax.set_xlim(0, 16.0)
    ax.set_ylim(0, 3.35)
    ax.axis("off")

    if lang == "ja":
        title = "たった 1 行の 3 次自己縮約 $\\mathrm{Tri}(T)$ が結ぶ代数的力学系の統一地図（速報 A〜F、乱数ゼロ・残差 $10^{-17}$–$0$）"
        p1_hdr = "相 1：$\\Lambda^3$ ヤコビ相（$\\lambda < 0$）\n単純リー代数結晶"
        p1_body = (
            "• 固有値：$\\lambda = -1/(2d) < 0$\n"
            "• シュア・カシミール定理 [A]：\n"
            "   $\\mu(R) = 3 - C_2(R)/h^\\vee$（リッチ流の 2 倍）\n"
            "• 全 6 段が Tri 独自不安定帯 [C]：\n"
            "   $E_8 \\to E_7 \\to E_6 \\to SO(10) \\to SU(5) \\to \\mathrm{SM} \\to SU(2)$\n"
            "• $E_8\\,\\Lambda^3$（251 万次元）最大 $7/5$ 確定 [D]"
        )
        p2_hdr = "相 2：$\\Lambda^3$ 反ヤコビ相（$\\lambda > 0$）\n2 ブロック $(\\mathfrak{h}, V)$ 結晶と平坦族"
        p2_body = (
            "• 2 ブロック $T = x\\,f + y\\,T_{\\mathfrak{h}VV}$ [F]：\n"
            "   相対符号 $r=x/y<0$（条件 $h^\\vee r_0^3 + I_V > 0$）\n"
            "• 単一 3 次方程式で 4 例を統一：\n"
            "   $G_2$ 3 形式 $\\varphi$ ($k=1,+1/14$) と $E_8$ 3 分解 ($k=28,27,10$)\n"
            "• 1 脚平坦（等長）条件：\n"
            "   フィボナッチ対 $(N,k)=(2,1),(5,3),\\dots$（54D 検証済）"
        )
        p3_hdr = "相 3：全空間 $\\mathbb{R}^{N^3}$（非反対称）\n単位元獲得 $\\to$ 八元数鞍点 $\\to$ 実数"
        p3_body = (
            "• 真の対称性：$GL(N)\\times O(N)$ [E]\n"
            "• 最強不安定＝単位元型 $v_a\\delta_{bc}$ [D]：$E_8$ (2.12, 81%), $G_2$ (100%)\n"
            "• $G_2$ 不変空間 $V_5$ の流れ [E]：\n"
            "   $\\varphi \\to \\mathbb{O}$ へ $d(\\tau) \\simeq (\\sqrt{42}/32)\\tau^{-1/2}$（非ロック）\n"
            "• 全空間の八元数 $\\mathbb{O}$ は鞍点（滞在 $\\ln(1/\\eta)/\\ln(5/3)$）\n"
            "   $\\to$ $G_2$ 破れ揺らぎで階数 1（実数 $\\mathbb{R}$）へ落下 [E]"
        )
        arr12 = "規約 A $\\kappa$\n(符号反転)\n[D, F]"
        arr23 = "$\\Lambda^3$ 外へ\n(単位元 $e_0$)\n[D, E]"
        bot_note = "比較軸 [B]：$\\Lambda^3$ 上で $\\nabla I_{K_4} = 4\\,\\mathrm{Tri}$（四面体テンソル模型の勾配流と恒等一致）｜216 変種中で $\\mathbb{O}$ を結晶として残すのは 10 変種（6 類、$\\mathrm{Tri}$ を含む）"
    else:
        title = "Unified Algebraic Dynamics Map of the 3D Triangle-Loop Product $\\mathrm{Tri}(T)$ (Rapid Reports A–F, zero randomness, residuals $10^{-17}$–$0$)"
        p1_hdr = "Phase 1: $\\Lambda^3$ Jacobi Phase ($\\lambda < 0$)\nSimple Lie-Algebra Crystals"
        p1_body = (
            "• Eigenvalue: $\\lambda = -1/(2d) < 0$\n"
            "• Schur–Casimir Theorem [A]:\n"
            "   $\\mu(R) = 3 - C_2(R)/h^\\vee$ ($2\\times$ Ricci flow)\n"
            "• All 6 GUT steps in Tri-only band [C]:\n"
            "   $E_8 \\to E_7 \\to E_6 \\to SO(10) \\to SU(5) \\to \\mathrm{SM} \\to SU(2)$\n"
            "• $E_8\\,\\Lambda^3$ (2.51M dim) max $7/5$ confirmed [D]"
        )
        p2_hdr = "Phase 2: $\\Lambda^3$ Anti-Jacobi Phase ($\\lambda > 0$)\nTwo-Block $(\\mathfrak{h}, V)$ & Flat Fibonacci Family"
        p2_body = (
            "• Two-block $T = x\\,f + y\\,T_{\\mathfrak{h}VV}$ [F]:\n"
            "   Flipped sign $r=x/y<0$ (criterion $h^\\vee r_0^3 + I_V > 0$)\n"
            "• Single cubic unifies 4 cases:\n"
            "   $G_2$ 3-form $\\varphi$ ($k=1,+1/14$) & $E_8$ decomp. ($k=28,27,10$)\n"
            "• 1-leg flat (isometric) condition:\n"
            "   Fibonacci pairs $(N,k)=(2,1),(5,3),\\dots$ (54D verified)"
        )
        p3_hdr = "Phase 3: Full Space $\\mathbb{R}^{N^3}$\nUnit-Element Growth $\\to$ $\\mathbb{O}$ Saddle $\\to$ $\\mathbb{R}$"
        p3_body = (
            "• Exact symmetry: $GL(N)\\times O(N)$ [E]\n"
            "• Top mode = unit-element $v_a\\delta_{bc}$ [D]: $E_8$ (2.12, 81%), $G_2$ (100%)\n"
            "• Flow in $G_2$-invariant $V_5$ [E]:\n"
            "   $\\varphi \\to \\mathbb{O}$ as $d(\\tau) \\simeq (\\sqrt{42}/32)\\tau^{-1/2}$ (no lock)\n"
            "• Full-space $\\mathbb{O}$ is a saddle (stay $\\ln(1/\\eta)/\\ln(5/3)$)\n"
            "   $\\to$ $G_2$-breaking $\\eta$ drops to rank-1 crystal ($\\mathbb{R}$) [E]"
        )
        arr12 = "Conv. A $\\kappa$\n(sign flip)\n[D, F]"
        arr23 = "Full space\n(unit $e_0$)\n[D, E]"
        bot_note = "Operator comparison [B]: $\\nabla I_{K_4} = 4\\,\\mathrm{Tri}$ identically on $\\Lambda^3$ (tetrahedral tensor model) | Only 10 of 216 variants (6 classes, incl. $\\mathrm{Tri}$) preserve $\\mathbb{O}$"

    ax.text(8.0, 3.16, title, ha="center", va="center", fontsize=11.8, fontweight="bold", color=NAVY)

    cards = [
        (0.10, 4.72, "#eef4fb", BLUE, p1_hdr, p1_body),
        (5.64, 4.72, "#e8faf5", TEAL, p2_hdr, p2_body),
        (11.18, 4.72, "#fff3eb", ORANGE, p3_hdr, p3_body),
    ]
    for x0, w, bg, ec, hdr, body in cards:
        ax.add_patch(mpatches.FancyBboxPatch((x0, 0.62), w, 2.30, boxstyle="round,pad=0.05",
                                             fc=bg, ec=ec, lw=2.0))
        ax.add_patch(mpatches.FancyBboxPatch((x0, 2.28), w, 0.64, boxstyle="round,pad=0.05",
                                             fc=ec, ec=ec, lw=1.0))
        ax.text(x0 + w / 2, 2.60, hdr, ha="center", va="center", fontsize=10.5, fontweight="bold", color="white")
        ax.text(x0 + 0.12, 2.16, body, ha="left", va="top",
                fontsize=9.8 if lang == "ja" else 9.5, color=NAVY, linespacing=1.50)

    for (xa, xb, lbl) in [(4.86, 5.58, arr12), (10.40, 11.12, arr23)]:
        ax.annotate("", xy=(xb, 1.50), xytext=(xa, 1.50),
                    arrowprops=dict(arrowstyle="-|>,head_width=0.32,head_length=0.40", color=NAVY, lw=2.5))
        ax.text((xa + xb) / 2, 2.10, lbl, ha="center", va="center", fontsize=8.4, fontweight="bold", color=NAVY)

    ax.add_patch(mpatches.FancyBboxPatch((0.10, 0.06), 15.80, 0.42, boxstyle="round,pad=0.04",
                                         fc="#f1f5f9", ec=SLATE, lw=1.2))
    ax.text(8.0, 0.27, bot_note, ha="center", va="center", fontsize=9.2 if lang == "ja" else 8.9, fontweight="bold", color=NAVY)

    plt.tight_layout(pad=0.12)
    out = RES / f"fig_poster_math_AF_unified_map_{lang}.png"
    fig.savefig(out, dpi=240)
    plt.close(fig)
    print("saved", out)


def make_qr(url: str, filename: str) -> None:
    qr = qrcode.QRCode(
        version=None,
        error_correction=qrcode.constants.ERROR_CORRECT_M,
        box_size=12,
        border=2,
    )
    qr.add_data(url)
    qr.make(fit=True)
    img = qr.make_image(fill_color="#12263A", back_color="white")
    out = RES / filename
    img.save(out)
    print("saved", out)


def main() -> None:
    make_unified_map("ja")
    make_unified_map("en")
    make_qr("https://github.com/WurabeSeiji/ai-chat-logs-open", "qr_github_repo.png")
    # 総括論文の Concept DOI（Zenodo、2026-12-01 予約）
    make_qr("https://doi.org/10.5281/zenodo.24706118", "qr_zenodo_24706118.png")


if __name__ == "__main__":
    main()
