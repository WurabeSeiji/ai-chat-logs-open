#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XI（第 4 手：248D E_8 と全 5 例外リー群の Tri(f) 厳密結晶定理、
普遍固有値 7/5 による選択的自発対称性破れ、無パラメータ SECTOR-LOCK 三重拘束交差窓、
および G_2 × F_4 レプトン側孤立窓候補）用の図 2 種（日英計 4 枚）生成スクリプト。
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def setup_font(lang):
    if lang == "ja":
        plt.rcParams["font.sans-serif"] = ["Hiragino Sans", "Hiragino Maru Gothic Pro", "YuGothic", "DejaVu Sans"]
    else:
        plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Helvetica", "Arial"]
    plt.rcParams["axes.unicode_minus"] = False


def plot_fig1(lang):
    setup_font(lang)
    ja = (lang == "ja")
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=200)

    # (a) 全 10 リー代数（全 5 例外リー群コンプリート）の Tri(f) = -(h^v/2) f 厳密結晶ラダー
    ax = axes[0]
    names = ["SU(2)", "SU(3)", "G_2*", "SO(8)", "SO(10)", "F_4*", "E_6*", "SO(16)", "E_7*", "E_8*"]
    hvs = np.array([2, 3, 4, 6, 8, 9, 12, 14, 18, 30], dtype=float)
    lams = hvs / 2.0
    is_exc = [False, False, True, False, False, True, True, False, True, True]
    colors = ["#d62728" if e else "#1f77b4" for e in is_exc]

    x = np.arange(len(names))
    bars = ax.bar(x, lams, color=colors, alpha=0.86, edgecolor="#222", lw=0.8)
    for i, (b, lv) in enumerate(zip(bars, lams)):
        txt = f"-{lv:.1f}" if lv % 1 != 0 else f"-{int(lv)}"
        ax.text(b.get_x() + b.get_width() / 2, lv + 0.35, txt, ha="center", va="bottom",
                fontsize=8.3, fontweight="bold", color="#b71c1c" if is_exc[i] else "#0d47a1")

    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=28, ha="right", fontsize=8.8)
    ax.set_ylim(0, 17.5)
    ax.set_ylabel(r"$|\lambda| = h^\vee / 2$（$\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$）" if ja else r"$|\lambda| = h^\vee / 2$ ($\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$)", fontsize=9.6)
    ax.set_title(
        r"(a) 全 5 例外リー群（赤*）を含む 10 リー代数の $\mathrm{Tri}(f)$ 厳密結晶ラダー"
        if ja else
        r"(a) Exact $\mathrm{Tri}(f)$ Crystal Ladder across 10 Lie Algebras (All 5 Exceptional*)",
        fontsize=9.8, fontweight="bold"
    )
    ax.text(
        0.04, 0.84,
        ("全 10 代数で相対誤差 $10^{-16}\\text{–}5.6\\times 10^{-15}$\n248D $E_8$ ヤコビ残差 $2.78\\times 10^{-16}$"
         if ja else
         "Relative error $10^{-16}\\text{–}5.6\\times 10^{-15}$ (all 10)\n248D $E_8$ Jacobi residual $2.78\\times 10^{-16}$"),
        transform=ax.transAxes, fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.3", fc="#fffde7", ec="#f57f17")
    )
    ax.grid(True, axis="y", alpha=0.28)

    # (b) E_8 結晶まわりの普遍接空間ヤコビアン固有値：SO(16) 安定 vs E_6×SU(3)_g / G_2×F_4 選択的 SSB
    ax = axes[1]
    decomp = [
        ("E_8 ⊃ SO(16)\n(120 + 128)" if ja else "E_8 ⊃ SO(16)\n(120 + 128)"),
        ("E_8 ⊃ E_6 × SU(3)_gen\n(78 + 8 + 162)" if ja else "E_8 ⊃ E_6 × SU(3)_gen\n(78 + 8 + 162)"),
        ("E_8 ⊃ G_2 × F_4\n(14 + 52 + 182)" if ja else "E_8 ⊃ G_2 × F_4\n(14 + 52 + 182)"),
    ]
    mu_stab = [14.0 / 15.0, 14.0 / 15.0, 14.0 / 15.0]
    mu_ssb = [0.0, 7.0 / 5.0, 7.0 / 5.0]

    xd = np.arange(len(decomp))
    w = 0.34
    ax.bar(xd - w / 2, mu_stab, width=w, color="#2e7d32", alpha=0.85, edgecolor="#1b5e20",
           label=(r"対称安定モード $\mu = 14/15 < 1$" if ja else r"Stable mode $\mu = 14/15 < 1$"))
    ax.bar(xd + w / 2, mu_ssb, width=w, color="#c62828", alpha=0.88, edgecolor="#8e0000",
           label=(r"普遍 SSB 不安定モード $\mu = 7/5 > 1$" if ja else r"Universal SSB mode $\mu = 7/5 > 1$"))
    ax.axhline(1.0, color="#000", ls="--", lw=1.4, label=(r"線形安定境界 $\mu = 1$" if ja else r"Stability boundary $\mu = 1$"))

    ax.text(0 - w / 2, 14 / 15 + 0.04, "14/15\n(stable)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#1b5e20")
    ax.text(0 + w / 2, 0.05, ("なし\n(SSB不可)" if ja else "none\n(no SSB)"), ha="center", va="bottom", fontsize=7.8, color="#555")
    for idx in (1, 2):
        ax.text(idx + w / 2, 1.4 + 0.04, "7/5 = 1.40\n(SSB!)", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#b71c1c")

    ax.set_xticks(xd)
    ax.set_xticklabels(decomp, fontsize=8.8)
    ax.set_ylim(0, 1.72)
    ax.set_ylabel(r"接空間ヤコビアン固有値 $\mu$" if ja else r"Tangential Jacobian eigenvalue $\mu$", fontsize=9.6)
    ax.set_title(
        r"(b) $E_8$ 結晶の普遍スペクトルと 3 世代方向への選択的自発対称性破れ"
        if ja else
        r"(b) Universal $E_8$ Spectrum & Selective SSB toward 3-Generation Subalgebras",
        fontsize=9.8, fontweight="bold"
    )
    ax.grid(True, axis="y", alpha=0.28)
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.94)

    fig.suptitle(
        "Part XI 中間検証 (1)：248D $E_8$ と全 5 例外リー群の $\\mathrm{Tri}(f)$ 厳密結晶定理・選択的 SSB"
        if ja else
        "Part XI Interim Verification (1): 248D $E_8$ & All-5 Exceptional $\\mathrm{Tri}(f)$ Crystal Theorem & Selective SSB",
        fontsize=11.0, fontweight="bold", y=0.99
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = f"results/fig_p11_e8_ladder_and_ssb_{lang}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def plot_fig2(lang, d_tri):
    setup_font(lang)
    ja = (lang == "ja")
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=200)

    # (a) 三重拘束交差マップ: κ ∈ [0.620, 0.655]
    ax = axes[0]
    ks = d_tri["ks"]
    utri = d_tri["unlocked_tri"]
    ldev = np.maximum(d_tri["locked_dev"], 1e-16)

    ax.axvspan(0.6370, 0.6415, color="#ffd54f", alpha=0.72, label=("Part IX 64D p=25 窓 [0.6370, 0.6415]" if ja else "Part IX 64D p=25 window [0.6370, 0.6415]"))
    ax.axvspan(0.6400, 0.6450, color="#ef9a9a", alpha=0.45, label=("Part X 24D 3世代転移端 (0.640, 0.645]" if ja else "Part X 24D 3-gen edge (0.640, 0.645]"))
    ax.axvspan(0.6400, 0.6415, color="#d50000", alpha=0.35, label=("三重交差窓 [0.6400, 0.6415] (0.23%)" if ja else "Triple intersection [0.6400, 0.6415] (0.23%)"))
    ax.axvline(0.638503, color="#1565c0", ls="--", lw=1.6, label=(r"解析臨界 $\kappa_{\mathrm{restore}}^{(E_8)} = 0.638503$" if ja else r"Analytic $\kappa_{\mathrm{restore}}^{(E_8)} = 0.638503$"))

    ax.semilogy(ks, ldev, "-o", ms=3.5, lw=1.9, color="#1565c0",
                label=(r"248D $E_8$ SECTOR-LOCK 結晶ずれ" if ja else r"248D $E_8$ SECTOR-LOCK deviation"))
    ax.semilogy(ks, utri, "--s", ms=3.0, lw=1.5, color="#2e7d32",
                label=(r"ロックなし $E_8$ 閉包 $\|\mathrm{Tri}\|$" if ja else r"Unlocked $E_8$ closure $\|\mathrm{Tri}\|$"))

    ax.annotate(
        ("三重交差窓\n" + r"$\kappa_q \in [0.6400, 0.6415]$" if ja else "Triple intersection\n" + r"$\kappa_q \in [0.6400, 0.6415]$"),
        xy=(0.6408, 1e-8), xytext=(0.6215, 2e-6),
        arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=1.6),
        fontsize=8.3, fontweight="bold", color="#b71c1c",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ffebee", ec="#b71c1c")
    )

    ax.set_xlim(0.620, 0.655)
    ax.set_ylim(1e-16, 0.3)
    ax.set_xlabel(r"結合定数 $\kappa$" if ja else r"Coupling constant $\kappa$", fontsize=9.8)
    ax.set_ylabel(r"結晶ずれ / $\|\mathrm{Tri}\|$（対数軸）" if ja else r"Crystal deviation / $\|\mathrm{Tri}\|$ (log)", fontsize=9.6)
    ax.set_title(
        r"(a) 64D $\cap$ 24D $\cap$ 248D の三重拘束交差と解析臨界点 $\kappa_c = 0.638503$"
        if ja else
        r"(a) Triple Intersection (64D $\cap$ 24D $\cap$ 248D) & Analytic $\kappa_c = 0.638503$",
        fontsize=9.7, fontweight="bold"
    )
    ax.grid(True, which="both", alpha=0.24)
    ax.legend(loc="lower left", fontsize=7.0, framealpha=0.94)

    # (b) (κ_1, κ_2) 平面の 1D 直線圧縮と G_2×F_4 レプトン側孤立窓の交差
    ax = axes[1]
    k1 = np.linspace(0.36, 0.64, 200)
    k2_lo_p10 = 0.75 * np.maximum(0.625 - k1, 0.0)
    k2_hi_p10 = 0.75 * np.maximum(0.95 - k1, 0.0)
    mask_p10 = (k1 >= 0.38) & (k1 <= 0.56)
    ax.fill_between(k1[mask_p10], k2_lo_p10[mask_p10], k2_hi_p10[mask_p10], color="#e8f5e9", alpha=0.85,
                    label=("Part X 2D 共存帯 (PMNS+CKM)" if ja else "Part X 2D coexistence band"))

    # 三重交差直線 κ_1 + (4/3) κ_2 ∈ [0.6400, 0.6415]
    k2_tri_lo = 0.75 * np.maximum(0.6400 - k1, 0.0)
    k2_tri_hi = 0.75 * np.maximum(0.6415 - k1, 0.0)
    ax.fill_between(k1, k2_tri_lo, k2_tri_hi, color="#d32f2f", alpha=0.85,
                    label=(r"Part XI 三重交差直線 $\kappa_q \in [0.6400, 0.6415]$" if ja else r"Part XI triple line $\kappa_q \in [0.6400, 0.6415]$"))

    # G_2×F_4 SECTOR-LOCK レプトン側孤立窓 κ_1 ∈ [0.4700, 0.4965]
    ax.axvspan(0.4700, 0.4965, color="#bbdefb", alpha=0.65,
               label=(r"$G_2 \times F_4$ 孤立窓 $\kappa_1 \in [0.470, 0.497]$" if ja else r"$G_2 \times F_4$ isolated window $[0.470, 0.497]$"))
    ax.axhline(0.1179, color="#0d47a1", ls=":", lw=1.6,
               label=(r"参考: $\alpha_s(M_Z) = 0.1179 \pm 0.0009$" if ja else r"Ref: $\alpha_s(M_Z) = 0.1179 \pm 0.0009$"))

    # 交差中心 (κ_1 = 0.4832, κ_2 = 0.1182)
    ax.scatter([0.4832], [0.1182], s=110, marker="*", color="#000", zorder=8)
    ax.annotate(
        ("直線×孤立窓の交差\n" + r"$\kappa_2 \in [0.108, 0.128]$ (中心 $0.1182$)" + "\n※多安定ベイスンあり"
         if ja else
         "Line × window crossing\n" + r"$\kappa_2 \in [0.108, 0.128]$ (center $0.1182$)" + "\n*multistable basins"),
        xy=(0.4832, 0.1182), xytext=(0.498, 0.24),
        arrowprops=dict(arrowstyle="->", color="#000", lw=1.4),
        fontsize=7.8, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff8e1", ec="#ff8f00")
    )

    ax.set_xlim(0.36, 0.64)
    ax.set_ylim(0.0, 0.36)
    ax.set_xlabel(r"第 1 結合定数 $\kappa_1$（レプトン・ニュートリノ側 $C_2=0$）" if ja else r"1st coupling $\kappa_1$ (lepton/neutrino $C_2=0$)", fontsize=9.5)
    ax.set_ylabel(r"第 2 結合定数 $\kappa_2$（カラー–世代結合シフト）" if ja else r"2nd coupling $\kappa_2$ (color-generation shift)", fontsize=9.5)
    ax.set_title(
        r"(b) $(\kappa_1, \kappa_2)$ 平面の 1D 直線圧縮と $G_2 \times F_4$ 孤立窓交差"
        if ja else
        r"(b) 1D Line Collapse in $(\kappa_1, \kappa_2)$ & $G_2 \times F_4$ Isolated-Window Crossing",
        fontsize=9.7, fontweight="bold"
    )
    ax.grid(True, alpha=0.28)
    ax.legend(loc="upper right", fontsize=7.2, framealpha=0.94)

    fig.suptitle(
        "Part XI 中間検証 (2)：無パラメータ SECTOR-LOCK 三重拘束交差窓とレプトン側孤立窓候補"
        if ja else
        "Part XI Interim Verification (2): Parameter-Free SECTOR-LOCK Triple Intersection & Lepton Window Candidate",
        fontsize=10.9, fontweight="bold", y=0.99
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = f"results/fig_p11_triple_lock_and_lepton_window_{lang}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    os.makedirs("results", exist_ok=True)
    d_tri = np.load("results/tri_loop_part11_e8_triple_intersection_v0.npz")
    for lang in ["ja", "en"]:
        plot_fig1(lang)
        plot_fig2(lang, d_tri)


if __name__ == "__main__":
    main()
