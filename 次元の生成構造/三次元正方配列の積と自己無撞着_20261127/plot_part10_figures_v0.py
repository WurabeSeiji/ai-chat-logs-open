#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part X（第 3 手：J_3(O) 3 世代結晶 × 電弱連成による自発的 CP 破れ、PMNS/CKM 2 相分離、
第 2 結合定数 κ_2 の概略値、および第 3 ロック機構の必要性）用の図 2 種（日英計 4 枚）生成スクリプト。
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


def plot_fig1(lang, data):
    setup_font(lang)
    ja = (lang == "ja")
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.5), dpi=200)

    ks = data["kappas"]
    t12, t23, t13 = data["t12"], data["t23"], data["t13"]
    jcp, hier, qu = data["jcp"], data["hier"], data["q_u"]

    # (a) 混合角 (θ_12, θ_23, θ_13) の κ 依存性：PMNS 大混合相 vs CKM 小混合相
    ax = axes[0]
    ax.axvspan(0.35, 0.58, color="#e3f2fd", alpha=0.55, label=("PMNS 型大混合相 (C_2=0)" if ja else "PMNS large-mixing phase (C_2=0)"))
    ax.axvspan(0.625, 0.96, color="#ffebee", alpha=0.55, label=("CKM 型小混合・大階層相 (C_2=4/3)" if ja else "CKM small-mixing/hierarchy phase (C_2=4/3)"))
    ax.axvspan(0.637, 0.6415, color="#ffd54f", alpha=0.85, label=("Part IX 64D p=25 共鳴窓" if ja else "Part IX 64D p=25 window"))
    ax.axvline(0.625, color="#b71c1c", ls="--", lw=1.2)

    ax.plot(ks, t12, "-o", ms=4.5, lw=1.8, color="#1f77b4", label=r"$\theta_{12}$")
    ax.plot(ks, t23, "-s", ms=4.5, lw=1.8, color="#d62728", label=r"$\theta_{23}$")
    ax.plot(ks, t13, "-^", ms=4.5, lw=1.8, color="#2ca02c", label=r"$\theta_{13}$")

    ax.annotate(
        (r"$\Delta\kappa = \frac{4}{3}\kappa_2$" + "\n" + r"($\kappa_2 \approx 0.11\text{–}0.30$)" if ja else r"$\Delta\kappa = \frac{4}{3}\kappa_2$" + "\n" + r"($\kappa_2 \approx 0.11\text{–}0.30$)"),
        xy=(0.64, 52), xytext=(0.48, 52),
        arrowprops=dict(arrowstyle="<->", color="#000", lw=1.6),
        fontsize=8.3, fontweight="bold", ha="center", va="bottom",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fffde7", ec="#f57f17")
    )

    ax.set_xlim(0.34, 0.96)
    ax.set_ylim(-2, 88)
    ax.set_xlabel(r"実効結合定数 $\kappa_{\mathrm{eff}} = \kappa_1 + \kappa_2 C_2$（$J_{\mathrm{off}}$ 24D, $\tau=60$）" if ja else r"Effective coupling $\kappa_{\mathrm{eff}} = \kappa_1 + \kappa_2 C_2$ ($J_{\mathrm{off}}$ 24D, $\tau=60$)", fontsize=9.6)
    ax.set_ylabel(r"世代混合角 $\theta_{ij}$ [deg]" if ja else r"Generation mixing angles $\theta_{ij}$ [deg]", fontsize=9.8)
    ax.set_title(
        r"(a) 実 3 階テンソルからの PMNS 大混合相 vs CKM 小混合相の 2 相分離"
        if ja else
        r"(a) PMNS Large-Mixing vs. CKM Small-Mixing Two-Phase Split from Real 3D Tensor",
        fontsize=9.9, fontweight="bold"
    )
    ax.grid(True, alpha=0.28)
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.94)

    # (b) 自発的 CP 破れ |J_CP| と 3 世代質量階層 m_3/m_1 の対数遷移
    ax = axes[1]
    ax.axvspan(0.637, 0.6415, color="#ffd54f", alpha=0.85)
    ax.axvline(0.625, color="#b71c1c", ls="--", lw=1.2)
    ax.semilogy(ks, np.maximum(jcp, 1e-8), "-D", ms=5.0, lw=2.0, color="#9467bd",
                label=(r"自発 CP 破れ $|J_{\mathrm{CP}}|$（左軸）" if ja else r"Spontaneous $|J_{\mathrm{CP}}|$ (left axis)"))
    ax.axhline(3.08e-5, color="#4a148c", ls=":", lw=1.3,
               label=(r"CKM 実測 $|J_{\mathrm{CP}}| = 3.08\times 10^{-5}$" if ja else r"CKM exp. $|J_{\mathrm{CP}}| = 3.08\times 10^{-5}$"))
    ax.set_ylim(3e-6, 0.25)
    ax.set_ylabel(r"Jarlskog CP 不変量 $|J_{\mathrm{CP}}|$（対数軸）" if ja else r"Jarlskog CP invariant $|J_{\mathrm{CP}}|$ (log)", fontsize=9.6, color="#4a148c")

    ax2 = ax.twinx()
    ax2.semilogy(ks, np.maximum(hier, 1.0), "-o", ms=4.5, lw=1.8, color="#e65100",
                 label=(r"質量階層比 $m_3/m_1$（右軸）" if ja else r"Mass hierarchy $m_3/m_1$ (right axis)"))
    ax2.set_ylabel(r"3 世代質量階層比 $m_3 / m_1$（対数軸）" if ja else r"3-gen mass hierarchy $m_3 / m_1$ (log)", fontsize=9.6, color="#e65100")
    ax2.set_ylim(0.8, 1.0e5)

    ax.set_xlim(0.34, 0.96)
    ax.set_xlabel(r"実効結合定数 $\kappa_{\mathrm{eff}}$" if ja else r"Effective coupling $\kappa_{\mathrm{eff}}$", fontsize=9.6)
    ax.set_title(
        r"(b) 自発的 CP 破れ $|J_{\mathrm{CP}}|$（$10^{-2} \to 10^{-5}$）と質量階層（$10^4$ 倍）の同時転移"
        if ja else
        r"(b) Simultaneous Transition of $|J_{\mathrm{CP}}|$ ($10^{-2} \to 10^{-5}$) & Hierarchy ($10^4$x)",
        fontsize=9.8, fontweight="bold"
    )
    ax.grid(True, which="both", alpha=0.25)
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="lower left", fontsize=7.6, framealpha=0.94)

    fig.suptitle(
        "Part X 中間検証 (1)：$J_3(\\mathbb{O})$ 実テンソルからの自発 CP 破れと PMNS / CKM 2 相分離"
        if ja else
        "Part X Interim Verification (1): Spontaneous CP Violation & PMNS/CKM Two-Phase Split from Real $J_3(\\mathbb{O})$",
        fontsize=11.1, fontweight="bold", y=0.99
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = f"results/fig_p10_ckm_pmns_cp_transition_{lang}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def plot_fig2(lang):
    setup_font(lang)
    ja = (lang == "ja")
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=200)

    # (a) Part IX ゲージ共鳴窓と Part X 3 世代転移端の二重拘束重なりマップ
    ax = axes[0]
    ax.axvspan(0.622, 0.625, color="#42a5f5", alpha=0.45, label=("Part IX 10D p=24 窓 (κ=5/8)" if ja else "Part IX 10D p=24 window (κ=5/8)"))
    ax.axvspan(0.637, 0.6415, color="#ffd54f", alpha=0.80, label=("Part IX 64D p=25 共鳴窓 (2.08倍)" if ja else "Part IX 64D p=25 window (2.08x)"))
    ax.axvspan(0.640, 0.645, color="#ef5350", alpha=0.45, label=("Part X 3世代 CKM 転移端" if ja else "Part X 3-gen CKM transition edge"))

    # 3 世代 J_off の小出比 Q と ||Tri|| の代表点 ([GEN-3] より)
    k_pts = [0.585, 0.600, 0.615, 0.625, 0.635, 0.640, 0.645, 0.660, 0.700]
    q_pts = [0.3955, 0.3809, 0.5495, 0.3828, 0.4056, 0.3537, 0.9074, 0.9074, 0.9074]
    t_pts = [0.7665, 0.4191, 0.5928, 0.2387, 0.3006, 0.1680, 0.9947, 0.9947, 0.9947]

    ax.plot(k_pts, q_pts, "-o", ms=6.2, lw=2.0, color="#1f77b4", label=("3 世代小出比 Q(E)" if ja else "3-gen Koide ratio Q(E)"))
    ax.plot(k_pts, t_pts, "--s", ms=5.5, lw=1.8, color="#d62728", label=(r"3 世代 $\|\mathrm{Tri}\|$" if ja else r"3-gen $\|\mathrm{Tri}\|$"))
    ax.axhline(2.0 / 3.0, color="#2ca02c", ls=":", lw=1.5, label=("小出値 Q = 2/3 (境界通過のみ)" if ja else "Koide Q = 2/3 (crossed, not locked)"))

    ax.annotate(
        ("二重拘束の重なり\n" + r"$\kappa \approx 0.640$" if ja else "Double-constraint overlap\n" + r"$\kappa \approx 0.640$"),
        xy=(0.640, 0.667), xytext=(0.592, 0.80),
        arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=1.5),
        fontsize=8.3, fontweight="bold", color="#b71c1c",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ffebee", ec="#b71c1c")
    )

    ax.set_xlim(0.575, 0.710)
    ax.set_ylim(0.10, 1.08)
    ax.set_xlabel(r"結合定数 $\kappa$" if ja else r"Coupling constant $\kappa$", fontsize=9.8)
    ax.set_ylabel(r"小出比 $Q$ / $\|\mathrm{Tri}\|$" if ja else r"Koide $Q$ / $\|\mathrm{Tri}\|$", fontsize=9.8)
    ax.set_title(
        r"(a) Part IX ゲージ共鳴窓と Part X 3 世代転移端の重なり [GEN-3]"
        if ja else
        r"(a) Overlap of Part IX Gauge Resonance Window & Part X 3-Gen Transition Edge",
        fontsize=9.9, fontweight="bold"
    )
    ax.grid(True, alpha=0.28)
    ax.legend(loc="lower right", fontsize=7.2, framealpha=0.94)

    # (b) (κ_1, κ_2) 共存平面：PMNS (C_2=0) と CKM (C_2=4/3) の同時成立帯と第 3 ロック機構の役割
    ax = axes[1]
    k1_grid = np.linspace(0.35, 0.65, 200)
    # クォーク CKM 相条件: κ_1 + (4/3) κ_2 >= 0.625  =>  κ_2 >= 0.75*(0.625 - κ_1)
    # かつ κ_1 + (4/3) κ_2 <= 0.95  =>  κ_2 <= 0.75*(0.95 - κ_1)
    # かつ レプトン PMNS 相条件: 0.38 <= κ_1 <= 0.56
    k2_lo = 0.75 * np.maximum(0.625 - k1_grid, 0.0)
    k2_hi = 0.75 * np.maximum(0.95 - k1_grid, 0.0)
    k2_res = 0.75 * np.maximum(0.640 - k1_grid, 0.0)

    mask = (k1_grid >= 0.38) & (k1_grid <= 0.56)
    ax.fill_between(k1_grid[mask], k2_lo[mask], k2_hi[mask], color="#c8e6c9", alpha=0.75,
                    label=("PMNS + CKM 同時共存領域" if ja else "PMNS + CKM coexistence region"))
    ax.plot(k1_grid, k2_lo, "-", lw=1.8, color="#1b5e20", label=(r"下限 $\kappa_q = 5/8$" if ja else r"Lower bound $\kappa_q = 5/8$"))
    ax.plot(k1_grid, k2_res, "--", lw=1.8, color="#d62728", label=(r"共鳴窓線 $\kappa_q = 0.640$" if ja else r"Resonance line $\kappa_q = 0.640$"))
    ax.axhline(0.1179, color="#1f77b4", ls=":", lw=1.5, label=(r"参考: $\alpha_s(M_Z) \approx 0.1179$" if ja else r"Ref: $\alpha_s(M_Z) \approx 0.1179$"))

    # 交点 (κ_1 ≈ 0.483, κ_2 ≈ 0.118)
    ax.scatter([0.483], [0.1179], s=95, marker="*", color="#000", zorder=7)
    ax.annotate(
        ("共鳴交点近傍\n" + r"($\kappa_1 \approx 0.48,\; \kappa_2 \approx 0.12$)" + "\n※一意決定には第3ロック必須"
         if ja else
         "Near resonance crossing\n" + r"($\kappa_1 \approx 0.48,\; \kappa_2 \approx 0.12$)" + "\n*3rd lock needed for uniqueness"),
        xy=(0.483, 0.1179), xytext=(0.495, 0.30),
        arrowprops=dict(arrowstyle="->", color="#000", lw=1.3),
        fontsize=7.7, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff8e1", ec="#ff8f00")
    )

    ax.set_xlim(0.35, 0.64)
    ax.set_ylim(0.0, 0.45)
    ax.set_xlabel(r"第 1 結合定数 $\kappa_1$（レプトン・ニュートリノ側 $C_2=0$）" if ja else r"1st coupling $\kappa_1$ (lepton/neutrino $C_2=0$)", fontsize=9.5)
    ax.set_ylabel(r"第 2 結合定数 $\kappa_2$（カラー–世代結合シフト）" if ja else r"2nd coupling $\kappa_2$ (color-generation shift)", fontsize=9.5)
    ax.set_title(
        r"(b) $(\kappa_1, \kappa_2)$ 同時共存平面と第 3 ロック機構の必要性"
        if ja else
        r"(b) $(\kappa_1, \kappa_2)$ Coexistence Plane & Need for a 3rd Locking Mechanism",
        fontsize=9.9, fontweight="bold"
    )
    ax.grid(True, alpha=0.28)
    ax.legend(loc="upper left", fontsize=7.5, framealpha=0.94)

    fig.suptitle(
        "Part X 中間検証 (2)：二重拘束の重なり、第 2 結合定数 $\\kappa_2$ の概略値、および第 3 ロック境界"
        if ja else
        "Part X Interim Verification (2): Double-Constraint Overlap, Estimate of $\\kappa_2$, & 3rd-Lock Boundary",
        fontsize=11.0, fontweight="bold", y=0.99
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = f"results/fig_p10_double_constraint_and_kappa2_{lang}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    os.makedirs("results", exist_ok=True)
    data = np.load("results/tri_loop_part10_kappa2_coexistence_v0.npz")
    for lang in ["ja", "en"]:
        plot_fig1(lang, data)
        plot_fig2(lang)


if __name__ == "__main__":
    main()
