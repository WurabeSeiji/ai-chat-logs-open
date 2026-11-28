#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part VIII（純粋 SU(3)_C 多殻カラー閉じ込め・2 作用結合定数 κ 相図・局所ファイバーロックによる
q-qbar 引力/斥力反転）用の図 2 種（日英計 4 枚）生成スクリプト。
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

    kappas = data["kappas"]
    kc1 = float(data["kc1"])
    kc2 = float(data["kc2"])

    # (a) κ ∈ [0.02, 1.00] 厳密相図
    ax = axes[0]
    ax.axvspan(0.0, kc1, color="#e8f5e9", alpha=0.55, label=("静止不動点相 (安定)" if ja else "Stationary fixed-point phase"))
    ax.axvspan(kc1, kc2, color="#fff3e0", alpha=0.75, label=("グルーオン単独不安定窓" if ja else "Gluon-only unstable window"))
    ax.axvspan(kc2, 1.02, color="#ffebee", alpha=0.65, label=("周期2転移相 (強結合)" if ja else "Period-2 transition phase"))

    ax.axhline(1.0, color="#333", ls="--", lw=1.1, alpha=0.8)
    ax.axvline(kc1, color="#e65100", ls=":", lw=1.3)
    ax.axvline(kc2, color="#b71c1c", ls=":", lw=1.3)

    ax.plot(kappas, data["mu_1_meson"], "-o", ms=3.2, lw=1.8, color="#1f77b4", label=r"`1_meson` ($C_2=0$)")
    ax.plot(kappas, data["mu_8_sym_T3"], "--s", ms=2.8, lw=1.4, color="#2ca02c", label=r"`8_sym_T3` ($C_2=3$)")
    ax.plot(kappas, data["mu_3_quark"], "-^", ms=3.4, lw=1.8, color="#9467bd", label=r"`3_quark` ($C_2=4/3$)")
    ax.plot(kappas, data["mu_8_gluon_T3"], "-D", ms=3.4, lw=2.0, color="#d62728", label=r"`8_gluon_T3` ($C_2=3$)")

    # 厳密線形則ガイド
    k_lin = np.linspace(0.02, 0.55, 30)
    ax.plot(k_lin, 1.0 - 0.8 * k_lin, ":", lw=1.4, color="#0d47a1", alpha=0.9)
    k_lin2 = np.linspace(0.02, 0.35, 20)
    ax.plot(k_lin2, 1.0 - 1.6 * k_lin2, ":", lw=1.4, color="#880e4f", alpha=0.9)

    ax.text(0.18, 0.87, r"$1 - \frac{4}{5}\kappa$", fontsize=8.8, color="#0d47a1", fontweight="bold")
    ax.text(0.16, 0.58, r"$1 - \frac{8}{5}\kappa$", fontsize=8.8, color="#880e4f", fontweight="bold")
    ax.text(kc1 - 0.015, 1.50, rf"$\kappa_{{c,1}}={kc1:.3f}$", rotation=90, ha="right", va="top", fontsize=8.2, color="#e65100", fontweight="bold")
    ax.text(kc2 + 0.01, 1.50, rf"$\kappa_{{c,2}}={kc2:.3f}$", rotation=90, ha="left", va="top", fontsize=8.2, color="#b71c1c", fontweight="bold")

    ax.set_xlim(0.0, 1.02)
    ax.set_ylim(0.42, 1.65)
    ax.set_xlabel(r"2 作用結合定数 $\kappa$（$(1-\kappa)T + \kappa\,\widehat{\mathrm{Tri}}(T)$）" if ja else r"Two-action coupling $\kappa$ ($(1-\kappa)T + \kappa\,\widehat{\mathrm{Tri}}(T)$)", fontsize=9.8)
    ax.set_ylabel(r"1 ステップ漸近成長率 $\mu(R; \kappa)$" if ja else r"1-step asymptotic growth rate $\mu(R; \kappa)$", fontsize=9.8)
    ax.set_title(
        r"(a) 純粋 $O_8$ ($K=0$) の 2 作用結合 $\kappa$ 厳密相図"
        if ja else
        r"(a) Exact $\kappa$ Phase Diagram on Pure $O_8$ ($K=0$)",
        fontsize=10.3, fontweight="bold"
    )
    ax.grid(True, alpha=0.28)
    ax.legend(loc="upper left", fontsize=7.4, ncol=2, framealpha=0.94)

    # (b) κ=1 純粋 Tri(T) の厳密有理ヤコビアンと不安定性選別 [QCD-4]
    ax = axes[1]
    reps = ["1_meson\n($C_2=0$)", "1_lep\n($C_2=0$)", "8_sym\n($C_2=3$)", "8_gluon_T3\n($C_2=3$)", "3_quark\n($C_2=4/3$)"]
    mu_k0 = [0.682274, 0.904993, 0.931561, 1.067029, 1.089193]
    ov_k0 = [0.295019, 19.0/27.0, 7.0/9.0, 5.0/9.0, 5.0/6.0]
    rat_lbl = ["0.295", "19/27", "7/9", "5/9", "5/6"]
    x = np.arange(len(reps))
    w = 0.36
    cols_mu = ["#1f77b4", "#42a5f5", "#2ca02c", "#d62728", "#9467bd"]
    b1 = ax.bar(x - w/2, mu_k0, width=w, color=cols_mu, edgecolor="#222", label=(r"安定性指標 $\sqrt{\|L_2(P)\|}$" if ja else r"Stability $\sqrt{\|L_2(P)\|}$"))
    b2 = ax.bar(x + w/2, ov_k0, width=w, color="#cfd8dc", edgecolor="#455a64", hatch="//", label=(r"2-step 内積 $\langle P, L_2(P)\rangle$" if ja else r"2-step overlap $\langle P, L_2(P)\rangle$"))
    ax.axhline(1.0, color="#b71c1c", ls="--", lw=1.3, label=(r"不安定臨界線 $= 1.0$" if ja else r"Instability threshold $= 1.0$"))

    for xi, m, o, rl in zip(x, mu_k0, ov_k0, rat_lbl):
        ax.text(xi - w/2, m + 0.018, f"{m:.3f}", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#b71c1c" if m > 1.0 else "#222")
        ax.text(xi + w/2, o + 0.018, rl, ha="center", va="bottom", fontsize=7.9, color="#37474f")

    ax.set_xticks(x)
    ax.set_xticklabels(reps, fontsize=8.4)
    ax.set_ylim(0.0, 1.28)
    ax.set_ylabel(r"ヤコビアン指標値（$\kappa=1$, 純粋 $O_8$）" if ja else r"Jacobian metric ($\kappa=1$, pure $O_8$)", fontsize=9.8)
    ax.set_title(
        r"(b) 純粋 $\mathrm{Tri}(T)$ ($\kappa=1$) の厳密有理スペクトルと孤立カラー不安定性"
        if ja else
        r"(b) Exact Rational Spectrum & Isolated-Color Instability at $\kappa=1$",
        fontsize=10.2, fontweight="bold"
    )
    ax.grid(True, axis="y", alpha=0.28)
    ax.legend(loc="upper left", fontsize=7.9, framealpha=0.94)

    fig.suptitle(
        "Part VIII 検証 (1)：純粋 $SU(3)_C$ の 2 作用結合 $\\kappa$ 相図と厳密有理ヤコビアンスペクトル"
        if ja else
        "Part VIII Verification (1): Two-Action Coupling $\\kappa$ Phase Diagram & Exact Rational Spectrum in Pure $SU(3)_C$",
        fontsize=11.4, fontweight="bold", y=0.99
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = f"results/fig_p8_kappa_phase_and_rational_gaps_{lang}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def plot_fig2(lang):
    setup_font(lang)
    ja = (lang == "ja")
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=200)

    # (a) 多殻カシミール密度 <C_2>(d) の殻深さ d 依存性（指数コア捕捉 vs 全殻フラックス展開）
    ax = axes[0]
    d3 = np.array([0, 1, 2, 3])
    c2_k3_k1 = np.array([2.891, 1.962e-4, 2.561e-7, 1.847e-10])
    d2 = np.array([0, 1, 2])
    c2_k2_k05 = np.array([0.7343, 0.5104, 0.5114])
    c2_k2_k02 = np.array([5.758e-3, 2.098e-4, 1.097e-4])

    ax.semilogy(d3, c2_k3_k1, "-o", ms=7.0, lw=2.2, color="#d62728",
                label=(r"$\kappa=1.00$ ($K=3, N=4096$): 指数コア捕捉 $\sim 10^{-3d}$" if ja else r"$\kappa=1.00$ ($K=3, N=4096$): exp. core trapping $\sim 10^{-3d}$"))
    ax.semilogy(d2, c2_k2_k05, "-s", ms=7.0, lw=2.2, color="#1f77b4",
                label=(r"$\kappa=0.50$ ($K=2, N=512$): 1点崩壊回避・全殻展開" if ja else r"$\kappa=0.50$ ($K=2, N=512$): full-shell flux expansion"))
    ax.semilogy(d2, c2_k2_k02, "--^", ms=6.2, lw=1.7, color="#2ca02c",
                label=(r"$\kappa=0.20$ ($K=2, N=512$): 弱結合遮蔽相" if ja else r"$\kappa=0.20$ ($K=2, N=512$): weak-coupling screening"))

    for xi, yi in zip(d3, c2_k3_k1):
        ax.text(xi + 0.06, yi * 1.45, f"{yi:.2e}", fontsize=7.6, color="#b71c1c")
    for xi, yi in zip(d2, c2_k2_k05):
        ax.text(xi + 0.05, yi * 1.35, f"{yi:.3f}", fontsize=7.8, color="#0d47a1", fontweight="bold")

    ax.set_xticks([0, 1, 2, 3])
    ax.set_xlim(-0.2, 3.35)
    ax.set_ylim(3e-11, 20.0)
    ax.set_xlabel(r"中心からの殻深さ $d$（ハミング距離）" if ja else r"Shell depth $d$ from center (Hamming distance)", fontsize=9.8)
    ax.set_ylabel(r"局所カラーカシミール密度 $\langle C_2 \rangle(d)$（対数軸）" if ja else r"Local color Casimir density $\langle C_2 \rangle(d)$ (log)", fontsize=9.8)
    ax.set_title(
        r"(a) `8_gluon_T3` の多殻カシミール分布：$\kappa=1$ 指数捕捉 vs $\kappa=0.5$ 全殻展開"
        if ja else
        r"(a) Multi-Shell Casimir Profile of `8_gluon_T3`: $\kappa=1$ Trapping vs $\kappa=0.5$ Expansion",
        fontsize=10.0, fontweight="bold"
    )
    ax.grid(True, which="both", alpha=0.28)
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.94)

    # (b) K=1 (64D) 2 サイト q-qbar 分離：SITE 局所ファイバーロックによる引力/斥力反転 [LOCK-2]
    ax = axes[1]
    cats = [
        ("GLOBAL\n1重項 (1)" if ja else "GLOBAL\nSinglet (1)"),
        ("GLOBAL\n8重項 (8)" if ja else "GLOBAL\nOctet (8)"),
        ("SITE ロック\n1重項 (1)" if ja else "SITE Lock\nSinglet (1)"),
        ("SITE ロック\n8重項 (8)" if ja else "SITE Lock\nOctet (8)"),
    ]
    d0_vals = [0.166577, 0.499711, 0.058403, 0.023240]
    d1_vals = [0.011753, 0.345346, 0.020926, 0.056556]
    x = np.arange(len(cats))
    w = 0.35
    ax.bar(x - w/2, d0_vals, width=w, color="#1f77b4", edgecolor="#222", label=r"同一サイト $d=0$ ($A=B=0$)" if ja else r"Same site $d=0$ ($A=B=0$)")
    ax.bar(x + w/2, d1_vals, width=w, color="#ff7f0e", edgecolor="#222", label=r"分離サイト $d=1$ ($A=0, B=1$)" if ja else r"Separated $d=1$ ($A=0, B=1$)")
    ax.axvline(1.5, color="#555", ls="--", lw=1.2)

    for xi, v0, v1 in zip(x, d0_vals, d1_vals):
        ax.text(xi - w/2, v0 + 0.012, f"{v0:.3f}", ha="center", va="bottom", fontsize=7.7, color="#0d47a1")
        ax.text(xi + w/2, v1 + 0.012, f"{v1:.3f}", ha="center", va="bottom", fontsize=7.7, color="#e65100")

    ax.annotate(
        ("2.79倍低下\n(引力・束縛)" if ja else "2.79x drop\n(Attractive)"),
        xy=(2.0, 0.068), xytext=(1.68, 0.24),
        arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.4),
        fontsize=8.2, fontweight="bold", color="#0d47a1",
        bbox=dict(boxstyle="round,pad=0.25", fc="#e3f2fd", ec="#1f77b4")
    )
    ax.annotate(
        ("2.43倍上昇\n(斥力・反発)" if ja else "2.43x rise\n(Repulsive)"),
        xy=(3.15, 0.068), xytext=(2.62, 0.34),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.4),
        fontsize=8.2, fontweight="bold", color="#b71c1c",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ffebee", ec="#d62728")
    )

    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.4)
    ax.set_ylim(0.0, 0.58)
    ax.set_ylabel(r"非線形自己結合強度 $\|\mathrm{Tri}(U)\|(\tau=40)$" if ja else r"Nonlinear self-coupling $\|\mathrm{Tri}(U)\|(\tau=40)$", fontsize=9.8)
    ax.set_title(
        r"(b) $q\bar{q}$ 分離 ($d=0 \leftrightarrow 1$, $\kappa=0.20$)：SITE ロックによる引力/斥力反転"
        if ja else
        r"(b) $q\bar{q}$ Separation ($d=0 \leftrightarrow 1$, $\kappa=0.20$): Attraction/Repulsion Reversal",
        fontsize=9.9, fontweight="bold"
    )
    ax.grid(True, axis="y", alpha=0.28)
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    fig.suptitle(
        "Part VIII 検証 (2)：多殻カラーカシミール閉じ込めと局所ファイバーロックによる $q\\bar{q}$ 引力／斥力反転"
        if ja else
        "Part VIII Verification (2): Multi-Shell Color Casimir Confinement & Local-Fiber-Lock $q\\bar{q}$ Attraction/Repulsion Reversal",
        fontsize=11.1, fontweight="bold", y=0.99
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = f"results/fig_p8_confinement_and_qqbar_reversal_{lang}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    os.makedirs("results", exist_ok=True)
    data = np.load("results/tri_loop_part8_kappa_phase_sweep_v0.npz")
    for lang in ["ja", "en"]:
        plot_fig1(lang, data)
        plot_fig2(lang)


if __name__ == "__main__":
    main()
