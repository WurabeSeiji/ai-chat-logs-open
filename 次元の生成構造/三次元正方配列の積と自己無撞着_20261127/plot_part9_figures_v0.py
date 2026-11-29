#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part IX（標準模型ゲージ構造定数の Tri(f) 厳密結晶定理・アーノルドの舌 m/n ロック窓・
フル 64D 共鳴窓と離散整数ラダー量子化・非線形 RG 走行）用の図 2 種（日英計 4 枚）生成スクリプト。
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
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.5), dpi=200)

    # (a) 10D 厳密閉包におけるアーノルドの舌（Farey 列 m/n ロック窓の悪魔の階段）
    ax = axes[0]
    tongues = [
        (0.6030, 0.6045, 23, "#1f77b4", "p=23"),
        (0.6220, 0.6250, 24, "#1f77b4", "p=24\n(κ=5/8)"),
        (0.6315, 0.6320, 49, "#9467bd", "49\n(24+25)"),
        (0.6370, 0.6415, 25, "#d62728", "p=25\n(64D検証)"),
        (0.6450, 0.6465, 51, "#9467bd", "51\n(25+26)"),
        (0.6490, 0.6555, 26, "#2ca02c", "p=26\n(倍加52)"),
        (0.6585, 0.6595, 27, "#2ca02c", "27"),
        (0.6660, 0.6780, 28, "#ff7f0e", "28"),
        (0.6875, 0.6875, 29, "#ff7f0e", "29"),
        (0.7040, 0.7040, 31, "#ff7f0e", "31"),
    ]
    for (ka, kb, p, col, lbl) in tongues:
        mid = 0.5 * (ka + kb)
        wid = max(kb - ka, 0.0018)
        eff_p = p if p <= 35 else p / 2.0  # Farey 2倍周期は基本周期位置＋星印で表示
        if p <= 35:
            ax.bar(mid, p, width=wid, color=col, edgecolor="#222", alpha=0.88)
            ax.text(mid, p + 0.6, lbl if ja else lbl.replace("64D検証", "64D test").replace("倍加", "2x="),
                    ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=col)
        else:
            ax.plot([mid], [p / 2.0], "*", ms=9.5, color=col, zorder=5)
            ax.text(mid, p / 2.0 - 2.3, f"Farey\np={p}", ha="center", va="top", fontsize=6.8, color=col, fontweight="bold")

    ax.axvspan(0.758, 0.772, color="#ffebee", alpha=0.85, label=("周期2転移窓 (<C2>→1.97)" if ja else "Period-2 transition (<C2>→1.97)"))
    ax.axvline(0.7605, color="#b71c1c", ls="--", lw=1.3)
    ax.text(0.761, 16.0, ("周期2転移\nκ∈[0.760,0.770]" if ja else "Period-2\nκ∈[0.760,0.770]"),
            fontsize=7.6, color="#b71c1c", fontweight="bold", rotation=90, ha="left", va="center")

    ax.set_xlim(0.595, 0.780)
    ax.set_ylim(0, 38)
    ax.set_xlabel(r"2 作用結合定数 $\kappa$（10D 厳密閉包, $\Delta\kappa=0.0005, \tau=2{,}000$）" if ja else r"Two-action coupling $\kappa$ (10D exact closure, $\Delta\kappa=0.0005, \tau=2{,}000$)", fontsize=9.5)
    ax.set_ylabel(r"ロック周期 $p$（$m/n$ 引き込み窓）" if ja else r"Locked period $p$ ($m/n$ Arnold tongues)", fontsize=9.8)
    ax.set_title(
        r"(a) 純粋 $\mathrm{Tri}(T)+\kappa$ に自発創発するアーノルドの舌（Farey 列）"
        if ja else
        r"(a) Emergent Arnold Tongues (Farey Staircase) in Pure $\mathrm{Tri}(T)+\kappa$",
        fontsize=10.1, fontweight="bold"
    )
    ax.grid(True, axis="y", alpha=0.28)
    ax.legend(loc="lower right", fontsize=8.0, framealpha=0.94)

    # (b) Tri(f) 3ボソン反遮蔽 (3:2:0) x 物質遮蔽 (1:1:1) の線形 vs 非線形 RG 軌道
    ax = axes[1]
    lams = np.array([1.5, 1.0, 0.0])
    c2_adj = 2.0 * lams

    def trace_rg(R_val, knl, n_steps=2000):
        x = np.array([40.0, 40.0, 40.0])
        sw_l, rat_l = [], []
        for _ in range(n_steps):
            a3, a2, a1 = 1.0 / x[0], 1.0 / x[1], 1.0 / x[2]
            sw2 = (3.0 * a1) / (3.0 * a1 + 5.0 * a2)
            aem_as = (a2 * sw2) / a3
            sw_l.append(sw2)
            rat_l.append(aem_as)
            dx = 0.01 * (1.0 - R_val * lams - knl * (c2_adj ** 2) / x)
            x = x + dx
            if np.any(x < 1.5):
                break
        return np.array(sw_l), np.array(rat_l)

    sw_lin, r_lin = trace_rg(1.5, 0.0, 2600)
    sw_nl, r_nl = trace_rg(1.5, 1.5, 2000)

    ax.plot(sw_lin, r_lin, "--", lw=2.0, color="#1f77b4",
            label=(r"線形 1-loop ($\kappa_{\mathrm{nl}}=0$, $B=1/2$ 固定)" if ja else r"Linear 1-loop ($\kappa_{\mathrm{nl}}=0$, $B=1/2$ fixed)"))
    ax.plot(sw_nl, r_nl, "-", lw=2.3, color="#d62728",
            label=(r"非線形 $\mathrm{Tri}(f)$ 自己帰還 ($R=\kappa_{\mathrm{nl}}=3/2$)" if ja else r"Nonlinear $\mathrm{Tri}(f)$ feedback ($R=\kappa_{\mathrm{nl}}=3/2$)"))
    ax.scatter([0.375], [0.375], s=80, color="#2ca02c", zorder=6, label=(r"UV 素の統一値 $(3/8, 3/8)$" if ja else r"UV bare unification $(3/8, 3/8)$"))
    ax.scatter([0.23122], [0.0663], s=110, marker="*", color="#000", zorder=7, label=(r"$M_Z$ 実測値 $(0.2312, 0.0663)$" if ja else r"$M_Z$ experimental $(0.2312, 0.0663)$"))

    ax.annotate("UV (1:1:1)", xy=(0.375, 0.375), xytext=(0.32, 0.355), fontsize=8.2, fontweight="bold", color="#1b5e20")
    ax.annotate(
        ("線形境界\n(0.231, 0.116)" if ja else "Linear wall\n(0.231, 0.116)"),
        xy=(0.2312, 0.1162), xytext=(0.245, 0.18),
        arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.2),
        fontsize=7.9, color="#0d47a1", fontweight="bold"
    )
    ax.annotate(
        (r"$M_Z$ 一致点 ($\tau=1694$)" + "\n(0.2312, 0.0666)" if ja else r"$M_Z$ match ($\tau=1694$)" + "\n(0.2312, 0.0666)"),
        xy=(0.2312, 0.0665), xytext=(0.265, 0.035),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.3),
        fontsize=7.9, color="#b71c1c", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="#ffebee", ec="#d62728")
    )

    ax.set_xlim(0.20, 0.40)
    ax.set_ylim(0.01, 0.41)
    ax.set_xlabel(r"弱混合角 $\sin^2\theta_W$" if ja else r"Weak mixing angle $\sin^2\theta_W$", fontsize=9.8)
    ax.set_ylabel(r"結合定数比 $\alpha_{\mathrm{em}} / \alpha_s$" if ja else r"Coupling ratio $\alpha_{\mathrm{em}} / \alpha_s$", fontsize=9.8)
    ax.set_title(
        r"(b) $\mathrm{Tri}(f)$ 反遮蔽 ($3:2:0$) × 物質遮蔽の RG 軌道"
        if ja else
        r"(b) RG Trajectory: $\mathrm{Tri}(f)$ Anti-Screening ($3:2:0$) vs. Matter Screening",
        fontsize=10.0, fontweight="bold"
    )
    ax.grid(True, alpha=0.28)
    ax.legend(loc="upper left", fontsize=7.7, framealpha=0.94)

    fig.suptitle(
        "Part IX 中間検証 (1)：純粋 $\\mathrm{Tri}(T)+\\kappa$ のアーノルドの舌と $\\mathrm{Tri}(f)$ 非線形 RG 走行"
        if ja else
        "Part IX Interim Verification (1): Emergent Arnold Tongues in $\\mathrm{Tri}(T)+\\kappa$ & Nonlinear $\\mathrm{Tri}(f)$ RG Flow",
        fontsize=11.1, fontweight="bold", y=0.99
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = f"results/fig_p9_arnold_tongues_and_trif_rg_{lang}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def plot_fig2(lang):
    setup_font(lang)
    ja = (lang == "ja")
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=200)

    # (a) フル 64D (SITE ロック, τ=800) の p=25 共鳴窓断面検証 [64D-1]
    ax = axes[0]
    ks = ["0.6240\n(p=24)", "0.6340\n(窓外左)" if ja else "0.6340\n(Left out)",
          "0.6395\n(p=25窓内)" if ja else "0.6395\n(p=25 IN)",
          "0.6440\n(窓外右)" if ja else "0.6440\n(Right out)", "0.7605\n(p=2)"]
    nPs = [0.04310, 0.03953, 0.08240, 0.04387, 0.06246]
    c2s = [0.5565, 1.1980, 0.3771, 0.6249, 1.0222]
    x = np.arange(len(ks))
    cols = ["#42a5f5", "#90a4ae", "#d62728", "#90a4ae", "#ff7f0e"]

    ax.bar(x, nPs, width=0.52, color=cols, edgecolor="#222", label=(r"平均 $\|\mathrm{Tri}\|$（左軸）" if ja else r"Mean $\|\mathrm{Tri}\|$ (left axis)"))
    for xi, v in zip(x, nPs):
        ax.text(xi, v + 0.0022, f"{v:.4f}", ha="center", va="bottom", fontsize=7.9,
                fontweight="bold" if xi == 2 else "normal", color="#b71c1c" if xi == 2 else "#222")

    ax2 = ax.twinx()
    ax2.plot(x, c2s, "-o", ms=7.0, lw=2.0, color="#1b5e20", label=(r"カシミール $\langle C_2\rangle$（右軸）" if ja else r"Casimir $\langle C_2\rangle$ (right axis)"))
    ax2.set_ylabel(r"カラーカシミール $\langle C_2\rangle$" if ja else r"Color Casimir $\langle C_2\rangle$", fontsize=9.5, color="#1b5e20")
    ax2.set_ylim(0, 1.55)

    ax.annotate(
        ("2.08 倍跳躍\nα3:α2:α1 = 4:2/3:1" if ja else "2.08x jump\nα3:α2:α1 = 4:2/3:1"),
        xy=(2.0, 0.084), xytext=(0.45, 0.089),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.4),
        fontsize=8.0, fontweight="bold", color="#b71c1c",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ffebee", ec="#d62728")
    )

    ax.set_xticks(x)
    ax.set_xticklabels(ks, fontsize=8.2)
    ax.set_ylim(0, 0.105)
    ax.set_ylabel(r"フル 64D 平均 $\|\mathrm{Tri}\|(\tau=800)$" if ja else r"Full 64D mean $\|\mathrm{Tri}\|(\tau=800)$", fontsize=9.8)
    ax.set_title(
        r"(a) フル 64D (`SITE` ロック) での `p=25` 鋭い共鳴窓断面 [64D-1]"
        if ja else
        r"(a) Sharp `p=25` Resonance Window Cross-Section in Full 64D (`SITE` Lock)",
        fontsize=9.9, fontweight="bold"
    )
    ax.grid(True, axis="y", alpha=0.28)
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper right", fontsize=7.6, framealpha=0.94)

    # (b) フル 64D 離散整数ラダー量子化ロック (n=1,2,3,6) と下向き M_Z 境界
    ax = axes[1]
    n_cont = np.linspace(1.0, 7.5, 100)
    sw_ladder = (3.0 * n_cont) / (6.0 * n_cont + 2.0)
    ax.plot(n_cont, sw_ladder, "-", lw=2.0, color="#1f77b4",
            label=(r"離散ラダー理論曲線 $\sin^2\theta_W = \frac{3n}{6n+2}$" if ja else r"Discrete ladder $\sin^2\theta_W = \frac{3n}{6n+2}$"))

    pts_n = [1, 2, 3, 6]
    pts_sw = [0.3750, 0.4286, 0.4500, 0.4737]
    pts_lbl = ["n=1 (UV)\n3/8", "n=2\n3/7", "n=3\n9/20", "n=6 (p=25窓)\n9/19" if ja else "n=6 (p=25)\n9/19"]
    ax.scatter(pts_n, pts_sw, s=85, color="#d62728", zorder=6,
               label=(r"フル 64D 実測ロック点 ([64D-1, 2])" if ja else r"Full 64D measured locked states ([64D-1, 2])"))
    for ni, swi, lb in zip(pts_n, pts_sw, pts_lbl):
        ax.text(ni, swi + 0.015, lb, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#b71c1c")

    ax.axhline(0.23122, color="#2ca02c", ls="--", lw=1.6,
               label=(r"$M_Z$ 実測値 $\sin^2\theta_W = 0.2312$（下向き境界）" if ja else r"$M_Z$ exp. $\sin^2\theta_W = 0.2312$ (downward boundary)"))
    ax.text(4.2, 0.245,
            ("未解決境界：1 世代 64D 単体は上側ラダーへ量子化\n→ 3 世代 $J_3(\\mathbb{O})$ / $E_8$ との二重拘束が必須"
             if ja else
             "Open boundary: 1-gen 64D alone quantizes upward\n→ Double constraint with 3-gen $J_3(\\mathbb{O})$ / $E_8$ needed"),
            ha="center", va="bottom", fontsize=7.8, color="#1b5e20",
            bbox=dict(boxstyle="round,pad=0.28", fc="#e8f5e9", ec="#2ca02c"))

    ax.set_xlim(0.5, 7.2)
    ax.set_ylim(0.18, 0.56)
    ax.set_xlabel(r"有効強弱比 $n = \alpha_3 / \alpha_2$（整数量子化ラダー）" if ja else r"Effective ratio $n = \alpha_3 / \alpha_2$ (quantized integer ladder)", fontsize=9.8)
    ax.set_ylabel(r"有効弱混合角 $\sin^2\theta_W$" if ja else r"Effective weak mixing angle $\sin^2\theta_W$", fontsize=9.8)
    ax.set_title(
        r"(b) フル 64D 離散整数ラダー量子化 ($n=2,3,6$) と $M_Z$ 境界"
        if ja else
        r"(b) Full 64D Discrete Integer Ladder Quantization ($n=2,3,6$) & $M_Z$ Boundary",
        fontsize=10.0, fontweight="bold"
    )
    ax.grid(True, alpha=0.28)
    ax.legend(loc="center right", fontsize=7.7, framealpha=0.94)

    fig.suptitle(
        "Part IX 中間検証 (2)：フル 64D 鋭い共鳴窓、離散整数ラダー量子化ロック、および二重拘束境界"
        if ja else
        "Part IX Interim Verification (2): Full 64D Sharp Resonance Window, Discrete Integer Ladder, & Double-Constraint Boundary",
        fontsize=11.0, fontweight="bold", y=0.99
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = f"results/fig_p9_64d_resonance_and_ladder_{lang}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    os.makedirs("results", exist_ok=True)
    for lang in ["ja", "en"]:
        plot_fig1(lang)
        plot_fig2(lang)


if __name__ == "__main__":
    main()
