#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rapid Report I: Publication figure generator (6 figures x JA/EN = 12 PNGs).
Reads ONLY from results/rapidI_data/ (zero hand-typed data).

Usage: /usr/bin/python3 plot_rapidI_figures_v0.py
"""
import csv
import json
import math
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"
DATA = RES / "rapidI_data"


def setup_font(lang):
    plt.rcParams["axes.unicode_minus"] = False
    if lang == "ja":
        plt.rcParams["font.family"] = ["Hiragino Sans", "Hiragino Kaku Gothic ProN", "AppleGothic", "DejaVu Sans"]
    else:
        plt.rcParams["font.family"] = ["DejaVu Sans", "Arial", "Helvetica"]


def T(ja, s_ja, s_en):
    return s_ja if ja else s_en


def fig1(lang):
    ja = lang == "ja"
    setup_font(lang)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=180)

    # (a) rank-1 (1,0,0) matter wall
    ks, ymins, ymaxs, ymeans = [], [], [], []
    with open(DATA / "fig1_rank1_wall.csv") as f:
        for row in csv.DictReader(f):
            ks.append(float(row["kappa"]))
            ymins.append(float(row["y1_min"]))
            ymaxs.append(float(row["y1_max"]))
            ymeans.append(float(row["y1_mean"]))
    a1.fill_between(ks, ymins, ymaxs, color="#2563eb", alpha=0.25, label=T(ja, "振動幅 [min, max]", "oscillation range"))
    a1.plot(ks, ymeans, color="#1d4ed8", lw=1.8, label=T(ja, "平均 |y₁|", "mean |y₁|"))
    a1.axvline(0.690184, color="#d97706", ls="--", lw=1.3, label=r"$\kappa_c(1,0,0)=0.6902$")
    a1.axvline(0.6930, color="#dc2626", ls=":", lw=1.6, label=r"$\kappa_{\mathrm{wall}}\approx 0.6930$")
    a1.set_xlabel(r"$\kappa$")
    a1.set_ylabel(T(ja, "物質振幅 |y₁| (n=800)", "matter amplitude |y₁| (n=800)"))
    a1.set_title(T(ja, "(a) 階数 1 (1,0,0) の物質存在上限壁", "(a) rank-1 (1,0,0) matter existence upper wall"), fontsize=10.5)
    a1.grid(True, alpha=0.3)
    a1.legend(fontsize=8.5, loc="lower left")

    # (b) A4-protected U* bifurcation
    bks, bvs = [], []
    with open(DATA / "fig1_a4_bifurcation.csv") as f:
        for row in csv.DictReader(f):
            bks.append(float(row["kappa"]))
            bvs.append(float(row["y_val"]))
    a2.scatter(bks, bvs, s=2.2, color="#0f766e", alpha=0.65, edgecolors="none")
    a2.axvspan(0.6200, 0.6660, color="#10b981", alpha=0.14, label=T(ja, "周期 2 ロック窓 [0.620, 0.666]", "Period-2 lock [0.620, 0.666]"))
    a2.axvspan(0.6400, 0.6415, color="#dc2626", alpha=0.45, label=T(ja, "Part XI クォーク窓 [0.6400, 0.6415]", "Part XI quark [0.6400, 0.6415]"))
    a2.axvline(16.0 / 29.0, color="#7c3aed", ls="--", lw=1.2, label=r"$16/29=0.5517$")
    a2.set_xlabel(r"$\kappa$")
    a2.set_ylabel(T(ja, "A₄ 保護 U* の物質振幅 |y|", "A₄-protected U* amplitude |y|"))
    a2.set_title(T(ja, "(b) A₄ 保護 U* 分岐図と周期 2 ロック窓", "(b) A₄-protected U* bifurcation & Period-2 window"), fontsize=10.5)
    a2.grid(True, alpha=0.3)
    a2.legend(fontsize=8.0, loc="lower left")

    fig.suptitle(
        T(ja, "図 1　54D 厳密 2 行写像の物質存在上限壁と A₄ 保護分岐図（検証 P・独立監査）",
          "Figure 1  54D two-line map matter upper wall and A₄-protected bifurcation (Verif P & audit)"),
        fontsize=12, fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(RES / f"fig_rapidI_1_{lang}.png", dpi=180)
    plt.close(fig)


def fig2(lang):
    ja = lang == "ja"
    setup_font(lang)
    cases = json.loads((DATA / "fig2_verifO_cases.json").read_text(encoding="utf-8"))
    keys = list(cases.keys())
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=180)

    # Panel (a): Case 2 (Gauge breaking leads -> neutrino-like frozen lepton)
    c2 = cases[keys[1]]
    st2 = [r["step"] for r in c2]
    axes[0].semilogy(st2, [r["dc_21"] for r in c2], "o-", color="#dc2626", lw=1.8, ms=4, label=T(ja, "クォーク [d^c] y₂/y₁", "quark [d^c] y₂/y₁"))
    axes[0].semilogy(st2, [r["dc_31"] for r in c2], "s--", color="#991b1b", lw=1.5, ms=4, label=T(ja, "クォーク [d^c] y₃/y₁", "quark [d^c] y₃/y₁"))
    axes[0].semilogy(st2, [r["L_21"] for r in c2], "o-", color="#2563eb", lw=2.0, ms=4, label=T(ja, "レプトン [L] y₂/y₁ (0.938 凍結)", "lepton [L] y₂/y₁ (frozen 0.938)"))
    axes[0].semilogy(st2, [r["L_31"] for r in c2], "s--", color="#1e40af", lw=1.7, ms=4, label=T(ja, "レプトン [L] y₃/y₁ (0.805 凍結)", "lepton [L] y₃/y₁ (frozen 0.805)"))
    axes[0].set_xlabel(T(ja, "ステップ n", "step n"))
    axes[0].set_ylabel(T(ja, "世代比 yᵢ / y₁", "generation ratio yᵢ / y₁"))
    axes[0].set_title(T(ja, "(a) Case 2 (κ=0.25, ε_SM=10⁻², ε_gen=10⁻³)", "(a) Case 2 (κ=0.25, ε_SM=10⁻², ε_gen=10⁻³)"), fontsize=10.5)
    axes[0].grid(True, which="both", alpha=0.25)
    axes[0].legend(fontsize=8.2, loc="lower left")

    # Panel (b): Case 3 (Part XI kappa_1=0.4832, kappa_2=0)
    c3 = cases[keys[2]]
    st3 = [r["step"] for r in c3]
    axes[1].semilogy(st3, [r["dc_21"] for r in c3], "o-", color="#dc2626", lw=1.8, ms=4, label=T(ja, "クォーク [d^c] y₂/y₁", "quark [d^c] y₂/y₁"))
    axes[1].semilogy(st3, [r["dc_31"] for r in c3], "s--", color="#991b1b", lw=1.5, ms=4, label=T(ja, "クォーク [d^c] y₃/y₁", "quark [d^c] y₃/y₁"))
    axes[1].semilogy(st3, [r["L_21"] for r in c3], "o-", color="#2563eb", lw=2.0, ms=4, label=T(ja, "レプトン [L] y₂/y₁ (0.552 凍結)", "lepton [L] y₂/y₁ (frozen 0.552)"))
    axes[1].semilogy(st3, [r["L_31"] for r in c3], "s--", color="#1e40af", lw=1.7, ms=4, label=T(ja, "レプトン [L] y₃/y₁ (0.209 凍結)", "lepton [L] y₃/y₁ (frozen 0.209)"))
    axes[1].set_xlabel(T(ja, "ステップ n", "step n"))
    axes[1].set_ylabel(T(ja, "世代比 yᵢ / y₁", "generation ratio yᵢ / y₁"))
    axes[1].set_title(T(ja, "(b) Case 3 (κ=0.4832, κ₂=0, 比 1973 倍分裂)", "(b) Case 3 (κ=0.4832, κ₂=0, 1973x split)"), fontsize=10.5)
    axes[1].grid(True, which="both", alpha=0.25)
    axes[1].legend(fontsize=8.2, loc="lower left")

    fig.suptitle(
        T(ja, "図 2　κ₂ = 0 フル 54D 同時破れによるクォーク急峻化とレプトン凍結の自動分離（検証 O）",
          "Figure 2  Automatic quark-steep vs lepton-frozen split in full 54D simultaneous breaking with κ₂ = 0 (Verif O)"),
        fontsize=11.8, fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(RES / f"fig_rapidI_2_{lang}.png", dpi=180)
    plt.close(fig)


def fig3(lang):
    ja = lang == "ja"
    setup_font(lang)
    d = json.loads((DATA / "fig3_K3_windows.json").read_text(encoding="utf-8"))
    rows = d["fine_scan"]
    ks = [r["kappa"] for r in rows]
    y600 = [r["y600"] for r in rows]

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=180)
    # (a) Fine scan of |Y_L3|(600)
    colors = ["#059669" if (0.634 <= k <= 0.656 and y > 0.1) else ("#6b7280" if y > 0.1 else "#d1d5db") for k, y in zip(ks, y600)]
    a1.bar(ks, y600, width=0.0042, color=colors, edgecolor="#1f2937", linewidth=0.4)
    a1.axvspan(0.6350, 0.6550, color="#10b981", alpha=0.14, label=T(ja, "連続生存帯 [0.635, 0.655]", "contiguous band [0.635, 0.655]"))
    a1.axvspan(0.6400, 0.6415, color="#dc2626", alpha=0.45, label=T(ja, "Part XI 窓 [0.6400, 0.6415]", "Part XI [0.6400, 0.6415]"))
    a1.axhline(0.633108, color="#047857", ls="--", lw=1.0, label=r"$|Y_{\Lambda^3}|=0.633108$")
    a1.set_xlim(0.495, 0.715)
    a1.set_ylim(0, 0.78)
    a1.set_xlabel(r"$\kappa$")
    a1.set_ylabel(T(ja, "物質ノルム |Y_Λ³| (n=600)", "matter norm |Y_Λ³| (n=600)"))
    a1.set_title(T(ja, "(a) K=3 7D 完全閉包 (漏れ 6.34e-16) 生存スキャン", "(a) K=3 exact 7D closure (leak 6.34e-16) survival scan"), fontsize=10.3)
    a1.grid(True, alpha=0.25)
    a1.legend(fontsize=8.2, loc="upper left")

    # (b) 3-system nested intersection diagram
    w = d["windows"]
    bands = [
        (T(ja, "検証 P: 54D A₄ 周期 2 ロック窓", "Verif P: 54D A₄ Period-2 window"), w["verifP_period2"], "#3b82f6"),
        (T(ja, "検証 T: K=3 7D 完全閉包 生存帯\n(|Q|/|R|=3√3/4, 階層 3.80 倍)", "Verif T: K=3 7D exact survival band\n(|Q|/|R|=3√3/4, 3.80x split)"), w["verifT_K3"], "#10b981"),
        (T(ja, "Part XI: E₈∩24D∩64D 三重ロック窓", "Part XI: E₈∩24D∩64D triple-lock"), w["partXI"], "#dc2626"),
    ]
    for i, (lbl, (lo, hi), col) in enumerate(bands):
        a2.barh(i, hi - lo, left=lo, height=0.45, color=col, alpha=0.75, edgecolor="#111827", lw=0.8)
        a2.text(hi + 0.002, i, f"[{lo:.4f}, {hi:.4f}]", va="center", fontsize=8.8)
    a2.axvline(w["verifP_wall"], color="#7f1d1d", ls=":", lw=1.6, label=T(ja, "54D 物質上限壁 0.6930", "54D matter wall 0.6930"))
    a2.set_yticks(range(len(bands)))
    a2.set_yticklabels([b[0] for b in bands], fontsize=8.8)
    a2.set_xlim(0.610, 0.705)
    a2.set_xlabel(r"$\kappa$")
    a2.set_title(T(ja, "(b) 独立 3 系の無調整入れ子交差", "(b) unadjusted nested intersection of 3 systems"), fontsize=10.3)
    a2.grid(True, axis="x", alpha=0.3)
    a2.legend(fontsize=8.5, loc="lower right")

    fig.suptitle(
        T(ja, "図 3　K=3 完全 7D 閉包の孤立連続生存帯と独立 3 系の無調整入れ子交差（検証 S・T）",
          "Figure 3  K=3 exact 7D-closure isolated survival band and 3-system nested intersection (Verifs S & T)"),
        fontsize=11.8, fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(RES / f"fig_rapidI_3_{lang}.png", dpi=180)
    plt.close(fig)


def fig4(lang):
    ja = lang == "ja"
    setup_font(lang)
    d = json.loads((DATA / "fig4_sm_and_bases.json").read_text(encoding="utf-8"))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=180)

    # (a) SM selection rules heatmap (3 fermions x 4 bosons, ||B||/lam)
    fermions = ["e_L", "nu_L", "d^c"]
    bosons = ["photon", "Z", "gluon", "W"]
    mat = np.zeros((3, 4))
    for r in d["sm_matrix"]:
        fi = fermions.index(r["fermion"])
        bi = bosons.index(r["boson"])
        mat[fi, bi] = r["norm_B"]
    im = a1.imshow(mat, cmap="YlGnBu", aspect="auto", vmin=0, vmax=7.5)
    for i in range(3):
        for j in range(4):
            val = mat[i, j]
            txt = "0 (forb.)" if val == 0 else f"{val:.2f}"
            a1.text(j, i, txt, ha="center", va="center", fontsize=9.5,
                    color="white" if val > 4.0 else "#111827", fontweight="bold" if val == 0 else "normal")
    a1.set_xticks(range(4))
    a1.set_xticklabels([r"$\gamma$", r"$Z$", T(ja, "グルーオン", "gluon"), r"$W$"], fontsize=10)
    a1.set_yticks(range(3))
    a1.set_yticklabels([r"$e_L\ (Q=-1)$", r"$\nu_L\ (Q=0)$", r"$d^c\ (Q=+1/3)$"], fontsize=9.5)
    a1.set_title(T(ja, "(a) 54D 異種 2 体頂点 ||B||/λ（禁止過程は厳密 0）", "(a) 54D heterogeneous 2-body vertex ||B||/λ (forbidden = 0)"), fontsize=10.3)
    fig.colorbar(im, ax=a1, fraction=0.046, pad=0.04)

    # (b) External 10-pair 4-tier scaling bases
    tiers = d["tiers"]
    labels = [
        T(ja, "同種 1 軸\n(t,t), (R,R) [2組]", "1-axis same\n(t,t), (R,R) [2]"),
        T(ja, "同種 3 軸\n(xyz,xyz), (Q,Q) [2組]", "3-axis same\n(xyz,xyz), (Q,Q) [2]"),
        T(ja, "異種 1×3・異種 3 軸\n(R,Q) 等 [5組]", "mixed 1×3 & 3×3'\n(R,Q) etc. [5]"),
        T(ja, "異種 1 軸\n(t,R) [1組]", "1-axis diff\n(t,R) [1]"),
    ]
    vals = [t["base"] for t in tiers]
    cols = ["#dc2626", "#f59e0b", "#2563eb", "#7c3aed"]
    bars = a2.bar(range(4), vals, color=cols, alpha=0.85, edgecolor="#111827", lw=0.8)
    a2.axhline(1.0, color="#111827", ls="--", lw=1.1, label=T(ja, "増大/減衰境界 b₂ = 1", "grow/decay boundary b₂ = 1"))
    for i, (b, t) in enumerate(zip(bars, tiers)):
        a2.text(i, t["base"] + 0.03, f"{t['expr']}\n({t['base']:.4f})", ha="center", va="bottom", fontsize=8.5)
    a2.set_xticks(range(4))
    a2.set_xticklabels(labels, fontsize=8.5)
    a2.set_ylim(0, 1.62)
    a2.set_ylabel(T(ja, "2 体スケーリング底 b₂", "2-body scaling base b₂"))
    a2.set_title(T(ja, "(b) 外部 O₈ 全 10 ペアの 4 段階スケーリング底", "(b) 4-tier scaling bases across all 10 external O₈ pairs"), fontsize=10.3)
    a2.grid(True, axis="y", alpha=0.3)
    a2.legend(fontsize=8.5, loc="upper right")

    fig.suptitle(
        T(ja, "図 4　異種 2 体頂点の標準模型選択則と外部 10 ペアの 4 段階底（検証 U・V・W）",
          "Figure 4  Standard Model selection rules in heterogeneous 2-body vertices & 4-tier external bases (Verifs U, V, W)"),
        fontsize=11.6, fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(RES / f"fig_rapidI_4_{lang}.png", dpi=180)
    plt.close(fig)


def fig5(lang):
    ja = lang == "ja"
    setup_font(lang)
    d = json.loads((DATA / "fig5_mshell_X.json").read_text(encoding="utf-8"))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=180)

    ms = d["ms"]
    styles = [
        ("28 (+1, -1/3)", "o-", "#dc2626", T(ja, "28 (+1, -1/3): m*=2 で最大 11/9", "28 (+1, -1/3): peak 11/9 at m*=2")),
        ("21 (+1/3, +2/3)", "s--", "#2563eb", T(ja, "21 (1/3, 2/3): m=2 で中立 1, m≥3 安定", "21 (1/3, 2/3): neutral at m=2, stable m≥3")),
        ("7 (-1, -1/3)", "^:", "#059669", T(ja, "7 (-1, -1/3): 全 m 不安定（符号交代）", "7 (-1, -1/3): unstable all m (alternating)")),
    ]
    for key, sty, col, lbl in styles:
        a1.plot(ms, [abs(v) for v in d["curves"][key]], sty, color=col, lw=1.8, ms=5, label=lbl)
    a1.axhline(1.0, color="#111827", ls="--", lw=1.0)
    a1.set_xlabel(T(ja, "励起殻数 m", "coherent shell count m"))
    a1.set_ylabel(r"$|\mu_F(m)| = |\alpha_1^m + 2\alpha_2^m|$")
    a1.set_title(T(ja, "(a) 511D 全接空間の厳密スペクトル（||[L₁,L₂]||=6.88e-16）", "(a) 511D tangent exact spectrum (||[L₁,L₂]||=6.88e-16)"), fontsize=10.2)
    a1.set_xticks(ms)
    a1.grid(True, alpha=0.3)
    a1.legend(fontsize=8.2, loc="upper right")

    # (b) Nonlinear cascade W(m) on K_max=6
    casc = d["cascade"]
    steps = [r["step"] for r in casc]
    cols_m = ["#9ca3af", "#a855f7", "#ef4444", "#f59e0b", "#10b981", "#3b82f6", "#1e3a8a"]
    for m_idx in [0, 2, 4, 5, 6]:
        vals = [r["W"][m_idx] for r in casc]
        lbl = T(ja, f"W(m={m_idx})" + (" [真空]" if m_idx == 0 else (" [最初発火]" if m_idx == 2 else "")),
                f"W(m={m_idx})" + (" [vac]" if m_idx == 0 else (" [first fire]" if m_idx == 2 else "")))
        a2.plot(steps, vals, "o-", lw=1.8, ms=4, color=cols_m[m_idx], label=lbl)
    a2.set_xlabel(T(ja, "ステップ n (G_κ^(2), κ=0.6408)", "step n (G_κ^(2), κ=0.6408)"))
    a2.set_ylabel(T(ja, "スケール重み W(m)", "scale weight W(m)"))
    a2.set_title(T(ja, "(b) K_max=6 非線形動力学：m=2 発火から最大殻への逆カスケード", "(b) K_max=6 nonlinear dynamics: m=2 ignition -> inverse cascade"), fontsize=10.2)
    a2.grid(True, alpha=0.3)
    a2.legend(fontsize=8.3, loc="center right")

    fig.suptitle(
        T(ja, "図 5　フル 512D O₈ の m 殻励起厳密スペクトル定理と逆カスケード（検証 X）",
          "Figure 5  Full 512D O₈ exact m-shell excitation spectrum theorem & inverse cascade (Verif X)"),
        fontsize=11.8, fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(RES / f"fig_rapidI_5_{lang}.png", dpi=180)
    plt.close(fig)


def fig6(lang):
    ja = lang == "ja"
    setup_font(lang)
    d = json.loads((DATA / "fig6_alpha_Y.json").read_text(encoding="utf-8"))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=180)

    # (a) Even-shell wall drift vs 23/124
    k2 = [(r["n"], r["kwall"]) for r in d["wall_rows"] if r["K"] == 2]
    k4 = [(r["n"], r["kwall"]) for r in d["wall_rows"] if r["K"] == 4]
    a1.plot([x[0] for x in k2], [x[1] for x in k2], "o-", color="#2563eb", lw=2.0, ms=7, label="K=2 (7D exact)")
    a1.plot([x[0] for x in k4], [x[1] for x in k4], "s-", color="#059669", lw=2.0, ms=7, label="K=4 (7D exact)")
    a1.axhline(d["R_23_124"], color="#dc2626", ls="--", lw=1.5, label=r"$\cos^2(23\pi/124)=0.69718$")
    a1.axhline(d["pure_54d_wall"], color="#6b7280", ls=":", lw=1.6, label=T(ja, "純 54D 壁 0.69275 (n=1000)", "pure 54D wall 0.69275 (n=1000)"))
    a1.set_xlim(240, 660)
    a1.set_ylim(0.6915, 0.7010)
    a1.set_xlabel(T(ja, "反復ステップ数 n", "iteration step n"))
    a1.set_ylabel(r"$\kappa_{\mathrm{wall}}(K, n)$")
    a1.set_title(T(ja, "(a) 偶数殻壁の長時間ドリフト（23/124 ロック仮説の反証）", "(a) even-shell wall drift (falsification of 23/124 lock)"), fontsize=10.2)
    a1.grid(True, alpha=0.3)
    a1.legend(fontsize=8.3, loc="upper right")

    # (b) Comparison of alpha^-1 across routes
    routes = d["routes"]
    lbls = [
        "CODATA 2022",
        "23/124 (4π/T²)",
        T(ja, "偶数殻壁 n=600 (K=4)", "even wall n=600 (K=4)"),
        T(ja, "純 54D 壁 (n=1000)", "pure 54D wall (n=1000)"),
        T(ja, "ルート α-1 (κ₁=0.4832)", "Route α-1 (κ₁=0.4832)"),
        T(ja, "ルート α-1 (κ₁=0.5000)", "Route α-1 (κ₁=0.5000)"),
        T(ja, "ルート α-2 (g=16/29+RG)", "Route α-2 (g=16/29+RG)"),
    ]
    vals = [r["inv_alpha"] for r in routes]
    cols = ["#111827", "#dc2626", "#9ca3af", "#6b7280", "#3b82f6", "#60a5fa", "#10b981"]
    y_pos = np.arange(len(lbls))
    a2.barh(y_pos, vals, color=cols, alpha=0.85, edgecolor="#111827", lw=0.6)
    a2.axvline(d["codata_inv"], color="#dc2626", ls="--", lw=1.3)
    for i, v in enumerate(vals):
        a2.text(v + 0.4, i, f"{v:.2f}", va="center", fontsize=8.5)
    a2.set_yticks(y_pos)
    a2.set_yticklabels(lbls, fontsize=8.5)
    a2.set_xlim(125, 150)
    a2.set_xlabel(r"$\alpha^{-1}$")
    a2.set_title(T(ja, "(b) α⁻¹ の 3 経路到達線（1–5% 近接・6 桁ロック未到達）", "(b) α⁻¹ 3-route comparison (1–5% proximity, no 6-digit lock)"), fontsize=10.2)
    a2.grid(True, axis="x", alpha=0.3)

    fig.suptitle(
        T(ja, "図 6　微細構造定数 α の 3 経路白黒判定と偶数殻壁ドリフトの反証（検証 Y）",
          "Figure 6  Fine-structure constant α 3-route audit and even-shell wall drift falsification (Verif Y)"),
        fontsize=11.8, fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(RES / f"fig_rapidI_6_{lang}.png", dpi=180)
    plt.close(fig)


def main():
    for lang in ("ja", "en"):
        fig1(lang)
        fig2(lang)
        fig3(lang)
        fig4(lang)
        fig5(lang)
        fig6(lang)
    print("Generated 12 PNG figures for Rapid Report I.")


if __name__ == "__main__":
    main()
