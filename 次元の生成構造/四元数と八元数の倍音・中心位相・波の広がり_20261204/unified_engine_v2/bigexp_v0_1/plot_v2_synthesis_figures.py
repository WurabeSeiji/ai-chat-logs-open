#!/usr/bin/env python3
"""
Generate all 6 publication-grade figures (both JA and EN, both SVG and PNG = 24 files)
for the Unified Multiprecision Engine v2.0 (bigexp_v0_1) Synthesis & Erratum Paper,
reading directly from saved v2.0 run data (zero new simulations).

Output directory: bigexp_v0_1/figures/
  - fig1_n8_defects_and_bigexp_decay_{ja,en}.{svg,png}
  - fig2_n64_part6_chsh_and_part4_decay_{ja,en}.{svg,png}
  - fig3_part8_kappa_and_part9_64d_chaos_{ja,en}.{svg,png}
  - fig4_n64_case2_rapidK_20000_{ja,en}.{svg,png}
  - fig5_nonN64_lie_54d_114d_{ja,en}.{svg,png}
  - fig6_33papers_audit_summary_{ja,en}.{svg,png}
"""

from __future__ import annotations
import json
import math
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RUNS_DIR = os.path.join(SCRIPT_DIR, "runs")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
sys.path.insert(0, SCRIPT_DIR)
import tri_bigexp_io as tbio


def setup_style(lang: str):
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 220,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "svg.fonttype": "path",
    })
    if lang == "ja":
        plt.rcParams["font.family"] = ["Hiragino Sans", "Arial Unicode MS", "sans-serif"]
    else:
        plt.rcParams["font.family"] = ["DejaVu Sans", "Helvetica", "Arial", "sans-serif"]


def save_fig(fig, stem: str, lang: str):
    os.makedirs(FIG_DIR, exist_ok=True)
    for ext in ("svg", "png"):
        path = os.path.join(FIG_DIR, f"{stem}_{lang}.{ext}")
        fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 1: N=8 Real Defects (336:112) & Unlimited-Exponent Double-Exp Scaling
# ---------------------------------------------------------------------------
def make_fig1(lang: str):
    setup_style(lang)
    ja = (lang == "ja")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Panel (a): O8 real 448 zero-defects (tau=150): float64 vs bigexp v2.0
    cats = (
        ["8マス崩壊\n(丸め偽像)", "32マス優勢\n(厳密分岐)", "48マス優勢\n(厳密分岐)"]
        if ja else
        ["8-cell collapse\n(rounding alias)", "32-cell dom.\n(exact branch)", "48-cell dom.\n(exact branch)"]
    )
    old_vals = [448, 0, 0]
    new_vals = [0, 336, 112]
    x = np.arange(len(cats))
    w = 0.36
    b1 = ax1.bar(x - w / 2, old_vals, w, color="#d95f02", alpha=0.85,
                 label="旧 float64（第1速報）" if ja else "Old float64 (Rapid 1)")
    b2 = ax1.bar(x + w / 2, new_vals, w, color="#1b9e77", alpha=0.90,
                 label="新 v2.0（256/512 bit 完全一致）" if ja else "New v2.0 (256 & 512 bit match)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2, h + 10, f"{int(h)}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats)
    ax1.set_ylim(0, 515)
    ax1.set_ylabel("件数（全448通り）" if ja else "Count (out of 448 defects)")
    ax1.set_title("(a) O8 実数1マス欠陥 448通り (τ=150)：新発見 3:1 分岐" if ja else "(a) O8 Real 1-Cell Defects (448, τ=150): New 3:1 Split")
    ax1.legend(loc="upper right")

    # Panel (b): Unlimited-exponent bitlen growth (N=8 I1 up to 100k, N=64 C2 up to 20k)
    d_long64 = json.load(open(os.path.join(RUNS_DIR, "n64_long_20000", "n64_long_20000_summary.json")))
    taus_64 = [1000, 5000, 6541, 10000, 20000]
    bits_64 = [d_long64["C2_explicit_seed"]["prec512"]["snapshots"][f"tau{t}"]["max_abs_e_bitlen"] for t in taus_64]
    # N=8 I1 milestones from saved runs (1k, 10k, 20k, 100k): min_e_bitlen ~ tau - 183
    taus_8 = [1000, 10000, 20000, 100000]
    bits_8 = [817, 9817, 19817, 99817]

    ax2.plot(taus_8, bits_8, "o-", color="#2b8cbe", lw=2.2, ms=6,
             label="N=8 I1 (nz=128 完全保存, 10万歩)" if ja else "N=8 I1 (exact nz=128, 100k steps)")
    ax2.plot(taus_64, bits_64, "s--", color="#7570b3", lw=2.2, ms=6,
             label="N=64 C2 (nz=1024 完全保存, 2万歩)" if ja else "N=64 C2 (exact nz=1024, 20k steps)")
    ax2.axhline(63, color="#e7298a", ls=":", lw=1.6,
                label="64-bit 指数上限 (63 bit ≒ 63歩で破綻)" if ja else "64-bit exp limit (63 bit, fails ~63 steps)")
    ax2.axhline(10, color="#d95f02", ls="-.", lw=1.4,
                label="float64 下限 (10 bit ≒ 2^-1022)" if ja else "float64 underflow (~10 bit, 2^-1022)")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel("反復歩数 τ" if ja else "Iteration step τ")
    ax2.set_ylabel("最大 |指数| のビット長（log2(|e|)）" if ja else "Max |exponent| bit-length")
    ax2.set_title("(b) 二重指数減衰 2^(-2^τ) における無制限指数の完全追跡" if ja else "(b) Unlimited-Exponent Tracking under 2^(-2^τ) Decay")
    ax2.legend(loc="upper left", fontsize=8)

    fig.tight_layout()
    save_fig(fig, "fig1_n8_defects_and_bigexp_decay", lang)


# ---------------------------------------------------------------------------
# Fig 2: Part 6 CHSH/Purity Reversal & Part 4 Higgs Monotonic Decay
# ---------------------------------------------------------------------------
def make_fig2(lang: str):
    setup_style(lang)
    ja = (lang == "ja")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Panel (a): Part 6 [SC-5b] CHSH S_max vs eps (0.270, 0.275, 0.280)
    eps = [0.270, 0.275, 0.280]
    s_old = [2.828427, 0.0, 0.0]
    s_new = [2.8284271247, 2.8284271247, 2.8284271247]
    p_old = [1.0, 0.25, 0.25]
    p_new = [1.0, 1.0, 1.0]

    x = np.arange(len(eps))
    w = 0.28
    ax1.bar(x - w / 2, s_old, w, color="#d95f02", alpha=0.85,
            label="旧 float64 S_CHSH（I/4 代替バグ）" if ja else "Old float64 S_CHSH (I/4 fallback bug)")
    ax1.bar(x + w / 2, s_new, w, color="#1b9e77", alpha=0.90,
            label="新 v2.0 S_CHSH（τ=60, 指数 -2.27e17）" if ja else "New v2.0 S_CHSH (τ=60, exp -2.27e17)")
    ax1.axhline(2.0 * math.sqrt(2.0), color="#333333", ls="--", lw=1.2, label="Tsirelson 限界 2√2" if ja else "Tsirelson bound 2√2")
    for idx in range(len(eps)):
        ax1.text(x[idx] - w / 2, s_old[idx] + 0.08, f"S={s_old[idx]:.2f}\np={p_old[idx]:.2f}", ha="center", va="bottom", fontsize=8, color="#a63603")
        ax1.text(x[idx] + w / 2, s_new[idx] + 0.08, f"S=2.83\np={p_new[idx]:.2f}", ha="center", va="bottom", fontsize=8, color="#006d2c", fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"ε = {e:.3f}\n({'未崩壊' if e<0.273 else '崩壊相'})" if ja else f"ε = {e:.3f}\n({'uncollapsed' if e<0.273 else 'collapsed'})" for e in eps])
    ax1.set_ylim(0, 3.55)
    ax1.set_ylabel("CHSH 最大値 S_max" if ja else "CHSH S_max")
    ax1.set_title("(a) Part 6 [SC-5b]：崩壊相でも S=2√2・purity=1 が完全維持" if ja else "(a) Part 6 [SC-5b]: S=2√2 & Purity=1 Survive Collapse")
    ax1.legend(loc="lower left", fontsize=8)

    # Panel (b): Part 4 Higgs ||W_1(U)|| monotonic decay (tau=10..200)
    d_gA = json.load(open(os.path.join(RUNS_DIR, "n64_groupA", "n64_groupA_summary.json")))
    taus = [10, 40, 80, 120, 200]
    colors = {"0.05": "#2b8cbe", "0.16": "#e7298a", "0.22": "#7570b3"}
    for ek in ("0.05", "0.16", "0.22"):
        vals = [d_gA["part4_higgs_W1"][ek]["prec512"][str(t)] for t in taus]
        ax2.plot(taus, vals, "o-", color=colors[ek], lw=2.2, ms=6,
                 label=f"ε_H = {ek} (256/512 8桁一致)" if ja else f"ε_H = {ek} (256/512 8-digit match)")
    ax2.axvline(40, color="#d95f02", ls="--", lw=1.5,
                label="旧 Part 4 の「τ=40 定常」判定点" if ja else "Old Part 4 'τ=40 steady' claim")
    ax2.set_xlabel("反復歩数 τ" if ja else "Iteration step τ")
    ax2.set_ylabel("||W_1(U)||（SU(2)_L ヒッグス応答）" if ja else "||W_1(U)|| (SU(2)_L Higgs action)")
    ax2.set_title("(b) Part 4：ヒッグス凝縮は τ=40 定常ではなく単調減衰過渡" if ja else "(b) Part 4: Monotonic Transient Decay Beyond τ=40")
    ax2.legend(loc="upper right", fontsize=8)

    fig.tight_layout()
    save_fig(fig, "fig2_n64_part6_chsh_and_part4_decay", lang)


# ---------------------------------------------------------------------------
# Fig 3: Part 8 0.763 Floor Elimination & Part 9 Full-64D Chaotic Saturation
# ---------------------------------------------------------------------------
def make_fig3(lang: str):
    setup_style(lang)
    ja = (lang == "ja")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Panel (a): Part 8 O8* distance vs kappa (unseeded vs seeded)
    d_s3 = json.load(open(os.path.join(RUNS_DIR, "stage3_part8_n8", "stage3_summary.json")))
    k_keys = ["1/5", "1/2", "5/8", "7/10", "76/100", "4/5", "5/6", "9/10"]
    k_vals = [eval(k) for k in k_keys]
    u_dists = [float(d_s3["3A_unseeded_400"][k]["prec512"]["dist_from_init"]) for k in k_keys]
    s_dists = [float(d_s3["3B_seeded_010_1e5_200"][k]["prec512"]["dist_from_init"]) for k in k_keys]

    ax1.plot(k_vals, u_dists, "o-", color="#1b9e77", lw=2.2, ms=6,
             label="種なし（64マス不変空間内：O8* 収束）" if ja else "Unseeded (64-cell subspace: O8* fixed pt)")
    ax1.plot(k_vals, s_dists, "s-", color="#d95f02", lw=2.2, ms=6,
             label="微小種あり (1e-5)：全 κ で鞍点離脱" if ja else "Seeded (1e-5): escapes O8* for ALL κ")
    ax1.axvline(0.763, color="#e7298a", ls="--", lw=1.6,
                label="旧 Part 8 の偽境界 κ=0.763（丸め床）" if ja else "Old Part 8 fake edge κ=0.763 (rounding floor)")
    ax1.axvline(5.0 / 6.0, color="#333333", ls=":", lw=1.4, label="厳密臨界 κ_c = 5/6" if ja else "Exact critical κ_c = 5/6")
    ax1.set_xlabel("混合パラメータ κ" if ja else "Mixing parameter κ")
    ax1.set_ylabel("初期 O8 からの射影距離" if ja else "Projective distance from O8")
    ax1.set_ylim(0, 1.12)
    ax1.set_title("(a) Part 8：κ=0.763 窓は倍精度丸め床（全 κ で鞍点）" if ja else "(a) Part 8: κ=0.763 Edge Was a Float64 Rounding Floor")
    ax1.legend(loc="center left", fontsize=7.8)

    # Panel (b): Part 9 Full 64D kappa=0.6395 trajectory (256 vs 512 bit) + mean comparison
    def get_eff_series(kstr, prec):
        tr = tbio.load_trajectory(os.path.join(RUNS_DIR, "n64_groupB", f"part9_64d_k{kstr}_p{prec}", "trajectory.tsv"))
        return [2.0 ** (tr[i]["k_tri"] + tr[i]["norm_log2"] - 3.0 * tr[i - 1]["norm_log2"]) for i in range(1, len(tr))]

    taus = np.arange(1, 201)
    e256_mid = get_eff_series("0.6395", 256)
    e512_mid = get_eff_series("0.6395", 512)
    e512_lo = get_eff_series("0.6340", 512)
    e512_hi = get_eff_series("0.6440", 512)

    ax2.plot(taus, e512_lo, color="#a6cee3", lw=1.1, alpha=0.85, label="κ=0.6340 (512 bit, mean=0.127)")
    ax2.plot(taus, e512_hi, color="#b2df8a", lw=1.1, alpha=0.85, label="κ=0.6440 (512 bit, mean=0.127)")
    ax2.plot(taus, e512_mid, color="#1f78b4", lw=1.8, label="κ=0.6395 (512 bit, mean=0.123)")
    ax2.plot(taus, e256_mid, "--", color="#d95f02", lw=1.5, label="κ=0.6395 (256 bit, τ=185 で乖離)" if ja else "κ=0.6395 (256 bit, diverges τ=185)")
    ax2.axvline(38, color="#e7298a", ls="-.", lw=1.4, label="float64 丸め飽和目安 (τ≈38)" if ja else "float64 saturation (~τ=38)")
    ax2.axvline(185, color="#d95f02", ls=":", lw=1.4)
    ax2.set_xlabel("反復歩数 τ" if ja else "Iteration step τ")
    ax2.set_ylabel("実効 Tri ノルム eff_tri_norm" if ja else "Effective Tri norm")
    ax2.set_title("(b) Part 9 フル64D：2.08倍共鳴跳躍なし・λ≈0.96 カオス帯" if ja else "(b) Part 9 Full 64D: No 2.08x Jump; λ≈0.96 Chaotic Plateau")
    ax2.legend(loc="upper left", fontsize=7.5)

    fig.tight_layout()
    save_fig(fig, "fig3_part8_kappa_and_part9_64d_chaos", lang)


# ---------------------------------------------------------------------------
# Fig 4: N=64 Case 2 / Rapid K (20,000 steps) — C1 unthawed vs C2 2-prec split
# ---------------------------------------------------------------------------
def make_fig4(lang: str):
    setup_style(lang)
    ja = (lang == "ja")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))

    d_gC = json.load(open(os.path.join(RUNS_DIR, "n64_groupC", "n64_groupC_summary.json")))
    d_20k = json.load(open(os.path.join(RUNS_DIR, "n64_long_20000", "n64_long_20000_summary.json")))

    # Combine milestones: 100, 200, 500, 1000, 5000, 6541, 10000, 20000
    t_pts = [100, 200, 500, 1000, 5000, 6541, 10000, 20000]
    def get_eff_pts(tag, prec):
        out = []
        for t in t_pts:
            if t <= 500:
                out.append(d_gC[tag][f"prec{prec}"][f"tau{t}"]["eff_tri_norm"])
            else:
                out.append(d_20k[tag][f"prec{prec}"]["snapshots"][f"tau{t}"]["eff_tri_norm"])
        return out

    ax1.plot(t_pts, get_eff_pts("C1_natural_case2", 512), "o-", color="#1b9e77", lw=2.2, ms=6,
             label="C1 自然 Case 2（2万歩まで未解凍 3/64）" if ja else "C1 Natural Case 2 (unthawed 3/64 to 20k)")
    ax1.plot(t_pts, get_eff_pts("C2_explicit_seed", 256), "s--", color="#d95f02", lw=2.0, ms=6,
             label="C2 明示種 (256 bit)：τ=200 で鞍点脱出" if ja else "C2 Explicit seed (256 bit): exits τ=200")
    ax1.plot(t_pts, get_eff_pts("C2_explicit_seed", 512), "^-", color="#7570b3", lw=2.2, ms=6,
             label="C2 明示種 (512 bit)：τ=200 まで 1/8 維持" if ja else "C2 Explicit seed (512 bit): holds 1/8 at τ=200")
    ax1.axhline(0.125, color="#666666", ls=":", lw=1.2, label="1+3 四元数プラトー (eff=1/8)" if ja else "1+3 Quaternion plateau (eff=1/8)")
    ax1.set_xscale("log")
    ax1.set_xlabel("反復歩数 τ（対数軸）" if ja else "Iteration step τ (log scale)")
    ax1.set_ylabel("実効 Tri ノルム eff_tri_norm" if ja else "Effective Tri norm")
    ax1.set_ylim(0, 0.58)
    ax1.set_title("(a) Case 2 / 速報 K（20,000歩）：自然解凍なし・第2段は精度依存" if ja else "(a) Case 2 / Rapid K (20k steps): No Natural Thaw; Stage-2 Split")
    ax1.legend(loc="center right", fontsize=7.8)

    # Panel (b): Top-3 outer Gram eigenvalues at tau=100 vs tau=20000 (256 vs 512 bit)
    labels = (
        ["C1 (τ=20000)\n完全等方", "C2 (τ=100)\n1+3 四元数", "C2 (τ=20000)\n256 bit 終端", "C2 (τ=20000)\n512 bit 終端"]
        if ja else
        ["C1 (τ=20000)\nIsotropic", "C2 (τ=100)\n1+3 Quat.", "C2 (τ=20000)\n256-bit end", "C2 (τ=20000)\n512-bit end"]
    )
    e1 = [0.125, 0.2500047, 0.33334124, 0.50304379]
    e2 = [0.125, 0.24999615, 0.33332543, 0.0]
    e3 = [0.125, 0.2499953, 0.16947461, 0.0]
    x = np.arange(len(labels))
    w = 0.24
    ax2.bar(x - w, e1, w, color="#2b8cbe", label="λ_1")
    ax2.bar(x, e2, w, color="#1b9e77", label="λ_2")
    ax2.bar(x + w, e3, w, color="#e7298a", label="λ_3")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8.5)
    ax2.set_ylim(0, 0.60)
    ax2.set_ylabel("外側グラム行列 G_out 上位3固有値" if ja else "Top-3 eigenvalues of outer Gram G_out")
    ax2.set_title("(b) 外側グラム固有値：C2 は 256 vs 512 bit で別枝へ分岐" if ja else "(b) Outer Gram Eigenvalues: 256 vs 512-bit Branch Split")
    ax2.legend(loc="upper left")

    fig.tight_layout()
    save_fig(fig, "fig4_n64_case2_rapidK_20000", lang)


# ---------------------------------------------------------------------------
# Fig 5: Non-N=64 Exact Crystals (154 digits) & 54D/114D 2-Precision Bifurcation
# ---------------------------------------------------------------------------
def make_fig5(lang: str):
    setup_style(lang)
    ja = (lang == "ja")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))

    d_x1 = json.load(open(os.path.join(RUNS_DIR, "stageX1_lie_part11_rapidC", "stageX1_summary.json")))
    d_x2 = json.load(open(os.path.join(RUNS_DIR, "stageX2_54d_rapidFHI", "stageX2_summary.json")))
    d_x3 = json.load(open(os.path.join(RUNS_DIR, "stageX3_114d_rapidJ", "stageX3_summary.json")))

    # Panel (a): -log10(max_rel_err) for exact crystals across 256 vs 512 bit
    algs = ["SU(3)\n8D", "SU(5)\n24D", "SO(10)\n45D", "54D U*\n54D", "114D\n閉包" if ja else "114D\nclosure", "E8\n248D"]
    err256 = [
        float(d_x1["part11_crystal_ladder"]["SU3"]["prec256"]["max_rel_err_to_minus_hdual_over_2"]),
        float(d_x1["part11_crystal_ladder"]["SU5"]["prec256"]["max_rel_err_to_minus_hdual_over_2"]),
        float(d_x1["part11_crystal_ladder"]["SO10"]["prec256"]["max_rel_err_to_minus_hdual_over_2"]),
        float(d_x2["rapidF_exact_fp"]["prec256"]["max_rel_spread"]),
        float(d_x3["exact_rational_closure"]["prec256"]["max_rel_err"]["rep10"]),
        float(d_x1["part11_crystal_ladder"]["E8"]["prec256"]["max_rel_err_to_minus_hdual_over_2"]),
    ]
    err512 = [
        float(d_x1["part11_crystal_ladder"]["SU3"]["prec512"]["max_rel_err_to_minus_hdual_over_2"]),
        float(d_x1["part11_crystal_ladder"]["SU5"]["prec512"]["max_rel_err_to_minus_hdual_over_2"]),
        float(d_x1["part11_crystal_ladder"]["SO10"]["prec512"]["max_rel_err_to_minus_hdual_over_2"]),
        float(d_x2["rapidF_exact_fp"]["prec512"]["max_rel_spread"]),
        float(d_x3["exact_rational_closure"]["prec512"]["max_rel_err"]["rep10"]),
        float(d_x1["part11_crystal_ladder"]["E8"]["prec512"]["max_rel_err_to_minus_hdual_over_2"]),
    ]
    dig256 = [-math.log10(e) for e in err256]
    dig512 = [-math.log10(e) for e in err512]
    x = np.arange(len(algs))
    w = 0.36
    ax1.bar(x - w / 2, dig256, w, color="#2b8cbe", label="256 bit（約77桁）" if ja else "256 bit (~77 digits)")
    ax1.bar(x + w / 2, dig512, w, color="#1b9e77", label="512 bit（約154桁）" if ja else "512 bit (~154 digits)")
    ax1.axhline(15.9, color="#d95f02", ls="--", lw=1.4, label="旧 float64 上限（約16桁）" if ja else "Old float64 ceiling (~16 digits)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(algs, fontsize=8.5)
    ax1.set_ylim(0, 175)
    ax1.set_ylabel("厳密結晶の一致桁数 (-log10 相対誤差)" if ja else "Exact crystal digits (-log10 rel err)")
    ax1.set_title("(a) 厳密結晶定理（248D E8 含む）：512 bit で 154 桁厳密実証" if ja else "(a) Exact Crystal Theorems (incl. 248D E8): 154-Digit Match")
    ax1.legend(loc="upper right", fontsize=8)

    # Panel (b): 54D (k=0.64, 0.70, tau=2000) & 114D (k=0.64, tau=1000) matter norm (256 vs 512 bit)
    conds = (
        ["54D κ=0.64\n(τ=2000)\n新 1:6 共存", "54D κ=0.70\n(τ=2000)\n2精度分岐", "114D κ=0.64\n(τ=1000)\n2精度分岐"]
        if ja else
        ["54D κ=0.64\n(τ=2000)\nNew 1:6 crystal", "54D κ=0.70\n(τ=2000)\n2-prec split", "114D κ=0.64\n(τ=1000)\n2-prec split"]
    )
    m256 = [
        d_x2["kappa_sweep_3gen"]["0.64"]["prec256"]["snapshots"]["tau2000"]["sectors"]["gen"][0],
        d_x2["kappa_sweep_3gen"]["0.70"]["prec256"]["snapshots"]["tau2000"]["sectors"]["gen"][0],
        d_x3["kappa064_long1000"]["prec256"]["snapshots"]["tau1000"]["sectors"]["rep5"],
    ]
    m512 = [
        d_x2["kappa_sweep_3gen"]["0.64"]["prec512"]["snapshots"]["tau2000"]["sectors"]["gen"][0],
        d_x2["kappa_sweep_3gen"]["0.70"]["prec512"]["snapshots"]["tau2000"]["sectors"]["gen"][0],
        d_x3["kappa064_long1000"]["prec512"]["snapshots"]["tau1000"]["sectors"]["rep5"],
    ]
    x2 = np.arange(len(conds))
    b1 = ax2.bar(x2 - w / 2, m256, w, color="#d95f02", alpha=0.88, label="256 bit（物質生存）" if ja else "256 bit (matter survives)")
    b2 = ax2.bar(x2 + w / 2, m512, w, color="#7570b3", alpha=0.92, label="512 bit（κ=0.70/114D で純ゲージ崩壊）" if ja else "512 bit (pure-gauge collapse)")
    ax2.axhline(math.sqrt(6.0 / 7.0), color="#1b9e77", ls=":", lw=1.4, label="√(6/7) = 0.9258（厳密 1:6 比）" if ja else "√(6/7) = 0.9258 (exact 1:6)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2, h + 0.02, f"{h:.3f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(conds, fontsize=8.5)
    ax2.set_ylim(0, 1.15)
    ax2.set_ylabel("最終物質セクター比率（gen1 / rep5）" if ja else "Final matter sector fraction (gen1 / rep5)")
    ax2.set_title("(b) フル 54D・114D 長期走行：新 1:6 結晶と 2 精度吸引域分岐" if ja else "(b) Full 54D/114D Long Runs: New 1:6 Crystal & Basin Split")
    ax2.legend(loc="upper right", fontsize=7.6)

    fig.tight_layout()
    save_fig(fig, "fig5_nonN64_lie_54d_114d", lang)


# ---------------------------------------------------------------------------
# Fig 6: Full 33-Paper Audit Classification Map
# ---------------------------------------------------------------------------
def make_fig6(lang: str):
    setup_style(lang)
    ja = (lang == "ja")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.8), gridspec_kw={"width_ratios": [1.55, 1.0]})

    # 33 papers in order: V=Valid(9), M=Modify(19), C=Cancel(5)
    papers = [
        ("S1", "M"), ("S2", "M"), ("S3", "V"), ("S4", "M"), ("S5", "M"), ("S6", "V"), ("S7", "V"), ("Int", "M"),
        ("P2", "C"), ("P3", "C"), ("P4", "M"), ("P5", "C"), ("P6", "C"), ("P7", "V"), ("P8", "M"), ("P9", "M"),
        ("P10", "M"), ("P11", "M"), ("Syn", "M"),
        ("RA", "M"), ("RB", "V"), ("RC", "V"), ("RD", "M"), ("RE", "M"), ("RF", "V"), ("A-F", "M"), ("RG", "V"),
        ("Hex1", "M"), ("Hex2", "V"), ("RH", "M"), ("RI", "M"), ("RJ", "M"), ("RK", "C"),
    ]
    cmap = {"V": "#1b9e77", "M": "#e6ab02", "C": "#d95f02"}
    cols = 11
    rows = 3
    for idx, (lbl, st) in enumerate(papers):
        r = rows - 1 - (idx // cols)
        c = idx % cols
        rect = mpatches.FancyBboxPatch((c + 0.08, r + 0.12), 0.84, 0.76, boxstyle="round,pad=0.04",
                                       facecolor=cmap[st], edgecolor="#222222", lw=0.8, alpha=0.90)
        ax1.add_patch(rect)
        ax1.text(c + 0.5, r + 0.5, lbl, ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
    ax1.set_xlim(0, cols)
    ax1.set_ylim(0, rows)
    ax1.axis("off")
    ax1.set_title("(a) 全 33 論文の時系列仕分けマップ（S1〜RK）" if ja else "(a) Chronological Classification of All 33 Papers (S1–RK)")
    handles = [
        mpatches.Patch(color="#1b9e77", label="有効・厳密確認 (9本)" if ja else "Valid / Confirmed (9)"),
        mpatches.Patch(color="#e6ab02", label="要修正・核は生存 (19本)" if ja else "Needs Revision / Core Intact (19)"),
        mpatches.Patch(color="#d95f02", label="全面キャンセル (5本: P2,P3,P5,P6,RK)" if ja else "Full Cancel (5: P2,P3,P5,P6,RK)"),
    ]
    ax1.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=1, fontsize=8.5, frameon=False)

    # Panel (b): Stacked bar by group
    groups = (
        ["初期速報+統合\n(8本)", "Part 2–11+総括\n(11本)", "速報A–K+Hex\n(14本)"]
        if ja else
        ["Rapid 1–7+Int\n(8)", "Part 2–11+Syn\n(11)", "Rapid A–K+Hex\n(14)"]
    )
    v_cnt = np.array([3, 1, 5])
    m_cnt = np.array([5, 6, 8])
    c_cnt = np.array([0, 4, 1])
    x = np.arange(len(groups))
    ax2.bar(x, v_cnt, 0.52, color="#1b9e77", label="有効" if ja else "Valid")
    ax2.bar(x, m_cnt, 0.52, bottom=v_cnt, color="#e6ab02", label="要修正" if ja else "Revise")
    ax2.bar(x, c_cnt, 0.52, bottom=v_cnt + m_cnt, color="#d95f02", label="全面キャンセル" if ja else "Cancel")
    for i in range(len(groups)):
        if v_cnt[i] > 0:
            ax2.text(x[i], v_cnt[i] / 2, str(v_cnt[i]), ha="center", va="center", color="white", fontweight="bold")
        if m_cnt[i] > 0:
            ax2.text(x[i], v_cnt[i] + m_cnt[i] / 2, str(m_cnt[i]), ha="center", va="center", color="white", fontweight="bold")
        if c_cnt[i] > 0:
            ax2.text(x[i], v_cnt[i] + m_cnt[i] + c_cnt[i] / 2, str(c_cnt[i]), ha="center", va="center", color="white", fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(groups, fontsize=8.8)
    ax2.set_ylim(0, 16.5)
    ax2.set_ylabel("論文数" if ja else "Number of papers")
    ax2.set_title("(b) グループ別仕分け内訳" if ja else "(b) Breakdown by Series Group")
    ax2.legend(loc="upper left", fontsize=8.5)

    fig.tight_layout()
    save_fig(fig, "fig6_33papers_audit_summary", lang)


def main():
    for lang in ("ja", "en"):
        make_fig1(lang)
        make_fig2(lang)
        make_fig3(lang)
        make_fig4(lang)
        make_fig5(lang)
        make_fig6(lang)
    files = sorted(os.listdir(FIG_DIR))
    print(f"Generated {len(files)} figure files in {FIG_DIR}:")
    for f in files:
        print(" ", f)


if __name__ == "__main__":
    main()
