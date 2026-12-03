#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D（Case 2 無改変 D1'〜D4'・倍音注入 1,000 歩・八元数極形式 7 虚軸 2 次元波形）用
図 3 種 × 日本語版/英語版 × PNG/SVG（計 12 ファイル）を生成する再現専用スクリプト。

入力（すべて保存済み厳密計算データ・乱数ゼロ）：
  - results/tri_loop_D1_case2_thawed_relational_axes_v0.json
  - results/tri_loop_D2_case2_thawed_clocks_and_W_v0.json
  - results/tri_loop_D3_case2_thawed_mds_gram_v0.json
  - results/tri_loop_D4_case2_integrated_xyzt_readout_v0.json
  - results/tri_loop_D1_to_D4_harmonic_injected_v0.json
  - results/tri_loop_n64_tau10000_case2_exact_states.npz

出力：
  - results/fig_d_report1_spacetime_emergence_{ja,en}.{png,svg}
  - results/fig_d_report2_xyzt_coords_and_lifetime_{ja,en}.{png,svg}
  - results/fig_d_report3_octonion_waveforms_harmonics_{ja,en}.{png,svg}
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


def setup_font(lang):
    if lang == "ja":
        plt.rcParams["font.sans-serif"] = ["Hiragino Sans", "Hiragino Maru Gothic Pro", "YuGothic", "DejaVu Sans"]
    else:
        plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Helvetica", "Arial"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["svg.fonttype"] = "none"


def save_both(fig, stem):
    png_path = os.path.join("results", f"{stem}.png")
    svg_path = os.path.join("results", f"{stem}.svg")
    fig.savefig(png_path, dpi=220, bbox_inches="tight")
    fig.savefig(svg_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {png_path} & {svg_path}")


def load_all():
    def lj(name):
        with open(os.path.join("results", name), "r", encoding="utf-8") as f:
            return json.load(f)

    return {
        "d1": lj("tri_loop_D1_case2_thawed_relational_axes_v0.json"),
        "d2": lj("tri_loop_D2_case2_thawed_clocks_and_W_v0.json"),
        "d3": lj("tri_loop_D3_case2_thawed_mds_gram_v0.json"),
        "d4": lj("tri_loop_D4_case2_integrated_xyzt_readout_v0.json"),
        "inj": lj("tri_loop_D1_to_D4_harmonic_injected_v0.json"),
        "npz": np.load(os.path.join("results", "tri_loop_n64_tau10000_case2_exact_states.npz")),
    }


def plot_fig1(data, lang):
    """図 1: D1'〜D3' 全 6 候補比較（四元数 3 軸・2 時計分離・MDS 次元圧縮）"""
    setup_font(lang)
    ja = (lang == "ja")
    snaps = ["S0", "S1", "S2", "S3", "S4", "S5"]
    x_pos = np.arange(len(snaps))

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=200)

    # (a) D1': x^2/im & quat_closure (step=40)
    ax = axes[0]
    x2_im = [data["d1"]["test2_trajectories"][s][-1]["x2_over_im"] for s in snaps]
    e3_v3 = [data["d1"]["test2_trajectories"][s][-1]["e3_v3_align"] for s in snaps]
    w = 0.36
    ax.bar(x_pos - w / 2, x2_im, width=w, color="#1f77b4", label=r"$x^2/\mathrm{im}$ (3D濃度)" if ja else r"$x^2/\mathrm{im}$ (3D conc.)")
    ax.bar(x_pos + w / 2, e3_v3, width=w, color="#ff7f0e", label=r"$|e_3\cdot v_3|^2$ (四元数閉包)" if ja else r"$|e_3\cdot v_3|^2$ (Quat. closure)")
    ax.axhline(3.0 / 7.0, color="gray", ls="--", lw=1.2, label="等方数え上げ 3/7 (42.9%)" if ja else "Isotropic 3/7 (42.9%)")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(["S0\n(τ=0)", "S1\n(100)", "S2\n(1000)", "S3\n(5000)", "S4\n(6541)", "S5\n(10000)"])
    ax.set_ylim(0, 1.15)
    ax.set_ylabel("比率 / 一致度" if ja else "Fraction / Alignment")
    ax.set_title("(a) D1': 四元数 3 軸フレームの自発創発" if ja else "(a) D1': Emergent Quaternionic 3D Frame", fontsize=11)
    ax.legend(fontsize=8.5, loc="upper left")
    ax.grid(axis="y", alpha=0.3)

    # (b) D2': 2 時計累積進み & ani/rot 比
    ax = axes[1]
    d2_map = {r["snap_id"]: r for r in data["d2"]["results"]}
    th_rot = [d2_map[s]["Th_rot0"] if np.isfinite(d2_map[s]["Th_rot0"]) else 0.0 for s in snaps]
    th_ani = [d2_map[s]["Th_ani0"] if np.isfinite(d2_map[s]["Th_ani0"]) else 0.0 for s in snaps]
    ax.bar(x_pos - w / 2, th_rot, width=w, color="#2ca02c", label=r"主モード累積位相 $\Theta_{\mathrm{rot}}$ (60歩)" if ja else r"Main-mode phase $\Theta_{\mathrm{rot}}$ (60 steps)")
    ax.bar(x_pos + w / 2, th_ani, width=w, color="#d62728", label=r"異方性モード累積位相 $\Theta_{\mathrm{ani}}$ (60歩)" if ja else r"Aniso-mode phase $\Theta_{\mathrm{ani}}$ (60 steps)")
    ax.annotate(
        "S3: 比=0.537\n(coh=0.949, E_ani~1e-5)\n$W^2$=0.0232定常" if ja else "S3: ratio=0.537\n(coh=0.949, E_ani~1e-5)\n$W^2$=0.0232 steady",
        xy=(3 + w / 2, th_ani[3]), xytext=(3.3, 62),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
        fontsize=8.2, color="#b00000", bbox=dict(boxstyle="round,pad=0.3", fc="#fff5f5", ec="#d62728", lw=0.8)
    )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(snaps)
    ax.set_ylabel("累積位相進み (rad)" if ja else "Cumulative Phase Advance (rad)")
    ax.set_title("(b) D2': 2 モード位相進みと $W^2$ 配分" if ja else "(b) D2': Two-Mode Phase Advance & $W^2$ Share", fontsize=11)
    ax.legend(fontsize=8.5, loc="upper right")
    ax.grid(axis="y", alpha=0.3)

    # (c) D3': MDS グラム実効次元 d_eff (IK) と top3 比率
    ax = axes[2]
    deff_ik = []
    top3_ik = []
    for s in snaps:
        # S0 は step=10 で単体 14.0 が見えるので step=10 参照、他は step=40
        rec = data["d3"]["snapshots"][s][1] if s == "S0" else data["d3"]["snapshots"][s][-1]
        deff_ik.append(rec["ik_geo_d_eff"])
        top3_ik.append(100.0 * rec["ik_geo_top3"])
    ax2 = ax.twinx()
    l1 = ax.plot(x_pos, deff_ik, "o-", color="#9467bd", lw=2.2, ms=7, label=r"実効次元 $d_{\mathrm{eff}}$ (PR)" if ja else r"Effective dim. $d_{\mathrm{eff}}$ (PR)")
    l2 = ax2.plot(x_pos, top3_ik, "s--", color="#17becf", lw=2.0, ms=6, label="上位 3 正固有値比 (%)" if ja else "Top-3 positive eig. (%)")
    ax.axhline(3.0, color="#9467bd", ls=":", lw=1.0, alpha=0.7)
    ax.text(0.05, 3.3, "3D 目標" if ja else "3D target", color="#9467bd", fontsize=8)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(snaps)
    ax.set_ylim(0, 16)
    ax2.set_ylim(0, 100)
    ax.set_ylabel(r"実効次元 $d_{\mathrm{eff}}$" if ja else r"Effective Dimension $d_{\mathrm{eff}}$", color="#9467bd")
    ax2.set_ylabel("上位 3 正固有値比 (%)" if ja else "Top-3 Positive Eigenvalue Share (%)", color="#17becf")
    ax.set_title("(c) D3': 対数距離 MDS グラムの次元圧縮" if ja else "(c) D3': Log-Distance MDS Gram Compression", fontsize=11)
    lines = l1 + l2
    labels = [l.get_label() for l in lines]
    ax.legend(lines, labels, fontsize=8.5, loc="upper right")
    ax.grid(axis="y", alpha=0.3)

    fig.suptitle(
        "図 1：Case 2 無改変解凍状態（S0〜S5）における関係 3 軸フレーム・2 モード脱同期・MDS 次元圧縮（D1'〜D3'）"
        if ja else
        "Fig. 1: Relational 3D Frame, Two-Mode Desynchronization, and MDS Compression in Unmodified Case 2 (D1'–D3')",
        fontsize=12.5, fontweight="bold", y=1.02
    )
    fig.tight_layout()
    save_both(fig, f"fig_d_report1_spacetime_emergence_{lang}")


def plot_fig2(data, lang):
    """図 2: 読み出した (x, y, z, t) 座標・軌道と 1,000 ステップ長期寿命"""
    setup_font(lang)
    ja = (lang == "ja")
    d4_map = {r["snap_id"]: r for r in data["d4"]["results"]}
    inj_map = {r["label"]: r for r in data["inj"]["results"]}

    fig = plt.figure(figsize=(15.0, 10.2), dpi=200)

    # (a) 3D 空間座標 (x, y, z) = (sqrt(E1), sqrt(E2), sqrt(E3))
    ax1 = fig.add_subplot(2, 2, 1, projection="3d")
    for sid, col, mk, lbl_ja, lbl_en in [
        ("S1", "#ff7f0e", "o", "S1 凝縮軌道 (τ0=100)", "S1 condensation (τ0=100)"),
        ("S2", "#1f77b4", "^", "S2/S3 四元数3軸定常点", "S2/S3 Quat. 3D fixed pt"),
        ("S5", "#d62728", "s", "S4/S5 非Fano静止点", "S4/S5 Non-Fano static pt"),
    ]:
        tr = d4_map[sid]["trajectory"]
        xs = [np.sqrt(max(p["g_E1"], 0.0)) for p in tr]
        ys = [np.sqrt(max(p["g_E2"], 0.0)) for p in tr]
        zs = [np.sqrt(max(p["g_E3"], 0.0)) for p in tr]
        ax1.plot(xs, ys, zs, marker=mk, color=col, lw=2.0, ms=6, label=lbl_ja if ja else lbl_en)
        if sid == "S1":
            ax1.text(xs[0], ys[0], zs[0] - 0.04, r"$\Theta=0$", fontsize=8, color=col)
            ax1.text(xs[-1], ys[-1], zs[-1] + 0.03, r"$\Theta=160$", fontsize=8, color=col)
    ax1.set_xlabel(r"軸1 $\sqrt{E_1}$" if ja else r"Axis 1 $\sqrt{E_1}$")
    ax1.set_ylabel(r"軸2 $\sqrt{E_2}$" if ja else r"Axis 2 $\sqrt{E_2}$")
    ax1.set_zlabel(r"軸3 $\sqrt{E_3}$" if ja else r"Axis 3 $\sqrt{E_3}$")
    ax1.set_xlim(0.30, 0.65)
    ax1.set_ylim(0.30, 0.65)
    ax1.set_zlim(0.05, 0.65)
    ax1.set_title("(a) 状態全体の関係 3 軸エネルギー配分 $(\\sqrt{E_1}, \\sqrt{E_2}, \\sqrt{E_3})$" if ja else "(a) Global 3-Axis Energy Share $(\\sqrt{E_1}, \\sqrt{E_2}, \\sqrt{E_3})$", fontsize=10.8)
    ax1.legend(fontsize=8.5, loc="upper left")

    # (b) 累積位相 Θ_rot に対する (E_x, E_y, E_z, E_W) 配分時系列 (S1 vs S3)
    ax2 = fig.add_subplot(2, 2, 2)
    tr1 = d4_map["S1"]["trajectory"]
    t1 = [p["t_rot"] for p in tr1]
    ax2.plot(t1, [p["g_E1"] for p in tr1], "o-", color="#1f77b4", lw=1.8, label=r"S1: $E_1$")
    ax2.plot(t1, [p["g_E2"] for p in tr1], "s-", color="#2ca02c", lw=1.8, label=r"S1: $E_2, E_3$")
    ax2.plot(t1, [p["g_EW"] for p in tr1], "^--", color="#d62728", lw=1.8, label=r"S1: $E_W$ (残余4軸)" if ja else r"S1: $E_W$ (rem. 4D)")

    tr3 = d4_map["S3"]["trajectory"]
    t3 = [p["t_rot"] for p in tr3]
    ax2.plot(t3, [p["g_E1"] for p in tr3], ":", color="#1f77b4", lw=2.2, alpha=0.8, label=r"S3: $E_1=E_2$ (定常)" if ja else r"S3: $E_1=E_2$ (steady)")
    ax2.plot(t3, [p["g_EW"] for p in tr3], ":", color="#9467bd", lw=2.2, label=r"S3: $E_W=0.0232$ (定常)" if ja else r"S3: $E_W=0.0232$ (steady)")
    ax2.set_xlabel(r"累積位相 $\Theta_{\mathrm{rot}}$ (rad) [平均 1.47–1.60 rad/歩]" if ja else r"Cumulative Phase $\Theta_{\mathrm{rot}}$ (rad) [mean 1.47–1.60 rad/step]")
    ax2.set_ylabel("関係 3 軸・残余エネルギー配分" if ja else "Relational 3-Axis / Residual Energy Share")
    ax2.set_title("(b) 累積位相 $\\Theta_{\\mathrm{rot}}$ に対する配分推移（S1 凝縮 vs S3 定常）" if ja else "(b) Energy Share vs Cumulative Phase $\\Theta_{\\mathrm{rot}}$ (S1 vs S3)", fontsize=10.8)
    ax2.legend(fontsize=8.3, loc="center right")
    ax2.grid(alpha=0.3)

    # (c) 1,000 ステップ長期スイープ: ||P|| 推移と時計の寿命
    ax3 = fig.add_subplot(2, 2, 3)
    steps_cp = [0, 100, 250, 500, 750, 1000]
    styles = [
        ("S2_ctrl", "#1f77b4", "o-", "S2 対照 (単一スロット: 1000歩継続)", "S2 ctrl (1-slot: alive >1000)"),
        ("S2_PatC_windowed", "#2ca02c", "s-", "S2 窓重み4スロット (500–750歩で第4層)", "S2 windowed 4-slot (Layer4 500–750)"),
        ("S2_PatB1_outer_mod", "#9467bd", "^--", "S2 外側変調4スロット (250–500歩で第4層)", "S2 outer mod 4-slot (Layer4 250–500)"),
        ("S2_PatA_eps1.00", "#ff7f0e", "D-", "S2 等振幅4スロット (100–250歩で新固定点)", "S2 uniform 4-slot (new fixed pt 100–250)"),
        ("S3_PatC_windowed", "#d62728", "v-", "S3 窓重み4スロット (<100歩で低ノルム新固定点)", "S3 windowed 4-slot (low-norm fixed pt <100)"),
    ]
    for key, col, st, lja, len_ in styles:
        rec = inj_map[key]
        ys = [rec["nrm_start"]] + [cp["nrm"] for cp in rec["checkpoints"]]
        ax3.plot(steps_cp, ys, st, color=col, lw=2.0, ms=6, label=lja if ja else len_)
    ax3.set_xlabel("反復ステップ" if ja else "Iteration Step")
    ax3.set_ylabel(r"成長率 $\|P\|$" if ja else r"Growth Rate $\|P\|$")
    ax3.set_ylim(0.30, 0.95)
    ax3.set_title("(c) 1,000 ステップ長期スイープ：||P|| 推移と停止先" if ja else "(c) 1000-Step Sweep: ||P|| Evolution & Freeze Targets", fontsize=10.8)
    ax3.legend(fontsize=7.8, loc="center right")
    ax3.grid(alpha=0.3)

    # (d) 4 スロットの形式フーリエ合成強度 |Ψ(θ)|^2 (読出し側合成)
    ax4 = fig.add_subplot(2, 2, 4)
    grid = np.linspace(0.0, 2.0 * np.pi, 720, endpoint=False)
    for key, col, ls, lja, len_ in [
        ("S2_ctrl", "#1f77b4", "--", "S2 単一スロット (FWHM=1.000, 一様)", "S2 1-slot (FWHM=1.000, flat)"),
        ("S2_PatA_eps1.00", "#ff7f0e", "-", "S2 等振幅4スロット (形式合成 FWHM=0.228, P/avg=4.00)", "S2 uniform 4-slot (formal FWHM=0.228, P/avg=4.00)"),
        ("S2_PatC_windowed", "#2ca02c", "-.", "S2 窓重み4スロット (形式合成 FWHM=0.279)", "S2 windowed 4-slot (formal FWHM=0.279)"),
        ("S3_PatC_windowed", "#d62728", ":", "S3 窓重み (1000歩新固定点 FWHM=0.304)", "S3 windowed (1000-step fixed pt FWHM=0.304)"),
    ]:
        # 初期（S2_PatA は理想 1/4、S3_PatC は 1000歩固定点）のエネルギー分布と位相差で実測再現
        if key == "S2_PatA_eps1.00":
            E = [0.25, 0.25, 0.25, 0.25]
            ph = [0.0, 0.25, 0.50, 0.75]
        elif key == "S2_PatC_windowed":
            E = inj_map[key]["d2_E_end"]
            ph = [0.0, 0.25, 0.50, 0.75]
        elif key == "S3_PatC_windowed":
            E = inj_map[key]["d2_E_end"]
            # ピーク変位 +0.2531 を反映
            ph = [0.0, 0.25 - 0.2531, 0.50 - 2 * 0.2531, 0.75 - 3 * 0.2531]
        else:
            E = [1.0, 0.0, 0.0, 0.0]
            ph = [0.0, 0.0, 0.0, 0.0]
        psi = sum(np.sqrt(e) * np.exp(1j * ((m + 1) * grid + ph[m])) for m, e in enumerate(E) if e > 1e-12)
        intens = np.abs(psi) ** 2
        ax4.plot(grid / np.pi, intens, ls=ls, color=col, lw=2.2, label=lja if ja else len_)
    ax4.set_xlabel(r"合成パラメータ $\theta / \pi$ (読出し側)" if ja else r"Synthesis Parameter $\theta / \pi$ (readout)")
    ax4.set_ylabel(r"形式合成強度 $|\Psi(\theta)|^2$" if ja else r"Formal Synthesis Intensity $|\Psi(\theta)|^2$")
    ax4.set_xlim(0, 2.0)
    ax4.set_ylim(0, 4.4)
    ax4.set_title("(d) 直交 4 スロットの形式フーリエ合成強度（ディリクレ核比較）" if ja else "(d) Formal Fourier Synthesis of 4 Orthogonal Slots (Dirichlet Kernel)", fontsize=10.8)
    ax4.legend(fontsize=7.8, loc="upper right")
    ax4.grid(alpha=0.3)

    fig.suptitle(
        "図 2：関係 3 軸エネルギー配分、直交 4 スロット 1,000 歩推移（第 4 層 vs 新固定点）、および形式合成強度"
        if ja else
        "Fig. 2: Global 3-Axis Energy Share, 1000-Step 4-Slot Evolution (Layer 4 vs New Fixed Points), and Formal Synthesis",
        fontsize=12.2, fontweight="bold", y=0.995
    )
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_both(fig, f"fig_d_report2_xyzt_coords_and_lifetime_{lang}")


def plot_fig3(data, lang):
    """
    図 3: 八元数極形式 o = A(cosθ + n sinθ) による虚 7 軸 (1..7) の 2 次元波形比較
    倍音を入れる前 (S2_ctrl: N=1) vs 入れた後 (S2_PatC_windowed: N=4, S2_PatA_eps1.00: N=4)
    """
    setup_font(lang)
    ja = (lang == "ja")

    # S2 (U_tau1000) の実測外側 8 軸エネルギーから A0 と虚 7 軸方向ベクトル n_1..n_7 を厳密抽出
    U_s2 = data["npz"]["U_tau1000"]
    U6 = U_s2.reshape(8, 8, 8, 8, 8, 8)
    e_out = (
        np.sum(U6 ** 2, axis=(1, 2, 3, 4, 5))
        + np.sum(U6 ** 2, axis=(0, 1, 3, 4, 5))
        + np.sum(U6 ** 2, axis=(0, 1, 2, 3, 5))
    ) / 3.0
    amp_out = np.sqrt(np.maximum(e_out, 0.0))  # shape (8,)
    A_real = float(amp_out[0])
    n_imag = amp_out[1:]  # 虚軸 1..7 の実測振幅（主 3 軸 3, 4, 7 が支配的）
    n_norm = float(np.linalg.norm(n_imag))
    n_unit = n_imag / max(n_norm, 1e-15)

    theta = np.linspace(0.0, 2.0 * np.pi, 720, endpoint=False)

    # 3 ケースの倍音重み (m=1..4) と位相オフセット
    cases = [
        (
            "単一スロット (S2_ctrl: n=1 のみ)" if ja else "Single Slot (S2_ctrl: n=1 Only)",
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
        ),
        (
            "4 スロット窓重み (S2_PatC: 形式合成 n=1–4)" if ja else "4-Slot Windowed (S2_PatC: Formal n=1–4)",
            [np.sqrt(0.8205), np.sqrt(0.1154), np.sqrt(0.0513), np.sqrt(0.0128)],
            [0.0, 0.25, 0.50, 0.75],
        ),
        (
            "4 スロット等振幅 (S2_PatA: 形式合成 n=1–4)" if ja else "4-Slot Uniform (S2_PatA: Formal n=1–4)",
            [0.5, 0.5, 0.5, 0.5],
            [0.0, 0.25, 0.50, 0.75],
        ),
    ]

    # 虚軸 1..7 の色（主 3 軸 3, 4, 7 を鮮明に、残余 4 軸 1, 2, 5, 6 を薄めに）
    colors7 = {
        1: "#aaaaaa",
        2: "#888888",
        3: "#2ca02c",  # Fano 主軸
        4: "#1f77b4",  # Fano 主軸
        5: "#bbbbbb",
        6: "#999999",
        7: "#d62728",  # Fano 主軸
    }

    fig, axes = plt.subplots(2, 3, figsize=(16.5, 8.8), dpi=200, sharex=True)

    for col_i, (title, weights, phases) in enumerate(cases):
        ax_top = axes[0, col_i]
        ax_bot = axes[1, col_i]

        # 実部波形: o_0(θ) = Σ_m w_m * A_real * cos(m*θ + φ_m)
        w_real = np.zeros_like(theta)
        # 虚 7 軸波形: o_k(θ) = Σ_m w_m * n_imag[k-1] * sin(m*θ + φ_m)
        w_im = np.zeros((7, len(theta)), dtype=np.float64)

        for m_idx, (wm, ph) in enumerate(zip(weights, phases), start=1):
            if wm <= 0:
                continue
            # ピークを中央 θ = π に揃えて見やすくするため位相シフト (θ - π)
            arg = m_idx * (theta - np.pi) + (ph - m_idx * 0.25)
            w_real += wm * A_real * np.cos(arg)
            for k in range(7):
                # 局在パルスが見やすいよう cos/sin の位相を揃えた o = A(cosθ + n sinθ) 表現
                # 実部 cos と虚部 sin の直交位相をそのまま維持
                w_im[k] += wm * n_imag[k] * np.sin(arg)

        # 上段：虚 7 軸 (1..7) + 実部 (0) の 2 次元波形
        ax_top.plot(theta / np.pi, w_real, color="black", ls="--", lw=1.3, alpha=0.8,
                    label="実部 0: $A_0\\cos\\theta$" if ja else "Real 0: $A_0\\cos\\theta$")
        for k in range(1, 8):
            is_main = k in (3, 4, 7)
            lw = 2.2 if is_main else 1.0
            alpha = 0.95 if is_main else 0.65
            lbl = f"虚軸 {k} (主3軸)" if (ja and is_main) else (f"Imag {k} (main 3D)" if (not ja and is_main) else (f"虚軸 {k}" if ja else f"Imag {k}"))
            ax_top.plot(theta / np.pi, w_im[k - 1], color=colors7[k], lw=lw, alpha=alpha, label=lbl)

        ax_top.axhline(0, color="gray", lw=0.6, alpha=0.5)
        ax_top.set_title(title, fontsize=11, fontweight="bold")
        ax_top.set_ylim(-1.35, 1.35)
        ax_top.grid(alpha=0.3)
        if col_i == 0:
            ax_top.set_ylabel("各軸の振幅 $o_k(\\theta)$" if ja else "Axis Amplitude $o_k(\\theta)$")
        if col_i == 2:
            ax_top.legend(fontsize=7.6, loc="upper right", ncol=2)

        # 下段：八元数全体ノルム 2 乗 |o(θ)|^2 = o_0^2 + Σ_{k=1}^7 o_k^2（および虚部2乗和）による局在包絡線
        # 複素解析信号（実部 cos + 虚部 sin の合成強度）で波束局在を可視化
        env_im2 = np.sum(w_im ** 2, axis=0)
        env_tot2 = w_real ** 2 + env_im2
        # ピーク正規化と FWHM 計算
        # ※ 実数 sin の二乗は 0 点を跨ぐため、解析包絡（複素八元数波束 |Σ w_m e^{i m θ}|^2）も併記
        psi_env = np.zeros_like(theta, dtype=np.complex128)
        for m_idx, (wm, ph) in enumerate(zip(weights, phases), start=1):
            if wm > 0:
                arg = m_idx * (theta - np.pi) + (ph - m_idx * 0.25)
                psi_env += wm * np.exp(1j * arg)
        env_analytic = np.abs(psi_env) ** 2
        fwhm_frac = float(np.mean(env_analytic >= 0.5 * np.max(env_analytic)))

        ax_bot.fill_between(theta / np.pi, 0, env_im2, color="#1f77b4", alpha=0.25,
                            label=r"虚7軸和 $\sum_{k=1}^7 o_k(\theta)^2$" if ja else r"Imag 7-axis $\sum_{k=1}^7 o_k(\theta)^2$")
        ax_bot.plot(theta / np.pi, env_tot2, color="#1f77b4", lw=1.6,
                    label=r"$|o(\theta)|^2$ (瞬時値)" if ja else r"$|o(\theta)|^2$ (instant.)")
        ax_bot.plot(theta / np.pi, env_analytic, color="#d62728", lw=2.2, ls="-",
                    label=f"包絡線 (FWHM={fwhm_frac:.3f})" if ja else f"Envelope (FWHM={fwhm_frac:.3f})")
        ax_bot.set_xlabel(r"合成パラメータ $\theta / \pi$ (読出し側)" if ja else r"Synthesis Parameter $\theta / \pi$ (readout)")
        ax_bot.set_xlim(0, 2.0)
        ax_bot.set_ylim(0, 4.3)
        ax_bot.grid(alpha=0.3)
        ax_bot.legend(fontsize=8.3, loc="upper right")
        if col_i == 0:
            ax_bot.set_ylabel("形式合成強度・包絡線" if ja else "Formal Synthesis Intensity / Envelope")

    fig.suptitle(
        "図 3：八元数極形式 $o = A(\\cos\\theta + \\mathbf{n}\\sin\\theta)$ に基づく虚 7 軸 (1–7) の形式合成 2 次元波形比較（単一 vs 4 スロット）"
        if ja else
        "Fig. 3: Formal 2D Waveforms of Imaginary Axes 1–7 in Polar Octonion Form $o = A(\\cos\\theta + \\mathbf{n}\\sin\\theta)$ (1 Slot vs 4 Slots)",
        fontsize=12.0, fontweight="bold", y=0.995
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    save_both(fig, f"fig_d_report3_octonion_waveforms_harmonics_{lang}")


def main():
    os.makedirs("results", exist_ok=True)
    data = load_all()
    for lang in ("ja", "en"):
        plot_fig1(data, lang)
        plot_fig2(data, lang)
        plot_fig3(data, lang)
    print("All 12 figure files (3 figures x 2 languages x PNG/SVG) generated successfully.")


if __name__ == "__main__":
    main()
