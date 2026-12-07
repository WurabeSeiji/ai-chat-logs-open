#!/usr/bin/env python3
"""
第 1 論文の図を作る（rev 5：全面書き直し）。

入力は測定スクリプト run_paper1_s3_localization_precision_20261207.py（rev 4）の出力だけである。
  runs/paper1_s3_precision_v2/summary.json
  runs/paper1_s3_precision_v2/series_1C_asym_matrix/<条件>_block_readout_1step_p512.npy
  runs/paper1_s3_precision_v2/series_1C_asym_matrix/<条件>_{1step_p512,check_p256}/trajectory.tsv

決まり
  - 図は節の問いごとに 1 枚。ファイル名の先頭が論文の節番号（fig3_1 は 3 節の 1 枚目）。
  - 偶数歩と奇数歩は同じ枠に重ねない（この系は 2 歩周期で値が交替する）。
  - 軸と凡例は量の意味を日本語で書き、測定スクリプトの変数名は括弧で添える。
  - 題には描いた量だけを書く。解釈は書かない。
  - 図に使った数値は、図と同じ名前の .tsv に書き出す。
  - 図の中の数値はすべて入力から取る。手で打った数値は、どの歩を見せるかの選択（下の定数）だけである。
  - 図化側で使う計算は、引き算・絶対値・偏角・二乗和の平方根だけである（割り算をしない）。
    例外は fig4_2 の初期値の式（測定スクリプトの説明 6 の式そのもの）で、図の説明に明記する。

使い方
  /usr/bin/python3 plot_paper1_figures_20261207.py            全部の図
  /usr/bin/python3 plot_paper1_figures_20261207.py fig6_1     名前が fig6_1 で始まる図だけ
  /usr/bin/python3 plot_paper1_figures_20261207.py --list     図の一覧
  /usr/bin/python3 plot_paper1_figures_20261207.py --run-dir DIR   入力フォルダを変える
  図 2-1・2-2・4-5・5-1・6-5・9-2 は、追加の読出し readout_paper1_supplement_20261207.py の出力
  （runs/paper1_readouts_v1/）も読む。先にそちらを走らせる。

以前の版（Antigravity の rev 2 と、図 6・図 7 を足した rev 3・rev 4）の図は使わない。
rev 2 の原本は runs/repro_test_paper1_rev3_vs_v1_20261207/programs_snapshot/rev2_original/ にある。
"""

import argparse
import json
import os
import sys
from fractions import Fraction

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import tri_bigexp_io as tbio
import readout_paper1_supplement_20261207 as RO

DEFAULT_RUN_DIR = os.path.join(SCRIPT_DIR, "runs", "paper1_s3_precision_v2")
RUN_DIR = DEFAULT_RUN_DIR
FIG_DIR = os.path.join(RUN_DIR, "figures")
READOUT_DIR = os.path.join(SCRIPT_DIR, "runs", "paper1_readouts_v1")  # 追加の読出しの出力

# ---- 見せ方の選択（数値の手入力はここだけ） ---------------------------------------------
T_START = 10                       # 時間変化の図で描き始める歩（最初の数歩の立ち上がりは fig4_3・fig4_4 で別に見せる）
MAP_TAUS = (0, 1, 2, 10, 11, 400)  # 位置の地図を描く歩
BASE = "amp_base_2to1_p90"
GROUPS_1C = {
    "振幅を変える（比 2:1、φ0 = 90°）": ["amp_weak_2to1_p90", "amp_base_2to1_p90", "amp_strong_2to1_p90"],
    "実部と虚部の比を変える（φ0 = 90°）": ["ratio_4to1_p90", "amp_base_2to1_p90", "ratio_1to1_p90"],
    "φ0 を変える（振幅 0.16, 0.08）": ["phi_0deg", "phi_30deg", "phi_45deg", "phi_60deg", "amp_base_2to1_p90",
                                    "phi_120deg", "phi_180deg", "phi_m90deg"],
}
PALETTE = ["#4C78A8", "#E45756", "#F58518", "#54A24B", "#B279A2", "#72B7B2", "#9D755D", "#333333"]

plt.rcParams.update({
    "font.family": "Hiragino Sans",
    "axes.unicode_minus": False,
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 110,
    "savefig.dpi": 200,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


# ---- 共通の道具 --------------------------------------------------------------------------
def wrap_deg(x):
    """角度の差を -180°〜180° に収める。"""
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def cond_label(entry: dict) -> str:
    """系列 1C の条件を (ε_re, ε_im, φ0) で書く。値は summary.json の params から取る。"""
    p = entry["params"]
    return "(%.2f, %.2f, %d°)" % (float(Fraction(p["eps_re"])), float(Fraction(p["eps_im"])), p["phi0_deg"])


def center_phase(aux: dict) -> dict:
    """読出しプログラム readout_paper1_supplement_20261207.py の center_phase と同じもの（定義は 1 か所）。"""
    return RO.center_phase(aux)


def eff_norm_series(traj_path: str):
    """trajectory.tsv から実効ノルム（測定スクリプトの eff_tri_norm と同じ式）を歩ごとに出す。"""
    rows = tbio.load_trajectory(traj_path)
    taus = [int(rows[i]["tau"]) for i in range(1, len(rows))]
    eff = [2.0 ** (rows[i]["k_tri"] + rows[i]["norm_log2"] - 3.0 * rows[i - 1]["norm_log2"]) for i in range(1, len(rows))]
    return np.array(taus), np.array(eff)


def finish(fig, name: str, header: list, rows: list, note: str = "") -> str:
    """図を保存し、使った数値を同じ名前の .tsv に書く。"""
    os.makedirs(FIG_DIR, exist_ok=True)
    out = os.path.join(FIG_DIR, name + ".png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    with open(os.path.join(FIG_DIR, name + ".tsv"), "w", encoding="utf-8") as f:
        if note:
            f.write("# " + note + "\n")
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(("%.17g" % v) if isinstance(v, float) else str(v) for v in r) + "\n")
    return out


def legend_below(fig, ax, ncol=4, y=-0.02):
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, y), ncol=ncol, frameon=True)


# ---- 2 節：精度の有効範囲 -----------------------------------------------------------------
def fig2_3_precision_range(data: dict) -> str:
    """256 ビットと 512 ビットの走行を比べる（系列 1C の全条件）。
    上段：実効ノルムの毎歩の値。256 ビット（左）と 512 ビット（右）。
    下段：τ = 200, 400 での 2 精度の差。長さ amp_1 の差（左）と位相 arg s_1 の差（右）。縦軸は対数。差が 0 の点は図の下端に置く。
    """
    s1c = data["series_1C"]
    sdir = os.path.join(RUN_DIR, "series_1C_asym_matrix")
    tags = list(s1c.keys())
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0))
    rows = []
    for i, tag in enumerate(tags):
        col = PALETTE[i % len(PALETTE)]
        ls = "-" if i < len(PALETTE) else "--"
        lbl = cond_label(s1c[tag])
        for ax, sub, bits in ((axes[0, 0], "check_p256", 256), (axes[0, 1], "1step_p512", 512)):
            t, e = eff_norm_series(os.path.join(sdir, f"{tag}_{sub}", "trajectory.tsv"))
            ax.plot(t, e, lw=1.3, color=col, linestyle=ls, label=lbl)
            rows += [("eff_norm", tag, bits, int(a), float(b)) for a, b in zip(t, e)]
        c512 = center_phase(s1c[tag]["traj_1step_aux"])
        for tau in (200, 400):
            c256 = center_phase({k: [v] for k, v in s1c[tag]["aux_check_p256"][str(tau)].items()})
            d_amp = float(abs(c512["amp"][tau, 1] - c256["amp"][0, 1]))
            d_ph = float(abs(wrap_deg(c512["phase"][tau, 1] - c256["phase"][0, 1])))
            rows.append(("abs_diff_amp1", tag, "256vs512", tau, d_amp))
            rows.append(("abs_diff_phase1_deg", tag, "256vs512", tau, d_ph))
            x = i + (-0.15 if tau == 200 else 0.15)
            mk = "o" if tau == 200 else "s"
            for ax, v in ((axes[1, 0], d_amp), (axes[1, 1], d_ph)):
                if np.isnan(v):
                    continue
                ax.plot([x], [max(v, 1e-18)], mk, color=col, ms=7, mec="black", mew=0.6,
                        label=f"τ = {tau}" if i == 0 else None)
    for ax, bits in ((axes[0, 0], 256), (axes[0, 1], 512)):
        ax.set_xlabel("τ（毎歩）")
        ax.set_ylabel("実効ノルム（eff_tri_norm）、対数軸")
        ax.set_yscale("log")
        ax.set_title(f"{bits} ビットの走行：実効ノルム")
    for ax, ttl, yl in ((axes[1, 0], "2 精度の差：スライス 1 の長さ amp_1", "|256 ビットの値 − 512 ビットの値|"),
                        (axes[1, 1], "2 精度の差：スライス 1 の位相 arg s_1", "|256 ビットの値 − 512 ビットの値|（度）")):
        ax.set_yscale("log")
        ax.set_xticks(range(len(tags)))
        ax.set_xticklabels([cond_label(s1c[t]) for t in tags], rotation=60, ha="right", fontsize=8)
        ax.set_title(ttl)
        ax.set_ylabel(yl)
        ax.legend(loc="best")
    legend_below(fig, axes[0, 0], ncol=5, y=0.0)
    fig.suptitle("図 2-3：256 ビットと 512 ビットの比較（系列 1C、13 条件。条件は (ε_re, ε_im, φ0)）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return finish(fig, "fig2_3_precision_range", ["quantity", "condition", "bits", "tau", "value"], rows,
                  "amp_1・phase_1 は center_phase() の定義。φ0 = 180° は s_1 = 0 で位相の値なし")


# ---- 3 節：壊れないか ---------------------------------------------------------------------
def fig3_1_stages_survival(data: dict) -> str:
    """系列 1A：4 段階（R1, C2, H4, O8）× 振幅 3 通りの、τ = 0, 10, 40, 200 での値（512 ビット。白抜きは 256 ビット）。
    行：置いた波形との重なり（init_ov）／置いた範囲の中にある割合（in_sub）／追加した側のエネルギーの割合（E_pr）／優勢な成分の数（dom）。
    横軸は記録した 4 つの歩を等間隔に並べたもの（時間の目盛りではない）。
    """
    s1a = data["series_1A"]
    stages = ["R1", "C2", "H4", "O8"]
    eps_list = sorted({k.split("_eps")[1] for k in s1a}, key=float)
    quantities = [("init_ov", "置いた波形との重なり\n（init_ov）"), ("in_sub", "置いた範囲の中にある割合\n（in_sub）"),
                  ("E_pr", "追加した側のエネルギーの割合\n（E_pr）"), ("dom", "優勢な成分の数\n（dom）")]
    fig, axes = plt.subplots(len(quantities), len(stages), figsize=(15.0, 12.0), sharex=True)
    rows = []
    for c, st in enumerate(stages):
        for r, (key, ylab) in enumerate(quantities):
            ax = axes[r, c]
            for i, eps in enumerate(eps_list):
                e = s1a[f"{st}_eps{eps}"]
                taus = sorted(e["prec512"].keys(), key=int)
                y512 = [e["prec512"][t][key] for t in taus]
                y256 = [e["prec256"][t][key] for t in taus]
                ax.plot(range(len(taus)), y512, "o-", color=PALETTE[i], lw=1.6, ms=6, label=f"ε = {eps}（512 ビット）")
                ax.plot(range(len(taus)), y256, "s", color=PALETTE[i], ms=10, mfc="none", mew=1.2, label=f"ε = {eps}（256 ビット）")
                rows += [(st, eps, key, int(t), 512, float(a)) for t, a in zip(taus, y512)]
                rows += [(st, eps, key, int(t), 256, float(a)) for t, a in zip(taus, y256)]
            ax.set_xticks(range(len(taus)))
            ax.set_xticklabels([f"τ={t}" for t in taus])
            if c == 0:
                ax.set_ylabel(ylab, labelpad=14)
            if r == 0:
                ax.set_title(f"{st}")
            if key != "dom":
                ax.set_ylim(-0.05, 1.08)
    legend_below(fig, axes[0, 0], ncol=3, y=0.02)
    fig.suptitle("図 3-1：4 段階の状態を置いたあとの経過（系列 1A、振幅 3 通り、2 精度）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0.03, 1, 0.97))
    return finish(fig, "fig3_1_stages_survival", ["stage", "eps", "quantity", "tau", "bits", "value"], rows)


def fig3_2_real_amplitude_sweep(data: dict) -> str:
    """系列 1B：H4 の状態を実部だけで置き、振幅 ε を 25 通りに変えた τ = 100 の値（512 ビット）。
    上段：t・R・Q と t + R／実効ノルム ‖Tri‖／優勢な成分の数。
    下段：同じ 3 つを、‖Tri‖ が最も大きく跳ぶ 2 点の前後だけ拡大したもの（跳ぶ 2 点は値から自動で選ぶ。赤い帯）。
    """
    s1b = data["series_1B"]
    keys = sorted(s1b.keys(), key=float)
    eps = np.array([float(k) for k in keys])
    get = lambda name: np.array([s1b[k]["prec512"]["tau100"][name] for k in keys], dtype=float)
    t, R, Q, tri, dom = get("t"), get("R"), get("Q"), get("norm_Tri_T"), get("dom_nz")
    j = int(np.argmax(np.abs(np.diff(tri))))
    lo, hi = float(eps[j]), float(eps[j + 1])
    near = [i for i in range(len(eps)) if abs(i - j) <= 4 or abs(i - (j + 1)) <= 4]
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.2))
    for r, idx in enumerate((list(range(len(eps))), near)):
        idx = np.array(idx)
        ax = axes[r, 0]
        ax.plot(eps[idx], t[idx], "o-", color=PALETTE[0], lw=1.5, ms=4, label="t：背景のうち元の形のままの部分")
        ax.plot(eps[idx], R[idx], "s-", color=PALETTE[2], lw=1.5, ms=4, label="R：背景の変形した部分")
        ax.plot(eps[idx], Q[idx], "^-", color=PALETTE[3], lw=1.5, ms=4, label="Q：追加した状態")
        ax.plot(eps[idx], (t + R)[idx], "k--", lw=1.2, label="t + R")
        ax.set_ylabel("長さ（t, R, Q）")
        axes[r, 1].plot(eps[idx], tri[idx], "o-", color=PALETTE[0], lw=1.5, ms=4)
        axes[r, 1].set_ylabel("実効ノルム ‖Tri‖（norm_Tri_T）")
        axes[r, 2].plot(eps[idx], dom[idx], "o-", color=PALETTE[1], lw=1.5, ms=4)
        axes[r, 2].set_ylabel("優勢な成分の数（dom_nz）")
        for ax in axes[r]:
            ax.axvspan(lo, hi, color="#E45756", alpha=0.22)
            ax.set_xlabel("置いた振幅 ε" + ("（全範囲）" if r == 0 else f"（{lo:.2f} と {hi:.2f} の前後を拡大）"))
    axes[0, 0].set_title("t・R・Q")
    axes[0, 1].set_title("実効ノルム")
    axes[0, 2].set_title("優勢な成分の数")
    legend_below(fig, axes[0, 0], ncol=4, y=0.02)
    fig.suptitle(f"図 3-2：実部だけで置いた H4 の状態、振幅 25 通り（系列 1B、τ = 100、512 ビット）。赤い帯は ε = {lo:.2f} と {hi:.2f} の間",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0.03, 1, 0.96))
    rows = [(k, float(a), float(b), float(c), float(d), int(e)) for k, a, b, c, d, e in zip(keys, t, R, Q, tri, dom)]
    return finish(fig, "fig3_2_real_amplitude_sweep", ["eps", "t", "R", "Q", "norm_Tri_T", "dom_nz"], rows)


def fig3_3_sweep_checks(data: dict) -> str:
    """系列 1B の確かめ：t + R − 1／256 ビットと 512 ビットの ‖Tri‖ の差／τ = 40 と τ = 100 の ‖Tri‖ の差。
    2 枚目と 3 枚目は対数軸。差が 0 の点は図の下端に置く。
    """
    s1b = data["series_1B"]
    keys = sorted(s1b.keys(), key=float)
    eps = np.array([float(k) for k in keys])
    tr1 = np.array([s1b[k]["prec512"]["tau100"]["t_plus_R_minus_1"] for k in keys])
    d256 = np.array([s1b[k]["d256_norm_Tri_tau100"] for k in keys])
    d40 = np.array([s1b[k]["prec512"]["diff_40_100_norm_Tri"] for k in keys])
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    axes[0].plot(eps, tr1, "o-", color=PALETTE[0], ms=4)
    axes[0].set_ylabel("t + R − 1")
    axes[0].set_title("t + R の 1 からのずれ（τ = 100）")
    axes[1].plot(eps, np.maximum(np.abs(d256), 1e-18), "o", color=PALETTE[1], ms=5)
    axes[1].set_yscale("log")
    axes[1].set_ylabel("|256 ビット − 512 ビット|")
    axes[1].set_title("2 精度の ‖Tri‖ の差（τ = 100）")
    axes[2].plot(eps, np.maximum(np.abs(d40), 1e-18), "o", color=PALETTE[3], ms=5)
    axes[2].set_yscale("log")
    axes[2].set_ylabel("|τ = 40 の値 − τ = 100 の値|")
    axes[2].set_title("‖Tri‖ の τ = 40 と τ = 100 の差（512 ビット）")
    for ax in axes:
        ax.set_xlabel("置いた振幅 ε")
    fig.suptitle("図 3-3：系列 1B の確かめ（25 通り）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    rows = [(k, float(a), float(b), float(c)) for k, a, b, c in zip(keys, tr1, d256, d40)]
    return finish(fig, "fig3_3_sweep_checks", ["eps", "t_plus_R_minus_1", "d256_norm_Tri_tau100", "diff_40_100_norm_Tri"], rows)


# ---- 4 節：何として見えるか ---------------------------------------------------------------
def fig4_1_readout_method(data: dict) -> str:
    """基準条件で、スライスの長さを 2 通りに読む。
    左列：固定した参照 1 本で読んだ長さ。縦軸は追加した状態（4 枚のスライスの二乗和の平方根。rev 2 の q_norm と同じ量）、
          横軸は同じ参照で読んだ背景の長さ |bg_u|。点 1 個が 1 歩で、色は τ。時間の順には並べていない。
    右列：参照と、それを内側で 90° 回した参照の 2 本で読んだ長さ amp_m（スライス m = 0..3）を τ に対して描く。
    上段は偶数歩、下段は奇数歩。
    """
    aux = data["series_1C"][BASE]["traj_1step_aux"]
    c = center_phase(aux)
    g = np.array(aux["bg_u"], dtype=float)
    bg_len = np.sqrt(g[:, 0] ** 2 + g[:, 1] ** 2)
    n = c["amp"].shape[0]
    taus = np.arange(n)
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.4))
    for r, (sel, name) in enumerate(((slice(T_START, n, 2), "偶数歩"), (slice(T_START + 1, n, 2), "奇数歩"))):
        start = sel.start
        ax = axes[r, 0]
        sc = ax.scatter(bg_len[sel], c["fixed_len"][sel], c=taus[sel], cmap="viridis", s=22, edgecolor="none")
        fig.colorbar(sc, ax=ax, pad=0.02, label="τ")
        ax.set_xlim(left=0.0)
        ax.set_ylim(bottom=0.0)
        ax.set_xlabel("同じ参照で読んだ背景の長さ |bg_u|")
        ax.set_ylabel("固定した参照で読んだ、追加した状態の長さ")
        ax.set_title(f"固定した参照 1 本で読んだ長さ：{name}（点 1 個が 1 歩）")
        ax = axes[r, 1]
        for m in range(4):
            ax.plot(taus[sel], c["amp"][sel, m], lw=1.8, color=PALETTE[m], linestyle=["-", "-", "--", ":"][m],
                    label=f"スライス {m}（B = {m}）")
        ax.set_title(f"参照 2 本で読んだ長さ amp_m：{name}")
        ax.set_xlabel(f"τ（{name}だけ、τ = {start} 以降）")
        ax.set_ylabel("長さ")
        ax.legend(loc="center right")
    rows = [(int(t), float(bg_len[t]), float(c["fixed_len"][t])) + tuple(float(c["amp"][t, m]) for m in range(4)) for t in taus]
    fig.suptitle(f"図 4-1：スライスの長さの 2 通りの読み方（基準条件 {cond_label(data['series_1C'][BASE])}、512 ビット）",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return finish(fig, "fig4_1_readout_method", ["tau", "bg_fixed_len", "fixed_len", "amp_0", "amp_1", "amp_2", "amp_3"], rows)


def fig4_2_readout_check_tau0(data: dict) -> str:
    """τ = 0 での位相の読出しを、置いた初期値の式と比べる（系列 1C の 13 条件）。
    式：スライス 1 の係数は ε_re / 2 + ε_im · exp(i φ0)（測定スクリプトの説明 6 の初期値で、
    H4 の 4 枚のスライスに ε_re が等しく分かれ、スライス 1 だけに ε_im が足される）。横軸はその偏角。
    縦軸は読出し arg s_1（τ = 0）。右は 読出し − 式。係数が 0 の条件（φ0 = 180°）は位相の値がないので描かない。
    """
    s1c = data["series_1C"]
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.6))
    rows = []
    for i, (tag, e) in enumerate(s1c.items()):
        p = e["params"]
        z = float(Fraction(p["eps_re"])) / 2.0 + float(Fraction(p["eps_im"])) * np.exp(1j * np.radians(p["phi0_deg"]))
        if abs(z) < 1e-12:
            rows.append((tag, cond_label(e), float("nan"), float("nan")))
            continue
        pred = float(np.degrees(np.angle(z)))
        got = float(center_phase(e["traj_1step_aux"])["phase"][0, 1])
        rows.append((tag, cond_label(e), pred, got))
        col = PALETTE[i % len(PALETTE)]
        mk = "o" if i < len(PALETTE) else "D"
        axes[0].plot([pred], [got], mk, color=col, ms=9, mec="black", mew=0.6, label=cond_label(e))
        axes[1].plot([pred], [got - pred], mk, color=col, ms=9, mec="black", mew=0.6)
    lim = [min(r[2] for r in rows if r[2] == r[2]) - 5, max(r[2] for r in rows if r[2] == r[2]) + 5]
    axes[0].plot(lim, lim, color="gray", lw=0.8, linestyle=":")
    axes[0].set_xlabel("初期値の式の偏角（度）")
    axes[0].set_ylabel("読出し arg s_1、τ = 0（度）")
    axes[0].set_title("読出しと式（点線は両者が等しい線）")
    axes[1].set_xlabel("初期値の式の偏角（度）")
    axes[1].set_ylabel("読出し − 式（度）")
    axes[1].set_title("差")
    legend_below(fig, axes[0], ncol=4, y=0.02)
    fig.suptitle("図 4-2：τ = 0 の位相の読出しと初期値の式の比較（系列 1C。条件は (ε_re, ε_im, φ0)）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0.03, 1, 0.94))
    return finish(fig, "fig4_2_readout_check_tau0", ["condition", "params", "formula_deg", "readout_deg"], rows)


def load_block_array(path: str) -> np.ndarray:
    return np.load(path)["data"] if path.endswith(".npz") else np.load(path)


def load_json(name: str) -> dict:
    with open(os.path.join(READOUT_DIR, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


def load_blocks(data: dict, tag: str) -> dict:
    """ブロック別の読出し（測定スクリプトの extract_block_readout）を読む。
    amp(τ, A, B, C)   = sqrt(|z_pr|^2 + |zJ_pr|^2)                追加した状態の、その位置での長さ
    s(τ, A, B, C)     = z_pr * conj(z_bg) + zJ_pr * conj(zJ_bg)   追加した状態を、同じ位置の背景に対して読んだもの
    phase             = arg s（度）。amp が 0 の位置は値なし
    """
    info = data["series_1C"][tag]["block_readout_1step"]
    X = load_block_array(os.path.join(RUN_DIR, "series_1C_asym_matrix", info["file"]))
    f = {name: X[..., i] for i, name in enumerate(info["fields"])}
    zp, zpJ = f["z_pr_re"] + 1j * f["z_pr_im"], f["zJ_pr_re"] + 1j * f["zJ_pr_im"]
    zb, zbJ = f["z_bg_re"] + 1j * f["z_bg_im"], f["zJ_bg_re"] + 1j * f["zJ_bg_im"]
    amp = np.sqrt(np.abs(zp) ** 2 + np.abs(zpJ) ** 2)
    s = zp * np.conj(zb) + zpJ * np.conj(zbJ)
    ph = np.where(amp > 0, np.degrees(np.angle(s)), np.nan)
    blocks = [tuple(int(v) for v in x) for x in np.argwhere(np.any(amp > 0, axis=0))]
    placed = {b: bool(amp[(0,) + b] > 0) for b in blocks}
    return {"amp": amp, "phase": ph, "blocks": blocks, "placed": placed, "bg_e": f["bg_e"]}


def fig4_3_block_maps(data: dict) -> str:
    """基準条件で、追加した状態が外側の位置 (A, B, C) のどこにあるかを 6 つの歩で描く。
    マスは (A, C)。上段の色は長さ amp（B について二乗和の平方根）、マスの文字はその長さを持つ B。
    下段の色と数字は、同じ位置の背景に対して読んだ位相（度）。長さが 0 の位置は白。
    """
    bl = load_blocks(data, BASE)
    amp, ph = bl["amp"], bl["phase"]
    vmax = float(max(np.max(amp[t]) for t in MAP_TAUS))
    fig, axes = plt.subplots(2, len(MAP_TAUS), figsize=(3.55 * len(MAP_TAUS), 7.9))
    rows = []
    for c, t in enumerate(MAP_TAUS):
        a_ac = np.sqrt(np.sum(amp[t] ** 2, axis=1))
        b_ac = np.argmax(amp[t], axis=1)
        p_ac = np.take_along_axis(ph[t], b_ac[:, None, :], axis=1)[:, 0, :]
        ax = axes[0, c]
        im0 = ax.imshow(np.ma.masked_where(a_ac == 0, a_ac), origin="lower", cmap="viridis", vmin=0.0, vmax=vmax)
        ax.set_title(f"τ = {t}：長さ（{int(np.sum(amp[t] > 0))} か所）")
        ax2 = axes[1, c]
        im1 = ax2.imshow(np.ma.masked_where(a_ac == 0, p_ac), origin="lower", cmap="coolwarm", vmin=-90.0, vmax=90.0)
        ax2.set_title(f"τ = {t}：背景に対する位相（度）")
        for A in range(8):
            for C in range(8):
                if a_ac[A, C] > 0:
                    ax.text(C, A, f"B={b_ac[A, C]}", ha="center", va="center", fontsize=6.5,
                            color="white" if a_ac[A, C] < 0.7 * vmax else "black")
                    ax2.text(C, A, f"{p_ac[A, C]:.1f}", ha="center", va="center", fontsize=6.5)
                    rows.append((t, A, int(b_ac[A, C]), C, float(a_ac[A, C]), float(p_ac[A, C])))
        for a in (ax, ax2):
            a.set_xticks(range(8))
            a.set_yticks(range(8))
            a.set_xlabel("外側の位置 C")
            a.grid(False)
        if c == 0:
            ax.set_ylabel("外側の位置 A")
            ax2.set_ylabel("外側の位置 A")
    fig.colorbar(im0, ax=axes[0, :].tolist(), fraction=0.012, pad=0.01, label="長さ")
    fig.colorbar(im1, ax=axes[1, :].tolist(), fraction=0.012, pad=0.01, label="位相（度）")
    fig.suptitle(f"図 4-3：追加した状態のある位置（基準条件 {cond_label(data['series_1C'][BASE])}、512 ビット）",
                 fontsize=12.5, fontweight="bold", y=0.98)
    return finish(fig, "fig4_3_block_maps", ["tau", "A", "B", "C", "amp", "phase_deg"], rows)


def fig4_4_block_timeseries(data: dict) -> str:
    """基準条件で、長さのある全部の位置の長さと位相を歩ごとに描く。
    位置は 4 組に色分けする：B = 1 か B ≠ 1 か、τ = 0 で置いた位置か τ = 0 では空だった位置か。同じ組の線は重なる。
    上段：B = 1 の位置の長さ（偶数歩・奇数歩）と位相。下段：B ≠ 1 の位置の同じもの。縦軸は枠ごとに値の範囲に合わせる。
    """
    bl = load_blocks(data, BASE)
    amp, ph, blocks, placed = bl["amp"], bl["phase"], bl["blocks"], bl["placed"]
    n = amp.shape[0]
    taus = np.arange(n)
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 8.8))
    rows = []
    for r, is_b1 in enumerate((True, False)):
        sel_blocks = [b for b in blocks if (b[1] == 1) == is_b1]
        bname = "B = 1 の位置" if is_b1 else "B ≠ 1 の位置"
        for pl, col, ls in ((True, PALETTE[1], "-"), (False, PALETTE[0], "--")):
            grp = [b for b in sel_blocks if placed[b] == pl]
            lbl = ("τ = 0 で置いた位置" if pl else "τ = 0 では空だった位置") + f"（{len(grp)} か所）"
            for k, b in enumerate(grp):
                a = amp[(slice(None),) + b]
                p = ph[(slice(None),) + b]
                axes[r, 0].plot(taus[T_START::2], a[T_START::2], color=col, linestyle=ls, lw=1.5, label=lbl if k == 0 else None)
                od = T_START + 1
                axes[r, 1].plot(taus[od::2], a[od::2], color=col, linestyle=ls, lw=1.5, label=lbl if k == 0 else None)
                axes[r, 2].plot(taus[T_START:], p[T_START:], color=col, linestyle=ls, lw=1.5, label=lbl if k == 0 else None)
                rows += [(int(t), b[0], b[1], b[2], int(pl), float(a[t]), float(p[t])) for t in taus]
        axes[r, 0].set_title(f"{bname}の長さ：偶数歩")
        axes[r, 1].set_title(f"{bname}の長さ：奇数歩")
        axes[r, 2].set_title(f"{bname}の、背景に対する位相：毎歩")
        axes[r, 0].set_xlabel(f"τ（偶数歩、τ = {T_START} 以降）")
        axes[r, 1].set_xlabel(f"τ（奇数歩、τ = {T_START + 1} 以降）")
        axes[r, 2].set_xlabel(f"τ（毎歩、τ = {T_START} 以降）")
        axes[r, 0].set_ylabel("長さ")
        axes[r, 1].set_ylabel("長さ")
        axes[r, 2].set_ylabel("位相（度）")
        axes[r, 2].ticklabel_format(axis="y", useOffset=False)
        axes[r, 0].legend(loc="center right")
    fig.suptitle(f"図 4-4：位置ごとの長さと位相の経過（基準条件 {cond_label(data['series_1C'][BASE])}、512 ビット、全 {len(blocks)} か所）",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return finish(fig, "fig4_4_block_timeseries", ["tau", "A", "B", "C", "placed_at_tau0", "amp", "phase_deg"], rows)


# ---- 5 節：軌道 ---------------------------------------------------------------------------
def fig5_2_orbits(data: dict) -> str:
    """s_1（スライス 1 を一様な背景に対して読んだ複素数）の軌道を、条件ごとに 1 枠ずつ描く（τ = T_START 以降）。
    青は偶数歩、赤は奇数歩。黒丸は描き始めの点、白丸は τ = 400 の点。枠ごとに縦横同じ縮尺。
    """
    s1c = data["series_1C"]
    tags = list(s1c.keys())
    ncol = 5
    nrow = int(np.ceil(len(tags) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.5 * ncol, 3.6 * nrow))
    rows = []
    for i, tag in enumerate(tags):
        ax = axes.ravel()[i]
        s = center_phase(s1c[tag]["traj_1step_aux"])["s"][:, 1]
        for start, col, name in ((T_START, PALETTE[0], "偶数歩"), (T_START + 1, PALETTE[1], "奇数歩")):
            z = s[start::2]
            ax.plot(z.real, z.imag, "-", color=col, lw=1.4, label=name)
            ax.plot([z.real[0]], [z.imag[0]], "o", color="black", ms=5)
            ax.plot([z.real[-1]], [z.imag[-1]], "o", color="white", mec="black", ms=5)
        ax.set_aspect("equal", adjustable="datalim")
        ax.set_title(cond_label(s1c[tag]), fontsize=9.5)
        ax.set_xlabel("s_1 の実部", fontsize=8.5)
        ax.set_ylabel("s_1 の虚部", fontsize=8.5)
        ax.tick_params(labelsize=7.5)
        rows += [(tag, int(t), float(s[t].real), float(s[t].imag)) for t in range(len(s))]
    for k in range(len(tags), nrow * ncol):
        axes.ravel()[k].axis("off")
    legend_below(fig, axes.ravel()[0], ncol=2, y=0.03)
    fig.suptitle(f"図 5-2：s_1 の軌道（系列 1C、13 条件、τ = {T_START}〜400、512 ビット。黒丸が始点、白丸が τ = 400）",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0.04, 1, 0.96))
    return finish(fig, "fig5_2_orbits", ["condition", "tau", "s1_re", "s1_im"], rows)


# ---- 6 節：虚部でどう動くか ---------------------------------------------------------------
def _phase_change_figure(data: dict, group_title: str, tags: list, name: str, fig_no: str) -> str:
    s1c = data["series_1C"]
    fig, axes = plt.subplots(2, 2, figsize=(18.5, 9.0))
    rows = []
    for i, tag in enumerate(tags):
        c = center_phase(s1c[tag]["traj_1step_aux"])
        n = c["phase"].shape[0]
        taus = np.arange(n)
        col = PALETTE[i % len(PALETTE)]
        for m, r in ((1, 0), (0, 1)):
            for start, cc in ((T_START, 0), (T_START + 1, 1)):
                p = c["phase"][:, m]
                lbl = f"{cond_label(s1c[tag])}：τ = {start} で {p[start]:.2f}°" if p[start] == p[start] else f"{cond_label(s1c[tag])}：値なし"
                axes[r, cc].plot(taus[start::2], wrap_deg(p[start::2] - p[start]), lw=1.7, color=col, label=lbl)
        rows += [(tag, int(t), float(c["phase"][t, 0]), float(c["phase"][t, 1]), float(c["amp"][t, 0]), float(c["amp"][t, 1])) for t in taus]
    for r, m in ((0, 1), (1, 0)):
        for cc, (start, pname) in enumerate(((T_START, "偶数歩"), (T_START + 1, "奇数歩"))):
            ax = axes[r, cc]
            ax.set_title(f"スライス {m} の位相の、τ = {start} からの変化：{pname}")
            ax.set_xlabel(f"τ（{pname}、τ = {start} 以降）")
            ax.set_ylabel(f"arg s_{m} の変化（度）")
            ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8, title="条件 (ε_re, ε_im, φ0) と始点の値", title_fontsize=8)
    fig.suptitle(f"図 {fig_no}：一様な背景に対して読んだスライスの位相の変化 — {group_title}（系列 1C、512 ビット）",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return finish(fig, name, ["condition", "tau", "phase0_deg", "phase1_deg", "amp_0", "amp_1"], rows,
                  "phase は center_phase() の arg s_m。図は各線の始点の値を引いた変化")


def fig6_1_phase_vs_amplitude(data: dict) -> str:
    """振幅を 3 通りに変えたときの、スライス 1（上段）とスライス 0（下段）の位相の変化。左が偶数歩、右が奇数歩。
    各線は始点（τ = T_START または T_START + 1）の値を引いたもの。始点の値は凡例に書く。"""
    g = "振幅を変える（比 2:1、φ0 = 90°）"
    return _phase_change_figure(data, g, GROUPS_1C[g], "fig6_1_phase_vs_amplitude", "6-1")


def fig6_2_phase_vs_ratio(data: dict) -> str:
    """実部と虚部の比を 3 通りに変えたときの同じ図。"""
    g = "実部と虚部の比を変える（φ0 = 90°）"
    return _phase_change_figure(data, g, GROUPS_1C[g], "fig6_2_phase_vs_ratio", "6-2")


def fig6_3_phase_vs_phi0(data: dict) -> str:
    """φ0 を 8 通りに変えたときの同じ図。φ0 = 180° はスライス 1 の係数が 0 で位相の値がない。"""
    g = "φ0 を変える（振幅 0.16, 0.08）"
    return _phase_change_figure(data, g, GROUPS_1C[g], "fig6_3_phase_vs_phi0", "6-3")


def fig6_4_pitch(data: dict) -> str:
    """2 歩ごとの位相の進み（arg s_1 の、2 歩前の値との差）を歩ごとに描く。列は条件の 3 つの組、上段が偶数歩、下段が奇数歩。"""
    s1c = data["series_1C"]
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 9.0))
    rows = []
    for cidx, (gtitle, tags) in enumerate(GROUPS_1C.items()):
        for i, tag in enumerate(tags):
            p = center_phase(s1c[tag]["traj_1step_aux"])["phase"][:, 1]
            n = len(p)
            d2 = np.full(n, np.nan)
            d2[2:] = wrap_deg(p[2:] - p[:-2])
            for r, start in enumerate((T_START, T_START + 1)):
                axes[r, cidx].plot(np.arange(n)[start::2], d2[start::2], lw=1.6, color=PALETTE[i % len(PALETTE)], label=cond_label(s1c[tag]))
            rows += [(gtitle, tag, int(t), float(d2[t])) for t in range(n)]
        for r, pname in enumerate(("偶数歩", "奇数歩")):
            ax = axes[r, cidx]
            ax.axhline(0.0, color="gray", lw=0.8, linestyle=":")
            ax.set_title(f"{gtitle}：{pname}", fontsize=10)
            ax.set_xlabel(f"τ（{pname}）")
            ax.set_ylabel("2 歩での arg s_1 の進み（度）")
            ax.legend(loc="best", fontsize=8)
    fig.suptitle("図 6-4：2 歩ごとの位相の進み（系列 1C、512 ビット。条件は (ε_re, ε_im, φ0)）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return finish(fig, "fig6_4_pitch", ["group", "condition", "tau", "two_step_change_deg"], rows)


# ---- 7 節：折り返しか見かけか -------------------------------------------------------------
def fig7_1_step_size_and_long_run(data: dict) -> str:
    """左：1 歩での arg s_1 の変化の大きさの最大値と、2 歩での変化の大きさの最大値（τ = T_START 以降、13 条件）。
    中：τ = 4,000 まで走らせた 5 条件の arg s_1（512 ビットは線、256 ビットは白抜き。どれも偶数歩）。横軸は記録した歩を等間隔に並べたもの。
    右：同じ 5 条件のスライス 1 の長さ amp_1。
    """
    s1c = data["series_1C"]
    tags = list(s1c.keys())
    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.6))
    rows = []
    for i, tag in enumerate(tags):
        p = center_phase(s1c[tag]["traj_1step_aux"])["phase"][T_START:, 1]
        if np.all(np.isnan(p)):
            rows.append(("max_step", tag, float("nan"), float("nan")))
            continue
        m1 = float(np.nanmax(np.abs(wrap_deg(p[1:] - p[:-1]))))
        m2 = float(np.nanmax(np.abs(wrap_deg(p[2:] - p[:-2]))))
        rows.append(("max_step", tag, m1, m2))
        axes[0].bar(i - 0.2, m1, width=0.4, color=PALETTE[0], label="1 歩での変化の最大" if i == 0 else None)
        axes[0].bar(i + 0.2, m2, width=0.4, color=PALETTE[1], label="2 歩での変化の最大" if i == 0 else None)
    axes[0].axhline(180.0, color="gray", lw=0.9, linestyle=":")
    axes[0].set_xticks(range(len(tags)))
    axes[0].set_xticklabels([cond_label(s1c[t]) for t in tags], rotation=60, ha="right", fontsize=8)
    axes[0].set_ylabel("|arg s_1 の変化|の最大（度）")
    axes[0].set_title(f"1 歩・2 歩での位相の変化の最大（τ = {T_START} 以降。点線は 180°）")
    axes[0].legend(loc="upper left")
    k = 0
    for tag in tags:
        if "long4000" not in s1c[tag]:
            continue
        lg = s1c[tag]["long4000"]
        steps = sorted(lg.keys(), key=int)
        col = PALETTE[k % len(PALETTE)]
        k += 1
        c512 = [center_phase({kk: [v] for kk, v in lg[s]["aux"].items()}) for s in steps]
        axes[1].plot(range(len(steps)), [c["phase"][0, 1] for c in c512], "o-", color=col, lw=1.6, ms=5, label=cond_label(s1c[tag]))
        axes[2].plot(range(len(steps)), [c["amp"][0, 1] for c in c512], "o-", color=col, lw=1.6, ms=5, label=cond_label(s1c[tag]))
        for j, s in enumerate(steps):
            rows.append(("long", tag, int(s), 512, float(c512[j]["phase"][0, 1]), float(c512[j]["amp"][0, 1])))
            if "aux_p256" in lg[s]:
                c256 = center_phase({kk: [v] for kk, v in lg[s]["aux_p256"].items()})
                axes[1].plot([j], [c256["phase"][0, 1]], "s", color=col, ms=11, mfc="none", mew=1.3)
                axes[2].plot([j], [c256["amp"][0, 1]], "s", color=col, ms=11, mfc="none", mew=1.3)
                rows.append(("long", tag, int(s), 256, float(c256["phase"][0, 1]), float(c256["amp"][0, 1])))
        for ax in axes[1:]:
            ax.set_xticks(range(len(steps)))
            ax.set_xticklabels([f"τ={s}" for s in steps], fontsize=8)
    axes[1].set_ylabel("arg s_1（度）")
    axes[1].set_title("τ = 4,000 までの位相（線は 512 ビット、白抜きの四角は 256 ビット）")
    axes[2].set_ylabel("amp_1")
    axes[2].set_title("τ = 4,000 までの長さ")
    axes[1].legend(loc="upper center", bbox_to_anchor=(1.1, -0.12), ncol=5, fontsize=8.5, title="条件 (ε_re, ε_im, φ0)")
    fig.suptitle("図 7-1：位相の 1 歩の変化の大きさと、τ = 4,000 までの値（系列 1C）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return finish(fig, "fig7_1_step_size_and_long_run", ["kind", "condition", "v1", "v2", "v3", "v4"], rows,
                  "kind=max_step: v1=1 歩の最大, v2=2 歩の最大（度）。kind=long: v1=tau, v2=bits, v3=phase_1(deg), v4=amp_1")


def fig7_2_bg_ratio_and_phase(data: dict) -> str:
    """背景の 2 つの辺のエネルギーの比（測定スクリプトの bg_011_over_022。これは測定スクリプト側で割った値）と、
    スライス 1 の位相 arg s_1 を、同じ横軸で上下に並べる（偶数歩だけ）。列は条件の 3 つの組。
    丸印は測定スクリプトが記録した比の最小の歩（偶数歩にある場合だけ）。
    """
    s1c = data["series_1C"]
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 9.0), sharex=True)
    rows = []
    for cidx, (gtitle, tags) in enumerate(GROUPS_1C.items()):
        for i, tag in enumerate(tags):
            col = PALETTE[i % len(PALETTE)]
            y = np.array(s1c[tag]["traj_1step_compact"]["bg_011_over_022"], dtype=float)
            p = center_phase(s1c[tag]["traj_1step_aux"])["phase"][:, 1]
            n = len(y)
            t = np.arange(n)
            axes[0, cidx].plot(t[T_START::2], y[T_START::2], lw=1.6, color=col, label=cond_label(s1c[tag]))
            axes[1, cidx].plot(t[T_START::2], wrap_deg(p[T_START::2] - p[T_START]), lw=1.6, color=col, label=cond_label(s1c[tag]))
            tm = s1c[tag]["stats_1step"]["bg_011_min_tau"]
            if tm >= T_START and tm % 2 == 0:
                axes[0, cidx].plot([tm], [s1c[tag]["stats_1step"]["bg_011_min_val"]], "o", color=col, ms=7, mec="black", mew=0.7)
            rows += [(gtitle, tag, int(a), float(b), float(c)) for a, b, c in zip(t, y, p)]
        axes[0, cidx].set_title(f"{gtitle}\n背景の辺の比（bg_011_over_022）：偶数歩", fontsize=10)
        axes[1, cidx].set_title(f"arg s_1 の、τ = {T_START} からの変化：偶数歩", fontsize=10)
        axes[0, cidx].set_ylabel("辺 (0,1,1) と辺 (0,2,2) のエネルギーの比")
        axes[1, cidx].set_ylabel("arg s_1 の変化（度）")
        axes[1, cidx].set_xlabel("τ（偶数歩）")
        axes[0, cidx].legend(loc="best", fontsize=8)
    fig.suptitle("図 7-2：背景の辺の比と、スライス 1 の位相を同じ歩で並べる（系列 1C、512 ビット）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return finish(fig, "fig7_2_bg_ratio_and_phase", ["group", "condition", "tau", "bg_011_over_022", "phase1_deg"], rows)


# ---- 8 節：背景の応え ---------------------------------------------------------------------
def fig8_1_three_axis(data: dict) -> str:
    """系列 1D：状態を置く向きを 5 通り、振幅を 3 通りに変えたときの背景の値（512 ビット）。
    上段：背景の変形した部分の長さ R（τ = 40 と τ = 200）。下段：3 つの軸ごとの値 d_B1, d_B2, d_B3（τ = 200。0 の線より下が負）。
    列は振幅。縦軸は列ごとに値の範囲に合わせる。
    """
    s1d = data["series_1D"]
    amps = []
    dirs = []
    for k in s1d:
        a, d = k.split("_v_")
        if a not in amps:
            amps.append(a)
        if d not in dirs:
            dirs.append(d)
    dir_lbl = ["(" + ", ".join(d) + ")" for d in dirs]
    x = np.arange(len(dirs))
    fig, axes = plt.subplots(2, len(amps), figsize=(5.4 * len(amps), 8.8))
    rows = []
    for c, ap in enumerate(amps):
        r40 = [s1d[f"{ap}_v_{d}"]["prec512"]["tau40"]["R"] for d in dirs]
        r200 = [s1d[f"{ap}_v_{d}"]["prec512"]["tau200"]["R"] for d in dirs]
        axes[0, c].bar(x - 0.2, r40, width=0.4, color=PALETTE[0], edgecolor="black", lw=0.5, label="τ = 40")
        axes[0, c].bar(x + 0.2, r200, width=0.4, color=PALETTE[1], edgecolor="black", lw=0.5, label="τ = 200")
        axes[0, c].set_title(f"振幅の組「{ap}」：背景の変形した部分の長さ R")
        axes[0, c].set_ylabel("R")
        for j, key in enumerate(("d_B1", "d_B2", "d_B3")):
            v = [s1d[f"{ap}_v_{d}"]["prec512"]["prof200"][key] for d in dirs]
            axes[1, c].bar(x + (j - 1) * 0.27, v, width=0.27, color=PALETTE[j + 2], edgecolor="black", lw=0.5, label=f"{key}（軸 {j + 1}）")
            rows += [(ap, d, key, 200, float(val)) for d, val in zip(dirs, v)]
        axes[1, c].axhline(0.0, color="black", lw=0.9)
        axes[1, c].set_title(f"振幅の組「{ap}」：軸ごとの値（τ = 200）")
        axes[1, c].set_ylabel("d_Bk")
        rows += [(ap, d, "R", 40, float(val)) for d, val in zip(dirs, r40)]
        rows += [(ap, d, "R", 200, float(val)) for d, val in zip(dirs, r200)]
        for r in (0, 1):
            axes[r, c].set_xticks(x)
            axes[r, c].set_xticklabels(dir_lbl)
            axes[r, c].set_xlabel("状態を置いた向き")
    axes[0, 0].legend(loc="best")
    axes[1, 0].legend(loc="best")
    fig.suptitle("図 8-1：置く向き 5 通り × 振幅 3 通りでの背景の値（系列 1D、512 ビット）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return finish(fig, "fig8_1_three_axis", ["amp_set", "direction", "quantity", "tau", "value"], rows)


# ---- 9 節：壊れた条件 ---------------------------------------------------------------------
def fig9_1_large_amplitude(data: dict) -> str:
    """系列 1C で振幅が最も大きい条件（strong_phase_ref）を、基準条件と並べる（512 ビット、偶数歩）。
    左から：追加した側のエネルギーの割合（pr_tot）／スライス 1 の長さ amp_1／スライス 1 の位相 arg s_1／実効ノルム。
    """
    s1c = data["series_1C"]
    tags = [BASE, "strong_phase_ref"]
    fig, axes = plt.subplots(1, 4, figsize=(19.0, 4.9))
    rows = []
    for i, tag in enumerate(tags):
        aux = s1c[tag]["traj_1step_aux"]
        c = center_phase(aux)
        n = c["amp"].shape[0]
        t = np.arange(n)
        eff = np.array(s1c[tag]["traj_1step_compact"]["eff_tri_norm"], dtype=float)
        pr = np.array(aux["pr_tot"], dtype=float)
        col = PALETTE[i]
        lbl = cond_label(s1c[tag])
        ev = slice(0, n, 2)
        axes[0].plot(t[ev], pr[ev], lw=1.6, color=col, label=lbl)
        axes[1].plot(t[ev], c["amp"][ev, 1], lw=1.6, color=col, label=lbl)
        axes[2].plot(t[ev], c["phase"][ev, 1], lw=1.6, color=col, label=lbl)
        axes[3].plot(t[2::2], eff[2::2], lw=1.6, color=col, label=lbl)
        rows += [(tag, int(a), float(pr[a]), float(c["amp"][a, 1]), float(c["phase"][a, 1]), float(eff[a])) for a in t]
    for ax, ttl, yl in ((axes[0], "追加した側のエネルギーの割合", "pr_tot"), (axes[1], "スライス 1 の長さ", "amp_1"),
                        (axes[2], "スライス 1 の位相", "arg s_1（度）"), (axes[3], "実効ノルム", "eff_tri_norm")):
        ax.set_title(ttl + "：偶数歩")
        ax.set_ylabel(yl)
        ax.set_xlabel("τ（偶数歩）")
        ax.legend(loc="best")
    fig.suptitle("図 9-1：振幅が最も大きい条件と基準条件（系列 1C、512 ビット。条件は (ε_re, ε_im, φ0)）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return finish(fig, "fig9_1_large_amplitude", ["condition", "tau", "pr_tot", "amp_1", "phase1_deg", "eff_tri_norm"], rows)


# ---- 追加の読出しを使う図 --------------------------------------------------------------------
def _ac_maps(X: np.ndarray, fields: list):
    """(A, B, C) ごとの読出しから、(A, C) の格子に、追加した側と背景の長さ（B について二乗和の平方根）と、長さを持つ B を作る。"""
    f = {name: X[..., i] for i, name in enumerate(fields)}
    pr = np.sqrt(np.sum(f["pr_e"], axis=1))
    bg = np.sqrt(np.sum(f["bg_e"], axis=1))
    b_pr = np.argmax(f["pr_e"], axis=1)
    b_bg = np.argmax(f["bg_e"], axis=1)
    return pr, bg, b_pr, b_bg


def fig2_1_initial_layout(data: dict) -> str:
    """τ = 0 の状態で、追加した状態（上段）と背景（下段）が外側の位置のどこにあるか。
    マスは (A, C)、色は長さ（その (A, C) の B について二乗和の平方根）、マスの文字は長さを持つ B。
    列は系列 1A の 4 段階（ε = 0.16）と系列 1C の基準条件。入力は readout の init_layout。
    """
    meta = load_json("init_layout.json")
    Z = np.load(os.path.join(READOUT_DIR, "init_layout.npz"))
    cases = meta["cases"]
    fig, axes = plt.subplots(2, len(cases), figsize=(3.7 * len(cases), 8.4))
    rows = []
    vmax_pr = max(float(np.max(_ac_maps(Z[c["key"]], meta["fields"])[0])) for c in cases)
    vmax_bg = max(float(np.max(_ac_maps(Z[c["key"]], meta["fields"])[1])) for c in cases)
    for k, c in enumerate(cases):
        pr, bg, b_pr, b_bg = _ac_maps(Z[c["key"]], meta["fields"])
        for r, (val, bb, vmax, cmap, name) in enumerate(((pr, b_pr, vmax_pr, "viridis", "追加した状態"), (bg, b_bg, vmax_bg, "Greys", "背景"))):
            ax = axes[r, k]
            im = ax.imshow(np.ma.masked_where(val == 0, val), origin="lower", cmap=cmap, vmin=0.0, vmax=vmax)
            for A in range(8):
                for C in range(8):
                    if val[A, C] > 0:
                        ax.text(C, A, f"B={bb[A, C]}", ha="center", va="center", fontsize=6.3,
                                color="white" if val[A, C] < 0.6 * vmax or cmap == "Greys" and val[A, C] > 0.5 * vmax else "black")
                        rows.append((c["label"], name, A, int(bb[A, C]), C, float(val[A, C])))
            ax.set_title(f"{c['label']}\n{name}（{int(np.sum(val > 0))} か所）", fontsize=9.5)
            ax.set_xticks(range(8))
            ax.set_yticks(range(8))
            ax.set_xlabel("外側の位置 C")
            ax.grid(False)
            if k == 0:
                ax.set_ylabel("外側の位置 A")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    fig.suptitle("図 2-1：τ = 0 で、追加した状態と背景が外側の位置 (A, B, C) のどこにあるか（512 ビット）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=3.0)
    return finish(fig, "fig2_1_initial_layout", ["case", "part", "A", "B", "C", "length"], rows)


def fig2_2_bg_generation(data: dict) -> str:
    """背景を作った走行（O8×O8 ＋ 種 1/10000、毎歩保存で走らせ直したもの）で、内側の 3 つの対のエネルギー。
    上段：対どうしの差 |f_p − f_q| の桁（log10）。下段：各対の割合 f_k。左が 256 ビット、右が 512 ビット。
    差が厳密に 0 の歩は描かない。割合 f_k は対のエネルギーを全体で割ったもの（読出しプログラムの説明を参照）。
    上段の縦軸は −170〜5 で切る。1 つの対だけが残ったあと、消えた 2 つの対どうしの差は −10^40 などの桁まで下がり、枠の外に出る
    （値は .tsv に全部残す）。灰色の破線はその走行の精度の桁 log10(2^−ビット数)。
    """
    d = load_json("bg_generation.json")
    pairs = d["pairs"]
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.0), sharex=True)
    rows = []
    for c, bits in enumerate(("256", "512")):
        run = d["runs"][bits]
        taus = np.array([r["tau"] for r in run["rows"]])
        for i, key in enumerate(("12", "13", "23")):
            y = np.array([np.nan if r["diff"][key]["log10_abs"] is None else r["diff"][key]["log10_abs"] for r in run["rows"]])
            p, q = pairs[key[0]], pairs[key[1]]
            axes[0, c].plot(taus, y, lw=1.5, color=PALETTE[i], label=f"対 {{{p[0]},{p[1]}}} と対 {{{q[0]},{q[1]}}} の差")
        for k in ("1", "2", "3"):
            y = np.array([float(r["f"][k]) for r in run["rows"]])
            axes[1, c].plot(taus, y, lw=1.6, color=PALETTE[int(k) - 1], label=f"対 {{{pairs[k][0]},{pairs[k][1]}}}")
        for r in run["rows"]:
            rows.append((bits, r["tau"]) + tuple(r["f"][k] for k in ("1", "2", "3")) +
                        tuple("" if r["diff"][k]["log10_abs"] is None else float(r["diff"][k]["log10_abs"]) for k in ("12", "13", "23")))
        ok = run["check_against_original"]
        n_ok = sum(ok["states"].values())
        axes[0, c].set_title(f"{bits} ビット：対どうしの差の桁\n（元の走行との照合：trajectory {'一致' if ok['trajectory_identical'] else '不一致'}、"
                             f"保存済みの状態 {n_ok}/{len(ok['states'])} 一致）", fontsize=10)
        axes[0, c].axhline(-int(bits) * np.log10(2.0), color="0.45", lw=1.0, linestyle="--", label=f"log10(2^−{bits})")
        axes[0, c].set_ylim(-170, 5)
        axes[0, c].set_ylabel("log10 |f_p − f_q|")
        axes[1, c].set_title(f"{bits} ビット：各対の割合 f_k", fontsize=10)
        axes[1, c].set_ylabel("f_k")
        axes[1, c].set_xlabel("τ（毎歩）")
        axes[0, c].legend(loc="lower left", fontsize=8.5)
        axes[1, c].legend(loc="center right", fontsize=8.5)
    fig.suptitle("図 2-2：背景を作った走行での、内側の 3 つの対のエネルギー（N = 64、O8×O8 ＋ 種 (0,1,0) = 1/10000）",
                 fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return finish(fig, "fig2_2_bg_generation", ["bits", "tau", "f_23", "f_45", "f_67", "log10_d_12", "log10_d_13", "log10_d_23"], rows)


def fig4_5_blocks_all_conditions(data: dict) -> str:
    """系列 1C の 13 条件で、位置ごとの読出しをまとめる（512 ビット）。
    左：τ = 400 で長さのある位置の数と、τ = 0 で長さのあった位置の数。
    中：追加した状態のエネルギーのうち、τ = 0 では空だった位置にある分（偶数歩は実線、奇数歩は破線）。
    右：位置ごとの位相（同じ位置の背景に対する）の、τ = T_START 以降の最大値 − 最小値。全位置のうち最大のもの。対数軸。
    """
    s1c = data["series_1C"]
    tags = list(s1c.keys())
    fig, axes = plt.subplots(1, 3, figsize=(18.0, 5.8))
    rows = []
    for i, tag in enumerate(tags):
        bl = load_blocks(data, tag)
        amp, ph = bl["amp"], bl["phase"]
        n = amp.shape[0]
        e = amp ** 2
        tot = e.reshape(n, -1).sum(axis=1)
        new = np.array([e[t][(amp[0] == 0)].sum() for t in range(n)])
        col = PALETTE[i % len(PALETTE)]
        ls = "-" if i < len(PALETTE) else "-."
        n0 = int(np.sum(amp[0] > 0))
        n400 = int(np.sum(amp[n - 1] > 0))
        axes[0].bar(i - 0.2, n0, width=0.4, color=PALETTE[0], label="τ = 0" if i == 0 else None)
        axes[0].bar(i + 0.2, n400, width=0.4, color=PALETTE[1], label=f"τ = {n - 1}" if i == 0 else None)
        t = np.arange(n)
        frac_new = np.where(tot > 0, new / np.where(tot > 0, tot, 1.0), np.nan)
        axes[1].plot(t[T_START::2], frac_new[T_START::2], lw=1.5, color=col, linestyle=ls, label=cond_label(s1c[tag]))
        axes[1].plot(t[T_START + 1::2], frac_new[T_START + 1::2], lw=1.0, color=col, linestyle="--")
        occ = amp[T_START] > 0
        if np.any(occ):
            pr = ph[T_START:][:, occ]
            spread = float(np.nanmax(np.nanmax(pr, axis=0) - np.nanmin(pr, axis=0)))
        else:
            spread = float("nan")
        axes[2].bar(i, max(spread, 1e-16) if spread == spread else 0.0, color=col)
        rows.append((tag, n0, n400, spread) + tuple(float(frac_new[k]) for k in (T_START, T_START + 1, n - 2, n - 1)))
    for ax in (axes[0], axes[2]):
        ax.set_xticks(range(len(tags)))
        ax.set_xticklabels([cond_label(s1c[t]) for t in tags], rotation=60, ha="right", fontsize=8)
    axes[0].set_ylabel("長さのある位置の数")
    axes[0].set_title("長さのある位置の数")
    axes[0].legend(loc="upper left")
    axes[1].set_xlabel("τ（実線：偶数歩、破線：奇数歩）")
    axes[1].set_ylabel("τ = 0 では空だった位置にあるエネルギーの割合")
    axes[1].set_title("τ = 0 では空だった位置にある分")
    axes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, fontsize=7.5)
    axes[2].set_yscale("log")
    axes[2].set_ylabel("位置ごとの位相の 最大 − 最小（度）")
    axes[2].set_title(f"位置ごとの位相の動いた幅（τ = {T_START} 以降、全位置で最大のもの）")
    fig.suptitle("図 4-5：位置ごとの読出しの、13 条件のまとめ（系列 1C、512 ビット）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return finish(fig, "fig4_5_blocks_all_conditions",
                  ["condition", "n_pos_tau0", "n_pos_last", "max_phase_spread_deg", "new_frac_t10", "new_frac_t11", "new_frac_t399", "new_frac_t400"], rows,
                  "new_frac は割り算（τ = 0 で空だった位置のエネルギー ÷ 追加した状態の全エネルギー）")


def fig5_1_orbit_spread(data: dict) -> str:
    """背景に対して読んだ量の軌道が、何本の独立な方向に広がるか（系列 1C の 13 条件、偶数歩、τ = T_START 以降）。
    特異値の二乗を合計で割った割合を、大きい順に並べる（対数軸。厳密に 0 の方向は描かない）。
    左：スライス 4 枚の s_m（実数 8 次元）。右：長さのある全位置の s（実数 64 次元）。上段は平均を引かない、下段は平均を引いたもの。
    """
    d = load_json("orbit_spread.json")
    s1c = data["series_1C"]
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 9.6))
    rows = []
    for i, (tag, e) in enumerate(d["conditions"].items()):
        col = PALETTE[i % len(PALETTE)]
        ls = "-" if i < len(PALETTE) else "--"
        for r, kind in enumerate(("uncentered", "centered")):
            for c, src in enumerate(("slices", "blocks")):
                key = f"{src}_{kind}"
                if key not in e["even"]:
                    continue
                v = np.array(e["even"][key])
                v = v[:10]
                axes[r, c].plot(np.arange(1, len(v) + 1), np.where(v > 0, v, np.nan), marker="o", ms=3.5, lw=1.3, color=col, linestyle=ls,
                                label=cond_label(s1c[tag]) if (r == 0 and c == 0) else None)
                rows += [(tag, "even", key, k + 1, float(x)) for k, x in enumerate(e["even"][key])]
    titles = {("uncentered", "slices"): "スライス 4 枚（8 次元）：平均を引かない", ("uncentered", "blocks"): "全位置（64 次元）：平均を引かない",
              ("centered", "slices"): "スライス 4 枚（8 次元）：平均を引いた", ("centered", "blocks"): "全位置（64 次元）：平均を引いた"}
    for r, kind in enumerate(("uncentered", "centered")):
        for c, src in enumerate(("slices", "blocks")):
            ax = axes[r, c]
            ax.set_yscale("log")
            ax.set_xlabel("方向の番号（大きい順、最初の 10 本）")
            ax.set_ylabel("その方向の割合")
            ax.set_title(titles[(kind, src)])
    legend_below(fig, axes[0, 0], ncol=5, y=0.0)
    fig.suptitle(f"図 5-1：軌道の広がる方向の数（系列 1C、偶数歩、τ = {d['t_start']}〜400、512 ビット）", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    return finish(fig, "fig5_1_orbit_spread", ["condition", "parity", "kind", "index", "fraction"], rows,
                  "fraction は特異値の二乗を合計で割った割合（readout の orbit_spread）")


def fig6_5_imag_direction(data: dict) -> str:
    """12/6 の走行（runs/h4_asym_imag_v1、ε_re = 0.16、ε_im = 0.08、512 ビット）で、虚部を入れる向きを変えた 4 例。
    上段：τ = 0 の追加した状態の長さ。中段：τ = 200 の長さ。下段：τ = 200 の、同じ位置の背景に対する位相（度）。
    マスは (A, C)、文字は長さを持つ B。保存されている歩は 0, 1, 2, 5, 10, 20, 40, 60, 100, 200 だけ（12/6 の走行のまま）。
    """
    d = load_json("imag_direction.json")
    Z = np.load(os.path.join(READOUT_DIR, "imag_direction_blocks.npz"))
    with open(os.path.join(READOUT_DIR, "manifest_imag_direction.json"), "r", encoding="utf-8") as fh:
        fields = json.load(fh)["block_fields"]
    cases = list(d["cases"].keys())
    fig, axes = plt.subplots(3, len(cases), figsize=(3.9 * len(cases), 11.2))
    rows = []
    amps = {}
    for c in cases:
        for t in (0, 200):
            bq = RO.block_quantities(Z[f"{c}_p512_tau{t:06d}"], fields)
            amps[(c, t)] = bq
    vmax = max(float(np.max(np.sqrt(np.sum(amps[k]["amp"] ** 2, axis=1)))) for k in amps)
    for k, c in enumerate(cases):
        for r, t in enumerate((0, 200)):
            bq = amps[(c, t)]
            a_ac = np.sqrt(np.sum(bq["amp"] ** 2, axis=1))
            b_ac = np.argmax(bq["amp"], axis=1)
            ax = axes[r, k]
            ax.imshow(np.ma.masked_where(a_ac == 0, a_ac), origin="lower", cmap="viridis", vmin=0.0, vmax=vmax)
            for A in range(8):
                for C in range(8):
                    if a_ac[A, C] > 0:
                        ax.text(C, A, f"B={b_ac[A, C]}", ha="center", va="center", fontsize=6, color="white")
            ax.set_title(f"{d['cases'][c]['desc']}\nτ = {t}：長さ（{int(np.sum(bq['amp'] > 0))} か所）", fontsize=9)
            if t == 200:
                ph = np.where(bq["amp"] > 0, np.degrees(np.angle(bq["s"])), np.nan)
                p_ac = np.take_along_axis(ph, b_ac[:, None, :], axis=1)[:, 0, :]
                ax2 = axes[2, k]
                ax2.imshow(np.ma.masked_where(a_ac == 0, p_ac), origin="lower", cmap="coolwarm", vmin=-90, vmax=90)
                for A in range(8):
                    for C in range(8):
                        if a_ac[A, C] > 0:
                            ax2.text(C, A, f"{p_ac[A, C]:.1f}", ha="center", va="center", fontsize=6)
                            rows.append((c, t, A, int(b_ac[A, C]), C, float(a_ac[A, C]), float(p_ac[A, C])))
                ax2.set_title("τ = 200：背景に対する位相（度）", fontsize=9)
        for r in range(3):
            axes[r, k].set_xticks(range(8))
            axes[r, k].set_yticks(range(8))
            axes[r, k].grid(False)
            axes[r, k].set_xlabel("外側の位置 C", fontsize=8.5)
            if k == 0:
                axes[r, k].set_ylabel("外側の位置 A")
    cmp = d["B_vs_paper1_base"]["state_difference"]
    d0 = cmp["0"]
    fig.suptitle("図 6-5：虚部を入れる向きを変えた 4 例（12/6 の走行 h4_asym_imag_v1、512 ビット）\n"
                 f"（2 列目は第 1 論文の基準条件と同じ置き方だが、τ = 0 で背景の {d0['n_entries_differ']} 成分が最大 2^{d0['log2_max_abs_diff']:.1f} 違い、"
                 f"τ = 40 以降は別の状態になる。比較は readout の imag_direction）",
                 fontsize=11.5, fontweight="bold")
    for t, v in cmp.items():
        rows.append(("B_vs_paper1_base", int(t), "", "", "", v["log2_max_abs_diff"], v["log2_max_abs_value"]))
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return finish(fig, "fig6_5_imag_direction", ["case", "tau", "A", "B", "C", "length", "phase_deg"], rows)


def fig9_2_large_n(data: dict) -> str:
    """大きさ N を変えた保存済みの走行（背景を作る走行と同じ初期値の作り方、256 / 512 ビット）。
    左：優勢な成分の数（最大の指数から 20 ビット以内）。右：成分の数。どちらも保存された歩ごと、縦軸は対数。
    下：1 歩あたりの時間（走行時間 ÷ 歩数）。N = 512 は 2 歩だけ。
    """
    d = load_json("large_n.json")
    fig = plt.figure(figsize=(15.0, 10.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.75], hspace=0.62)
    ax0, ax1, ax2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    rows = []
    labels, secs = [], []
    for i, r in enumerate(d["runs"]):
        lbl = f"N = {r['N']}、{r['bits']} ビット（{r['dir'].split('/')[-2]}/{r['dir'].split('/')[-1]}）"
        t = [p["tau"] for p in r["states"]]
        ax0.plot(t, [p["dom_nz"] for p in r["states"]], "o-", color=PALETTE[i], ms=5, lw=1.4, label=lbl)
        ax1.plot(t, [p["nz"] for p in r["states"]], "o-", color=PALETTE[i], ms=5, lw=1.4, label=lbl)
        rows += [(r["N"], r["bits"], r["dir"], p["tau"], p["nz"], p["dom_nz"], r["sec_per_step"]) for p in r["states"]]
        labels.append(f"N={r['N']}\n{r['bits']} ビット\n{r['final_tau']} 歩")
        secs.append(r["sec_per_step"])
    for ax, yl, tt in ((ax0, "優勢な成分の数（dom_nz）", "優勢な成分の数"), (ax1, "成分の数（nz）", "成分の数")):
        ax.set_yscale("log")
        ax.set_xlabel("τ（保存された歩）")
        ax.set_ylabel(yl)
        ax.set_title(tt)
    h, l = ax0.get_legend_handles_labels()
    fig.legend(h, l, loc="center", bbox_to_anchor=(0.5, 0.455), ncol=2, fontsize=8.5)
    ax2.bar(range(len(secs)), secs, color=[PALETTE[i] for i in range(len(secs))])
    ax2.set_yscale("log")
    ax2.set_xticks(range(len(secs)))
    ax2.set_xticklabels(labels, fontsize=8.5)
    ax2.set_ylabel("1 歩あたりの秒数")
    ax2.set_title("1 歩あたりの時間（各走行の run_meta.json の走行時間 ÷ 歩数）")
    fig.suptitle("図 9-2：大きさ N を変えた保存済みの走行（12/4〜12/6 の走行。N = 64 の 2 本は成分の数が重なる）", fontsize=12.5, fontweight="bold")
    fig.subplots_adjust(left=0.07, right=0.98, top=0.93, bottom=0.08)
    return finish(fig, "fig9_2_large_n", ["N", "bits", "dir", "tau", "nz", "dom_nz", "sec_per_step"], rows)


FIGURES = [
    fig2_1_initial_layout,
    fig2_2_bg_generation,
    fig2_3_precision_range,
    fig3_1_stages_survival,
    fig3_2_real_amplitude_sweep,
    fig3_3_sweep_checks,
    fig4_1_readout_method,
    fig4_2_readout_check_tau0,
    fig4_3_block_maps,
    fig4_4_block_timeseries,
    fig4_5_blocks_all_conditions,
    fig5_1_orbit_spread,
    fig5_2_orbits,
    fig6_1_phase_vs_amplitude,
    fig6_2_phase_vs_ratio,
    fig6_3_phase_vs_phi0,
    fig6_4_pitch,
    fig6_5_imag_direction,
    fig7_1_step_size_and_long_run,
    fig7_2_bg_ratio_and_phase,
    fig8_1_three_axis,
    fig9_1_large_amplitude,
    fig9_2_large_n,
]


def main():
    global RUN_DIR, FIG_DIR, READOUT_DIR
    ap = argparse.ArgumentParser(description="第 1 論文の図を作る")
    ap.add_argument("names", nargs="*", help="作る図の名前の先頭（省くと全部）")
    ap.add_argument("--list", action="store_true", help="図の一覧を出して終わる")
    ap.add_argument("--run-dir", default=DEFAULT_RUN_DIR, help="測定スクリプトの出力フォルダ")
    ap.add_argument("--readout-dir", default=READOUT_DIR, help="追加の読出し（readout_paper1_supplement）の出力フォルダ")
    args = ap.parse_args()
    if args.list:
        for f in FIGURES:
            print(f.__name__, "—", (f.__doc__ or "").strip().splitlines()[0])
        return
    RUN_DIR = os.path.abspath(args.run_dir)
    FIG_DIR = os.path.join(RUN_DIR, "figures")
    READOUT_DIR = os.path.abspath(args.readout_dir)
    with open(os.path.join(RUN_DIR, "summary.json"), "r", encoding="utf-8") as fh:
        data = json.load(fh)
    todo = [f for f in FIGURES if not args.names or any(f.__name__.startswith(n) for n in args.names)]
    for f in todo:
        print("Saved:", f(data))


if __name__ == "__main__":
    main()
