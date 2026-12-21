#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：ギチギチ 8×8×8（振幅 1/2、同じ種）の基準走行からのずれを、フーリエ変換で読んだ場合と、段ごとの和と差（フーリエ変換なし）で読んだ場合の比較。2026-12-20

入力（保存済みの読出しの表。このプログラムは計算をしない）:
  results/readout_…_read_by_sum_and_difference_at_each_of_the_3_levels_…_20261220_equal_eps.tsv
  列: tau, Q_d_s（段ごとの読み、d = i, j, k、s = 0〜7）, P_d_k（フーリエの読み、k = 0〜7）, まとめの和の相対差の最大
左: τ = 2000 のフーリエの読み P_d(k)。横軸は波数 k を、まとめ（差を取る一番上の段）ごとに並べ替えたもの：0 | 4 | 2, 6 | 1, 3, 5, 7。
中: 同じ歩の段ごとの読み Q_d(s)。横軸は差を取る段の組：none | 0 | 1, 0+1 | 2, 0+2, 1+2, 0+1+2（s = 0, 1, 2, …, 7 の順。s = s_0 + 2 s_1 + 4 s_2）。
右: 添字 i の成分を、偶数の保存歩で切り替わりの手前（τ = 3840）まで。実線 = 段ごとの読み、破線 = フーリエの読みの k = 1, 2, 3（k = 7, 6, 5 と同じ値）。
出力: results/<このファイル名>.png / .svg、_portrait_for_phone.png / .svg、.txt
使い方: python3 このファイル
"""
import glob, pathlib
import numpy as np
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

HERE = pathlib.Path(__file__).resolve().parent
SRC = glob.glob(str(HERE / "results" / "readout_n8_packed_8x8x8_amplitude_1over2_runs_deviation_from_the_reference_read_by_sum_and_difference_at_each_of_the_3_levels*_20261220_equal_eps.tsv"))[0]
D = np.loadtxt(SRC, skiprows=1)
TAU0, LAST = 2000, 3840
ROW = D[D[:, 0] == TAU0][0]
Q = {d: ROW[1 + 8 * a: 9 + 8 * a] for a, d in enumerate("ijk")}
P = {d: ROW[25 + 8 * a: 33 + 8 * a] for a, d in enumerate("ijk")}
KORDER = [0, 4, 2, 6, 1, 3, 5, 7]
SLAB = ["none", "0", "1", "0+1", "2", "0+2", "1+2", "0+1+2"]
COL = {"i": C.BLUE, "j": C.RED, "k": C.GREEN}
E = D[(D[:, 0] % 2 == 0) & (D[:, 0] <= LAST)]


def stems(ax, V, order, labels, fs, title, xlabel, ylabel):
    for d, off in (("i", -0.2), ("j", 0.0), ("k", 0.2)):
        for x, q in enumerate(order):
            ax.plot([x + off, x + off], [1e-3, V[d][q]], color=COL[d], lw=2.0, zorder=2)
            ax.plot([x + off], [V[d][q]], "o", ms=8, color=COL[d], mec="white", mew=1.5, zorder=3)
    for x in (0.5, 1.5, 3.5):
        ax.axvline(x, color=C.EDGE, lw=0.8, ls=(0, (4, 3)), zorder=0)
    ax.set_yscale("log"); ax.set_ylim(3e-3, 3); ax.set_xlim(-0.6, 7.6); ax.set_xticks(range(8)); ax.set_xticklabels(labels)
    ax.set_xlabel(xlabel, fontsize=fs - 2, color=C.INK2)
    if ylabel: ax.set_ylabel("sum of squares over the other two indices", fontsize=fs - 2, color=C.INK2)
    ax.set_title(title, fontsize=fs, color=C.INK, loc="left")
    for d, x in (("i", 0.52), ("j", 0.68), ("k", 0.84)):
        ax.plot([x], [0.95], "o", ms=8, color=COL[d], mec="white", mew=1.5, transform=ax.transAxes, clip_on=False)
        ax.text(x + 0.02, 0.95, "index " + d, transform=ax.transAxes, fontsize=fs - 1.5, color=C.INK, va="center")
    C.clean(ax, fs)


def trace(ax, fs):
    t = E[:, 0]
    for s, col, lab in ((0, C.BLUE, "none"), (1, C.RED, "level 0 only"), (2, C.GREEN, "upper levels, sum at level 0  (s = 2, 4, 6: one line)"), (3, C.ORANGE, "upper levels, difference at level 0  (s = 3, 5, 7: one value)")):
        ax.plot(t, E[:, 1 + s], color=col, lw=2.4, zorder=3)
        y = {0: E[100, 1] * 0.52, 1: E[100, 2] * 1.25, 2: E[100, 3] * 0.5, 3: E[100, 4] * 1.2}[s]
        ax.text(60, y, lab, fontsize=fs - 2, color=C.INK, va="bottom")
    for s in (4, 5, 6, 7):
        ax.plot(t, E[:, 1 + s], color=C.GREEN if s % 2 == 0 else C.ORANGE, lw=2.4, zorder=3)
    for k in (1, 2, 3):
        ax.plot(t, E[:, 25 + k], color=C.GREY, lw=1.4, ls=(0, (5, 3)), zorder=2)
    ax.text(60, 2.2e-3, "dashed: Fourier wavenumbers 1, 2, 3 (= 7, 6, 5):\nthree values spread between the two nested values", fontsize=fs - 2.5, color=C.INK2, ha="left", va="center")
    ax.set_yscale("log"); ax.set_ylim(1e-3, 1e3); ax.set_xlim(0, LAST)
    ax.set_xlabel("step τ (even saved steps, up to the switch)", fontsize=fs - 2, color=C.INK2)
    ax.set_title("index i over the run: only the two components without\na difference between blocks grow; the others stay", fontsize=fs, color=C.INK, loc="left")
    C.clean(ax, fs)


def draw(portrait):
    fs = 11.5
    fig, axes = plt.subplots(*((3, 1) if portrait else (1, 3)), figsize=(7.8, 17.5) if portrait else (19.5, 6.8))
    stems(axes[0], P, KORDER, [str(k) for k in KORDER], fs, f"Fourier reading at τ = {TAU0}:\nthe whole array as one period, complex waves",
          "wavenumber along one index, ordered by group:  0 | 4 | 2, 6 | 1, 3, 5, 7", True)
    stems(axes[1], Q, range(8), SLAB, fs, f"nested reading at τ = {TAU0} (no Fourier transform):\nsum or difference at each of the 3 levels, real, signs ±1 only",
          "levels where the difference is taken (0 = neighbouring cells,\n1 = neighbouring 2×2×2, 2 = the two 4×4×4)", portrait)
    trace(axes[2], fs)
    fig.suptitle("Packed 8×8×8, equal seed: deviation from the reference run read in two ways.\nSums over each group (between dashed lines) are equal; only the split inside a group differs" if not portrait else
                 "Packed 8×8×8, equal seed: deviation from the\nreference run read in two ways. Sums over each group\n(between dashed lines) are equal;\nonly the split inside a group differs",
                 fontsize=fs + 1.5, color=C.INK, x=0.06 if portrait else 0.03, ha="left", y=0.995 if portrait else 0.985)
    fig.subplots_adjust(left=0.14 if portrait else 0.055, right=0.95 if portrait else 0.985, top=0.895 if portrait else 0.76, bottom=0.06 if portrait else 0.16, hspace=0.6, wspace=0.22)
    return fig


txt = [f"tau = {TAU0}, equal seed. nested reading Q_d(s), s = 0..7, levels where the difference is taken: " + ", ".join(SLAB)]
txt += [f"   index {d}: " + "  ".join(f"{v:.6g}" for v in Q[d]) for d in "ijk"]
txt += ["Fourier reading P_d(k), k = 0..7"] + [f"   index {d}: " + "  ".join(f"{v:.6g}" for v in P[d]) for d in "ijk"]
txt += ["group sums (nested | Fourier): " + "; ".join(f"index {d} level1_top {Q[d][2:4].sum():.6g} | {P[d][[2, 6]].sum():.6g}, level2_top {Q[d][4:].sum():.6g} | {P[d][[1, 3, 5, 7]].sum():.6g}" for d in "ijk")]
txt += [f"largest relative difference of a group sum over all {len(D)} saved steps: {D[:, 49].max():.3g}"]
up = E[:, 3:9]
txt += [f"index i, even saved steps tau = 0..{LAST} after tau = 0: components with a difference between blocks, sum at level 0: min {E[1:, [3, 5, 7]].min():.6g}, max {E[1:, [3, 5, 7]].max():.6g};  difference at level 0: min {E[1:, [4, 6, 8]].min():.6g}, max {E[1:, [4, 6, 8]].max():.6g}",
        f"   largest spread among s = 2, 4, 6 (difference at levels 1, 2, 1+2): {np.ptp(E[1:, [3, 5, 7]], axis=1).max():.3g};  among s = 3, 5, 7 (difference at levels 0+1, 0+2, 0+1+2): {np.ptp(E[1:, [4, 6, 8]], axis=1).max():.3g}",
        f"   components without a difference between blocks at tau = 2, {LAST}: none {E[1, 1]:.6g}, {E[-1, 1]:.6g};  level 0 only {E[1, 2]:.6g}, {E[-1, 2]:.6g}"]
C.save_both(__file__, draw, txt, [SRC])
