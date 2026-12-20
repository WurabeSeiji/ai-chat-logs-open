#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：ギチギチ 8×8×8（振幅 1/2）の種あり走行で、ずれの 2 乗和を上の段（8 組の和どうしの違い）と下の段（組の中の 64 マスの違い）に分けて、歩ごとに描く。2026-12-20

入力: 読出し「…two_levels_upper_2x2x2_of_the_8_sums…」の _equal_eps.tsv と _different_eps.tsv（列 sq_within_lower、sq_between_upper）。定義はその読出しのとおり。
描くもの: 偶数歩、切り替わりの手前まで（下の段の 2 乗和が 1 未満の最後の保存歩まで）。縦軸は対数。割り算・正規化はこの作図では入れていない。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import pathlib
import numpy as np
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

HERE = pathlib.Path(__file__).resolve().parent
SRC = "readout_n8_packed_8x8x8_amplitude_1over2_runs_two_levels_upper_2x2x2_of_the_8_sums_over_64_cells_of_equal_parity_and_lower_level_inside_each_64_pair_phases_and_deviation_at_every_saved_step_20261220"
RUNS = (("equal_eps", "equal seed (three neighbours of cell 000 times 17/16)"), ("different_eps", "different seed (times 17/16, 33/32, 65/64 along i, j, k)"))
data = {}; txt = []; srcs = []
for run, _ in RUNS:
    p = HERE / "results" / f"{SRC}_{run}.tsv"; srcs.append(p)
    d = np.loadtxt(p, skiprows=1); tau = d[:, 0].astype(int); lo, up = d[:, 21], d[:, 22]
    last = tau[lo < 1.0].max(); ev = (tau % 2 == 0) & (tau <= last)
    data[run] = (tau[ev], lo[ev], up[ev], last)
    cross = tau[ev][np.argmax(up[ev] > lo[ev])]
    txt += [f"{run}: even steps drawn up to tau = {tau[ev].max()} (last saved step before the switch: {last})",
            f"   lower level at tau = 2: {lo[ev][1]:.6e}, at tau = {tau[ev].max()}: {lo[ev][-1]:.6e};  min {lo[ev][1:].min():.6e}, max {lo[ev][1:].max():.6e} (tau >= 2)",
            f"   upper level at tau = 2: {up[ev][1]:.6e}, at tau = {tau[ev].max()}: {up[ev][-1]:.6e}",
            f"   first even saved step where the upper level exceeds the lower level: tau = {cross}", ""]


def draw(portrait):
    fs = 13 if portrait else 12
    fig, axs = plt.subplots(2, 1, figsize=(7.5, 12) if portrait else (13, 9))
    for ax, (run, title) in zip(axs, RUNS):
        t, lo, up, last = data[run]
        ax.semilogy(t, lo, color=C.BLUE, lw=2.2); ax.semilogy(t, up, color=C.RED, lw=2.2)
        ax.text(t[len(t) // 3], lo[len(t) // 3] * 1.5, "lower level: differences inside each group of 64 cells", color=C.INK, fontsize=fs - 1, va="bottom")
        ax.text(t[len(t) // 3], up[len(t) // 3] / 1.6, "upper level: differences between the 8 groups", color=C.INK, fontsize=fs - 1, va="top")
        ax.plot([t[len(t) // 3] - 0.02 * t[-1]], [lo[len(t) // 3] * 1.9], "s", color=C.BLUE, ms=7); ax.plot([t[len(t) // 3] - 0.02 * t[-1]], [up[len(t) // 3] / 2.0], "s", color=C.RED, ms=7)
        ax.set_xlim(0, last); ax.set_ylim(2e-5, 3)
        ax.set_title(f"{title} — up to the switch (tau = {last})", fontsize=fs, color=C.INK, loc="left")
        ax.set_ylabel("sum of squared deviations", fontsize=fs - 1, color=C.INK2); C.clean(ax, fs); ax.grid(axis="y", color=C.EDGE, lw=0.5, alpha=0.6)
    axs[1].set_xlabel("step τ (label of the saved state; even steps)", fontsize=fs - 1, color=C.INK2)
    fig.suptitle("Packed 8×8×8, amplitude 1/2, seeded runs: where the deviation lives.\nThe lower level is fixed after one step; the slow motion and the divergence are in the upper level" if not portrait else
                 "Packed 8×8×8, seeded runs:\nthe lower level is fixed after one step;\nthe motion and the divergence are in the upper level", fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.92)); return fig


C.save_both(__file__, draw, txt, srcs)
