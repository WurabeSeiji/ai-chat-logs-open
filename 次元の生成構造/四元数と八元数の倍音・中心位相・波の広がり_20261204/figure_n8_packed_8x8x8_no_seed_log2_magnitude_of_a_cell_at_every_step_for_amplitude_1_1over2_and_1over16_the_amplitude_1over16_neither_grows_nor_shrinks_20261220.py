#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：ギチギチ 8×8×8（種なし）で、全マスの大きさを 1・1/2・1/16 にしたときの、マスの大きさの 2 を底とする対数 L を歩ごとに描く。1/16 だけが伸びも縮みもしない。2026-12-20

入力: 読出し「…every_cell_times_1over2_or_1over16_long_runs_to_40000…log2_magnitude_of_the_ruler_cell…」の .tsv（列 amplitude、tau、L_reference）。振幅 1/2 と 1/16 は走行の値。
  振幅 1 の線は、同じ読出しの txt に記録された τ = 0〜4 の値 0, 8, 32, 104, 320 を使う（この作図プログラムの中で、漸化式 L' = 3L + 8 と一致することを確かめる）。
  漸化式 L' = 3L + 8 は、Tri が 3 次で、全部同じ大きさの 8×8×8 では 1 歩で 2⁸ 倍が付くことの言い換え。動かない点は L = −4（大きさ 1/16）。
描くもの: τ = 0〜6。縦軸は対称対数。割り算・正規化は入れていない。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import pathlib
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "results" / "readout_n8_packed_8x8x8_every_cell_times_1over2_or_1over16_long_runs_to_40000_displacement_against_the_runs_with_amplitude_1_and_log2_magnitude_of_the_ruler_cell_20261220.tsv"
L = {}
for l in SRC.read_text().splitlines()[1:]:
    c = l.split("\t")
    if int(c[1]) <= 6: L.setdefault(c[0], {})[int(c[1])] = float(c[2])
L1 = [0.0, 8.0, 32.0, 104.0, 320.0]
assert all(L1[n + 1] == 3 * L1[n] + 8 for n in range(4))
for name in L: assert all(L[name][n + 1] == 3 * L[name][n] + 8 for n in range(6)), name
L1 += [3 * L1[-1] + 8]; L1 += [3 * L1[-1] + 8]
series = [("amplitude 1", L1, C.RED), ("amplitude 1/2", [L["amplitude_1over2"][n] for n in range(7)], C.ORANGE), ("amplitude 1/16", [L["amplitude_1over16"][n] for n in range(7)], C.BLUE)]
txt = ["L = log2 of the magnitude of a cell, tau = 0..6 (amplitude 1: tau 0..4 recorded, tau 5, 6 by L' = 3L + 8):"] + [f"   {n:14s}: {v}" for n, v, _ in series]
txt += ["L' = 3L + 8 holds at every step shown for the two run series (checked in this program); fixed point L = -4"]


def draw(portrait):
    fs = 13 if portrait else 12
    fig, ax = plt.subplots(figsize=(7.5, 9) if portrait else (12, 6.8))
    for name, v, col in series:
        ax.plot(range(7), v, "-o", color=col, lw=2.2, ms=7, mec="white", mew=1.5)
        ax.text(6.12, v[-1] * (1.5 if name == "amplitude 1" else 0.62 if name == "amplitude 1/2" else 1), f"{name}:  L = {v[-1]:.0f}".replace("-", "−"), fontsize=fs - 1, color=C.INK, va="center")
    ax.axhline(0, color=C.EDGE, lw=0.8); ax.set_yscale("symlog", linthresh=10); ax.set_xlim(-0.2, 8.2); ax.set_xticks(range(7)); ax.set_ylim(-9, 9000)
    ax.set_yticks([-4, 0, 10, 100, 1000]); ax.set_yticklabels(["−4", "0", "10", "100", "1000"])
    ax.set_xlabel("step τ", fontsize=fs - 1, color=C.INK2); ax.set_ylabel("L = log₂ of the magnitude of a cell", fontsize=fs - 1, color=C.INK2); C.clean(ax, fs)
    fig.suptitle("Packed 8×8×8 without seed: one step sends L to 3L + 8.\nOnly amplitude 1/16 (L = −4) neither grows nor shrinks" if not portrait else
                 "Packed 8×8×8 without seed:\none step sends L to 3L + 8.\nOnly amplitude 1/16 (L = −4) stays", fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.90)); return fig


C.save_both(__file__, draw, txt, [SRC])
