#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""説明図：定常波の読み。位置はベース波の中心位相、広がりは倍音の次数。ベース波が無いと、局在は読めても位置が何本も立つ。2026-12-20

描く式: f(x) = Σ_k cos(k (x − x0))。上: k = 0〜K（K = 1, 3, 7）、x0 = 0。広がりは K で決まる。中: K = 7 で x0 = 0° と x0 = 112.5°。位置は x0。
下: k が 4 の倍数だけ（0, 4, 8, …, 28。ベース波 k = 1 が無い）。同じ高さの山が 4 本立ち、どの 1 本かが読めない。
これは既知の波の足し合わせを描いた説明図で、本稿の系で測った値は入っていない。割り算は使わない。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import math
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

XS = [i * 0.25 - 180 for i in range(1441)]
f = lambda ks, x0: [sum(math.cos(math.radians(k * (x - x0))) for k in ks) for x in XS]


def half_width(ks):
    ks = list(ks); peak = len(ks); lo = 0.0; hi = 0.01
    while sum(math.cos(math.radians(k * hi)) for k in ks) > peak / 2: lo = hi; hi += 0.01
    for _ in range(60):  # bisection between the last point above half maximum and the first point below
        mid = (lo + hi) / 2
        if sum(math.cos(math.radians(k * mid)) for k in ks) > peak / 2: lo = mid
        else: hi = mid
    return lo + hi


def draw(portrait):
    fs = 12
    fig, axs = plt.subplots(3, 1, figsize=(7.5, 14) if portrait else (13, 11))
    ax = axs[0]
    for K, col in ((1, C.GREY), (3, C.SKY), (7, C.BLUE)):
        ax.plot(XS, f(range(K + 1), 0), color=col, lw=2.2); ax.plot([-172], [{1: 5.2, 3: 6.4, 7: 7.6}[K]], "s", ms=6, color=col)
        ax.text(-166, {1: 5.2, 3: 6.4, 7: 7.6}[K], f"orders 0 to {K}: full width at half maximum {half_width(range(K + 1)):.1f}°", fontsize=fs - 1, color=C.INK, va="center")
    ax.set_title("spread = highest order of the harmonics (same centre, more harmonics, narrower peak)", fontsize=fs, color=C.INK, loc="left")
    ax = axs[1]
    ax.plot(XS, f(range(8), 0), color=C.BLUE, lw=2.2); ax.plot(XS, f(range(8), 112.5), color=C.RED, lw=2.2)
    ax.text(6, 7.2, "centre 0°", fontsize=fs - 1, color=C.INK); ax.text(118.5, 7.2, "centre 112.5°", fontsize=fs - 1, color=C.INK)
    ax.set_title("position = central phase of the base wave (orders 0 to 7; one peak in the whole period)", fontsize=fs, color=C.INK, loc="left")
    ax = axs[2]
    ax.plot(XS, f(range(0, 32, 4), 0), color=C.ORANGE, lw=2.2)
    ax.set_title("without the base wave (orders 0, 4, 8, …, 28 only): four equal peaks — localized, but which turn cannot be read", fontsize=fs if not portrait else fs - 2, color=C.INK, loc="left")
    for ax in axs:
        ax.axhline(0, color=C.EDGE, lw=0.8); ax.set_xlim(-180, 180); ax.set_xticks([-180, -90, 0, 90, 180]); ax.set_ylim(-2.5, 8.8); C.clean(ax, fs)
    axs[2].set_xlabel("phase over one whole period (degrees)", fontsize=fs - 1, color=C.INK2)
    fig.suptitle("Reading of standing waves: position is a central phase, spread is an order" if not portrait else "Reading of standing waves:\nposition is a central phase, spread is an order", fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95 if not portrait else 0.93)); return fig


C.save_both(__file__, draw, ["schematic of known sums of cos waves; no measured values of this system.", "full width at half maximum of sum_{k=0}^{K} cos(kx):"] + [f"   K = {K}: {half_width(range(K + 1)):.2f} deg" for K in (1, 3, 7)] +
            [f"orders 0, 4, ..., 28: value at 0, 90, 180, 270 deg: " + ", ".join(f"{sum(math.cos(math.radians(k * x)) for k in range(0, 32, 4)):.1f}" for x in (0, 90, 180, 270))])
