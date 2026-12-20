#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""説明図：大円の上の住民は、等しい位相の刻みを、等しい長さ R·Δφ の直線運動として読む。中心投影（半径 R）で読むと同じ刻みは R·tan φ に写る。N 刻みで元に戻る。2026-12-20

左: 半径 R の円、中心 O、接線。円周上の等間隔の点（Δφ = 15°）と、中心から接線への投影（x = R tan φ）。
右上: 住民の読み（直線の上に等間隔、長さ R·Δφ）。右下: N = 8 刻みで元に戻る輪（端が無い、有限）。
これは読み方を示す説明図で、測った値は入っていない。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import math
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

STEP = 15; KS = range(-4, 5)


def left(ax, fs):
    t = [math.radians(i) for i in range(361)]
    ax.plot([math.cos(x) for x in t], [math.sin(x) for x in t], color=C.EDGE, lw=1.8)
    ax.plot([-2.1, 2.1], [1, 1], color=C.INK2, lw=1.2)
    for k in KS:
        a = math.radians(90 - STEP * k); x, y = math.cos(a), math.sin(a); xp = math.tan(math.radians(STEP * k))
        ax.plot([0, xp], [0, 1], color=C.EDGE, lw=0.9, zorder=0)
        ax.plot([x], [y], "o", ms=8, color=C.BLUE, mec="white", mew=1.5, zorder=3); ax.plot([xp], [1], "o", ms=8, color=C.RED, mec="white", mew=1.5, zorder=3)
    ax.plot([0], [0], "o", ms=5, color=C.INK); ax.text(0.06, -0.10, "O", fontsize=fs, color=C.INK)
    ax.plot([0, 0], [0, 1], color=C.INK, lw=1.4); ax.text(0.05, 0.45, "R", fontsize=fs + 1, color=C.INK)
    ax.text(-2.1, 1.12, "central projection onto the tangent line:  x = R·tan φ  (unequal steps)", fontsize=fs - 1, color=C.INK, va="bottom")
    ax.plot([-2.18], [1.17], "s", ms=6, color=C.RED, clip_on=False)
    ax.text(-2.1, -1.25, "on the great circle: equal steps of phase Δφ", fontsize=fs - 1, color=C.INK, va="top"); ax.plot([-2.18], [-1.31], "s", ms=6, color=C.BLUE, clip_on=False)
    ax.text(-2.1, -1.48, "R points in a direction the resident cannot look into", fontsize=fs - 1, color=C.INK2, va="top")
    ax.set_xlim(-2.3, 2.3); ax.set_ylim(-1.75, 1.45); ax.set_aspect("equal"); C.blank(ax)


def right(ax, fs):
    C.blank(ax); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    ax.text(0.2, 9.6, "what the resident reads: a straight line with equal lengths", fontsize=fs, color=C.INK, va="top")
    ax.plot([0.6, 9.4], [7.9, 7.9], color=C.INK2, lw=1.2)
    for k in range(9):
        ax.plot([1 + k], [7.9], "o", ms=8, color=C.BLUE, mec="white", mew=1.5)
    ax.annotate("", xy=(5, 7.45), xytext=(4, 7.45), arrowprops=dict(arrowstyle="<->", color=C.INK2, lw=1.0)); ax.text(4.5, 7.05, "R·Δφ", ha="center", fontsize=fs, color=C.INK)
    ax.text(0.2, 6.2, "The resident believes this is a distance.\nWhat is measured is the phase difference Δφ.", fontsize=fs - 1, color=C.INK2, va="top")
    ax.text(0.2, 4.6, "after N steps the line is back at its start: finite, closed, no boundary", fontsize=fs, color=C.INK, va="top")
    cx, cy, r = 2.2, 2.0, 1.45; t = [math.radians(i) for i in range(361)]
    ax.plot([cx + r * math.cos(x) for x in t], [cy + r * math.sin(x) for x in t], color=C.EDGE, lw=1.8)
    for k in range(8):
        a = math.radians(22.5 + 45 * k); ax.plot([cx + r * math.cos(a)], [cy + r * math.sin(a)], "o", ms=8, color=C.BLUE, mec="white", mew=1.5)
    ax.text(4.3, 3.0, "N = 8: 8 steps of 45°.\nIn units of one step,  R = N / (2π) = 1.273.\nThe state fixes this ratio only.", fontsize=fs - 1, color=C.INK2, va="top")
    ax.text(4.3, 1.3, "R appears only when an area is swept\n(two directions at once), never along one line.", fontsize=fs - 1, color=C.INK2, va="top")
    ax.set_aspect("equal")


def draw(portrait):
    fs = 12
    fig, axs = plt.subplots(2, 1, figsize=(7.5, 13)) if portrait else plt.subplots(1, 2, figsize=(16, 7.4))
    left(axs[0], fs if not portrait else fs - 2); right(axs[1], fs if not portrait else fs - 2)
    fig.suptitle("The resident on a great circle: flat and straight in one direction, yet finite and closed as a whole" if not portrait else
                 "The resident on a great circle:\nflat and straight in one direction,\nyet finite and closed as a whole", fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94 if not portrait else 0.92)); return fig


C.save_both(__file__, draw, ["schematic; no measured values.", f"phase step drawn: {STEP} deg; projected positions x/R = tan(phi): " + ", ".join(f"{math.tan(math.radians(STEP * k)):.4f}" for k in KS), f"N = 8: R in units of one step = {8 / (2 * math.pi):.4f}"])
