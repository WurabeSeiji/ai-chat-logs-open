#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""説明図：対称な状態では中心位相が等間隔に決まる。1×1 が 2×2 に分かれるたびに、子の中心は親の区間を等分した位置に来る。3 方向で N³ 個の位置が位相差として読める。2026-12-20

式: 全体を 1 周期 360° として、N = 2^k のとき φ_n = 360° × (n + 1/2) / N（原点の取り方は選択。状態が決めるのは間隔 360°/N）。
これは読み方を示す説明図で、測った値は入っていない。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import math
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

phi = lambda n, N: 360.0 * (n + 0.5) / N
pt = lambda deg, r=1.0: (r * math.cos(math.radians(deg)), r * math.sin(math.radians(deg)))


def ring(ax, N, fs, title, colour, parent=None, labels=True):
    t = [math.radians(i) for i in range(361)]
    ax.plot([math.cos(x) for x in t], [math.sin(x) for x in t], color=C.EDGE, lw=1.5)
    if parent:
        for n in range(parent):
            x, y = pt(phi(n, parent)); ax.plot([x], [y], "o", ms=7, mfc="white", mec=C.GREY, mew=1.5)
            for ch in (2 * n, 2 * n + 1):
                a, b = pt(phi(ch, N)); ax.plot([x, a], [y, b], color=C.EDGE, lw=1.0, zorder=0)
    for n in range(N):
        x, y = pt(phi(n, N)); ax.plot([x], [y], "o", ms=10, color=colour, mec="white", mew=1.8)
        if labels:
            a, b = pt(phi(n, N), 1.27); ax.text(a, b, f"{phi(n, N):g}°", ha="center", va="center", fontsize=fs - 3, color=C.INK2)
    ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.5, 1.5); ax.set_aspect("equal"); C.blank(ax); ax.set_title(title, fontsize=fs, color=C.INK, loc="left")


def draw(portrait):
    fs = 12
    if portrait:
        fig = plt.figure(figsize=(7.5, 15)); gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.0])
        axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]; axt = fig.add_subplot(gs[2, :])
    else:
        fig = plt.figure(figsize=(17, 7.2)); gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 1, 1, 1.25])
        axs = [fig.add_subplot(gs[0, i]) for i in range(4)]; axt = fig.add_subplot(gs[0, 4])
    ring(axs[0], 2, fs, "level 1: 2 cells\nspacing 180°", C.BLUE)
    ring(axs[1], 4, fs, "level 2: 4 cells\nspacing 90°", C.BLUE, parent=2)
    ring(axs[2], 8, fs, "level 3: 8 cells\nspacing 45°", C.BLUE, parent=4)
    ring(axs[3], 16, fs, "one more level: 16 cells\nspacing 22.5°", C.BLUE, parent=8, labels=False)
    C.blank(axt); axt.set_xlim(0, 1); axt.set_ylim(0, 1)
    lines = [("One index direction, the whole array as one period of 360°.", C.INK),
             ("When one cell splits into two, symmetry puts the two\nchildren at equal distances on both sides of the parent\n(open circles = parents).", C.INK2),
             ("φₙ = 360° × (n + 1/2) / N", C.INK),
             ("The state fixes the spacing 360°/N only.\nWhere 0° is put is a choice of the reader.", C.INK2),
             ("Three index directions: three such circles.\nN = 8: 8 × 8 × 8 = 512 positions, each a triple of\nphase differences.", C.INK),
             ("What is put in: three indices and N.\nWhat is read out: positions as phase differences,\nequal spacing, no origin, no boundary.", C.INK2)]
    y = 0.97
    for s, col in lines:
        axt.text(0.0, y, s, fontsize=fs if col == C.INK else fs - 1, color=col, va="top"); y -= 0.062 * (s.count("\n") + 1) + 0.045
    fig.suptitle("Central phases of a symmetric state are equally spaced" + (" — read 2×2×2 as 1×1×1 level by level" if not portrait else ""), fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94)); return fig


C.save_both(__file__, draw, ["schematic; no measured values.", "central phases phi_n = 360 (n + 1/2) / N:"] + [f"   N = {N}: " + ", ".join(f"{phi(n, N):g}" for n in range(N)) for N in (2, 4, 8)])
