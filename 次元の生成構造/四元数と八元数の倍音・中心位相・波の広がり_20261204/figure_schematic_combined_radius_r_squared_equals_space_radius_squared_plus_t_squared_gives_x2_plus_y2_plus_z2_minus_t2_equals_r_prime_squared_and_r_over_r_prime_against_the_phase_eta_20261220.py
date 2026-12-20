#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""説明図：見えない方向の半径 R に、空間の半径 R′ と発展方向の t がともに入る。R² = R′² + t² から x² + y² + z² − t² = R′²。光が等しく進むように決めた位相 η では R = R′/cos η、t = R′ tan η。2026-12-20

左: 直角三角形（R′、t、R）。中: 空間の半径 R = sqrt(R′² + t²) を t に対して描いた曲線（x² − t² = R′² の 1 枚）。右: R/R′ = 1/cos η と t/R′ = tan η を η に対して描いた曲線。
右の関係はド・ジッター空間の既知の関係（cosh と sinh を η で書き直したもの）。本稿の系でこの関係が成り立つかは確かめていない（解釈の図）。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import math
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C


def tri(ax, fs):
    C.blank(ax); ax.set_aspect("equal"); ax.set_xlim(-0.6, 4.8); ax.set_ylim(-1.0, 4.0)
    ax.plot([0, 4, 4, 0], [0, 0, 3, 0], color=C.INK, lw=1.8)
    ax.plot([3.75, 3.75, 4], [0, 0.25, 0.25], color=C.INK2, lw=1.0)
    ax.text(2.0, -0.18, "R′  (radius of space)", ha="center", va="top", fontsize=fs, color=C.INK)
    ax.text(4.12, 1.5, "t\n(development\ndirection)", ha="left", va="center", fontsize=fs, color=C.INK)
    ax.text(1.75, 1.75, "R", ha="right", va="bottom", fontsize=fs + 2, color=C.RED)
    ax.plot([0, 4], [0, 3], color=C.RED, lw=2.4)
    ax.text(-0.5, 3.9, "R² = R′² + t²", fontsize=fs + 2, color=C.INK, va="top")
    ax.text(-0.5, 3.35, "the one radius the resident cannot see\n(written with the imaginary unit)", fontsize=fs - 1, color=C.INK2, va="top")
    ax.text(-0.5, -0.65, "x² + y² + z² = R²   →   x² + y² + z² − t² = R′²", fontsize=fs, color=C.INK, va="top")


def hyp(ax, fs):
    ts = [i / 100 for i in range(-300, 301)]
    ax.plot([math.sqrt(1 + t * t) for t in ts], ts, color=C.BLUE, lw=2.2); ax.plot([-math.sqrt(1 + t * t) for t in ts], ts, color=C.BLUE, lw=2.2)
    ax.plot([-3.3, 3.3], [-3.3, 3.3], color=C.EDGE, lw=1.0); ax.plot([-3.3, 3.3], [3.3, -3.3], color=C.EDGE, lw=1.0)
    ax.plot([-1, 1], [0, 0], "o", ms=7, color=C.BLUE, mec="white", mew=1.5); ax.text(1.08, -0.35, "R′", fontsize=fs, color=C.INK)
    ax.set_xlim(-3.4, 3.4); ax.set_ylim(-3.2, 3.2); ax.set_aspect("equal"); ax.axhline(0, color=C.EDGE, lw=0.8); ax.axvline(0, color=C.EDGE, lw=0.8)
    ax.set_xlabel("one space direction, in units of R′", fontsize=fs - 1, color=C.INK2); ax.set_ylabel("t, in units of R′", fontsize=fs - 1, color=C.INK2); C.clean(ax, fs)
    ax.set_title("the radius of space grows with t:\nR = √(R′² + t²)", fontsize=fs, color=C.INK, loc="left")


def eta(ax, fs):
    es = [i / 10 for i in range(0, 861)]
    ax.plot(es, [1 / math.cos(math.radians(e)) for e in es], color=C.BLUE, lw=2.2); ax.plot(es, [math.tan(math.radians(e)) for e in es], color=C.RED, lw=2.2)
    ax.text(14, 3.0, "R / R′ = 1 / cos η", fontsize=fs, color=C.INK, va="center"); ax.plot([11], [3.0], "s", ms=6, color=C.BLUE)
    ax.text(14, 4.2, "t / R′ = tan η", fontsize=fs, color=C.INK, va="center"); ax.plot([11], [4.2], "s", ms=6, color=C.RED)
    ax.axvline(90, color=C.INK2, lw=1.0, ls=(0, (4, 3))); ax.set_xlim(0, 93); ax.set_ylim(0, 12); ax.set_xticks([0, 30, 60, 90])
    ax.set_xlabel("η (degrees): the phase in which light advances equally", fontsize=fs - 1, color=C.INK2); C.clean(ax, fs)
    ax.set_title("equal steps of η: both diverge at η = 90°\n(known relation of de Sitter space;\nnot yet tested on this system)", fontsize=fs, color=C.INK, loc="left")


def draw(portrait):
    fs = 12
    fig, axs = plt.subplots(3, 1, figsize=(7.5, 19)) if portrait else plt.subplots(1, 3, figsize=(18, 6.8))
    tri(axs[0], fs); hyp(axs[1], fs); eta(axs[2], fs if not portrait else fs - 1)
    fig.suptitle("The combined radius: R² = R′² + t²  (interpretation)", fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94)); return fig


C.save_both(__file__, draw, ["schematic of the interpretation; no measured values.", "eta (deg), R/R' = 1/cos, t/R' = tan:"] + [f"   {e:3d}  {1 / math.cos(math.radians(e)):.4f}  {math.tan(math.radians(e)):.4f}" for e in (0, 15, 30, 45, 60, 75, 85)])
