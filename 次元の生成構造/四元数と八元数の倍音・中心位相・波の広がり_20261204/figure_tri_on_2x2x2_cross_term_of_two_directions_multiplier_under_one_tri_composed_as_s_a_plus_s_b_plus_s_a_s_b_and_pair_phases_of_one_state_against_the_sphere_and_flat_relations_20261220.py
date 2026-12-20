#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：2×2×2 の周期 2 の配列で、2 方向にまたがるときの交差項。左 = Tri 1 回の倍率 h と s = h − 1 の合成（線形和では合わず、積の項を足すと合う）。
右 = 1 つの時点の配列の中だけで読んだ対の位相 γ と、球面の式・平らな式が要求する γ の比較（合わない）。2026-12-20

値は解析プログラム「analysis_tri_on_2x2x2_cross_term_of_two_index_directions…」の関数を読み込んで作る（定義はそのプログラムのとおり。私が置いた対の取り方）。
右の図は、そのままの読み方（a + i b）で |α| = |β| = 45° になる 18 通りについて描く。割り算は使わない。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import collections, importlib.util, math, pathlib, sys, io, contextlib
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "analysis_tri_on_2x2x2_cross_term_of_two_index_directions_phase_of_pairs_differing_in_one_index_and_in_two_indices_compared_with_cos_gamma_equals_cos_alpha_cos_beta_and_with_the_flat_sum_of_squares_20261220.py"
spec = importlib.util.spec_from_file_location("cross", SRC); A = importlib.util.module_from_spec(spec); spec.loader.exec_module(A)
mod = A.mod
cnt = A.read(mod.A0, False)
n45 = sum(n for (a, b, g), n in cnt.items() if abs(a) == 45 and abs(b) == 45); g45 = {abs(g) for (a, b, g), n in cnt.items() if abs(a) == 45 and abs(b) == 45}
assert g45 == {45}
rows = mod.compute()[4]; F = set(mod.compute()[2]); hs = collections.defaultdict(set)
for r in rows: hs[(r["a"] in F, r["b"] in F)].add(r["h"])
h = {k: next(iter(v)) for k, v in hs.items()}; ha, hb, hab = h[(True, False)], h[(False, True)], h[(True, True)]
sa, sb, sab = ha - 1, hb - 1, hab - 1; lin = (sa + sb) % 8; withx = (sa + sb + sa * sb) % 8
sphere = math.degrees(math.acos(math.cos(math.radians(45)) ** 2)); flat = math.hypot(45, 45)
txt = [f"multiplier under one Tri: only a flips h = {ha}, only b flips h = {hb}, both flip h = {hab};  s = h - 1: {sa}, {sb}, {sab}",
       f"linear sum s_a + s_b mod 8 = {lin};  with cross term s_a + s_b + s_a*s_b mod 8 = {withx};  read s_both = {sab}",
       f"pairs of one state, reading a + i b, cases with |alpha| = |beta| = 45 deg: {n45} of 24; read |gamma| = 45 in all of them",
       f"sphere requires gamma = {sphere:.4f} deg, flat requires {flat:.4f} deg"]


def circle(ax, fs, marks, title):
    t = [i * math.pi / 180 for i in range(361)]
    ax.plot([math.cos(x) for x in t], [math.sin(x) for x in t], color=C.EDGE, lw=1.5)
    for k in range(8):
        x, y = math.cos(math.radians(45 * k)), math.sin(math.radians(45 * k))
        ax.plot([x], [y], "o", ms=5, color=C.EDGE); ax.text(1.16 * x, 1.16 * y, str(k), ha="center", va="center", fontsize=fs - 2, color=C.INK2)
    for k, col, lab, r in marks:
        x, y = math.cos(math.radians(45 * k)), math.sin(math.radians(45 * k))
        ax.plot([0, r * x], [0, r * y], color=col, lw=2.4); ax.plot([r * x], [r * y], "o", ms=10, color=col, mec="white", mew=2)
        dy = 0.0 if k not in (0, 4) else (0.30 if k == 0 else -0.36)
        ax.text(r * x * 0.55, r * y * 0.55 + dy, lab, color=C.INK, fontsize=fs - 1, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1.5))
    ax.set_xlim(-1.45, 1.45); ax.set_ylim(-1.45, 1.45); ax.set_aspect("equal"); C.blank(ax); ax.set_title(title, fontsize=fs, color=C.INK, loc="left")


def draw(portrait):
    fs = 13 if portrait else 12
    fig, axs = plt.subplots(3, 1, figsize=(7.5, 19)) if portrait else plt.subplots(1, 3, figsize=(17, 6.6))
    circle(axs[0], fs, [(sa, C.BLUE, f"s_a = {sa}", 1.0), (sb, C.GREEN, f"s_b = {sb}", 1.0)], "one direction at a time\n(numbers on the circle: phase in units of 45°, mod 8)")
    circle(axs[1], fs, [(lin, C.GREY, f"s_a + s_b = {lin}", 0.72), (withx, C.RED, f"s_a + s_b + s_a·s_b = {withx}\n= read value {sab}", 1.0)], "both directions:\nthe linear sum misses, the product term is needed")
    ax = axs[2]
    vals = [("read in one state", 45.0, C.RED), ("sphere:  cos γ = cos α · cos β", sphere, C.BLUE), ("flat:  γ² = α² + β²", flat, C.GREY)]
    for i, (lab, v, col) in enumerate(vals):
        ax.barh([2 - i], [v], height=0.5, color=col); ax.text(v + 1.2, 2 - i, f"{v:.2f}°", va="center", fontsize=fs, color=C.INK)
        ax.text(0, 2 - i + 0.36, lab, va="bottom", fontsize=fs - 1, color=C.INK)
    ax.set_xlim(0, 80); ax.set_ylim(-0.5, 2.9); ax.set_yticks([]); ax.set_xlabel("γ for α = β = 45° (degrees)", fontsize=fs - 1, color=C.INK2); C.clean(ax, fs); ax.spines["left"].set_visible(False)
    ax.set_title(f"pair phases inside one state ({n45} of 24 cases):\nthey fit neither relation — the development direction is left out", fontsize=fs, color=C.INK, loc="left")
    fig.suptitle("Tri on 2×2×2, the period-2 array: the cross term of two directions.\nMultiplier of the pair phase under one Tri, h, and s = h − 1" if not portrait else
                 "Tri on 2×2×2: the cross term of two directions.\nMultiplier under one Tri, h, and s = h − 1", fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.90 if not portrait else 0.95)); return fig


C.save_both(__file__, draw, txt, [SRC])
