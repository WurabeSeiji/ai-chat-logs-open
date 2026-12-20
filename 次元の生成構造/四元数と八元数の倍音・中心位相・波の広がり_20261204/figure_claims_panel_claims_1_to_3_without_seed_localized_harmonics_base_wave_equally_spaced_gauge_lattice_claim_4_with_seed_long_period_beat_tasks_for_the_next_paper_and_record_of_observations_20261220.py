#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""主張パネル図（12/20 夜に木原さんが固定した主張の区分で作り直したもの）。2026-12-20

区分: A = 主張 1〜3（種が無い場合）、B = 主張 4（種がある場合：発展方向の長い周期のうなり）、C = 次の課題（今回は主張しない）、D = 種ありの観察の記録（次の課題の材料。結論は引かない）。
  種なしでは短い周期 2 の繰り返しは起こっているが、長期的な発展（長い周期性）は起こらない。この 2 つを区別して書く。
小さい図は、保存済みの数表と式からこのプログラムが描き直す（ほかの図の画像を貼り込まない）。
  A: 2×2×2 の 56 対の倍音の線形和（作図「…the_28_pairs_of_cells_as_harmonics…」の compute() から重みを数える）、入れ子の読み（符号は配列 1 から）、
     等間隔の中心位相（N = 8、φ_n = 360°(n + 1/2)/8）、大円と中心投影。
  B: 上の段の成分 c_ik（解析「…upper_level_8_sums_split…」の _equal_eps.tsv、偶数の保存歩）。種なしは 0 のまま。縦線 = うなりの周期 120.507/ε（ε = 1/16。12/19 の解析の値）とその 2 倍。
  C: R² = R′² + t² の三角形。
  D: 上の段と下の段のずれ（読出し「…two_levels…」の _equal_eps.tsv）、上の段の 7 成分、階数 1 への戻り（読出し「readout_n8_rank_1_state_after_the_switch…」の .tsv）。
文は論文の主張の要約（英語）。割り算・正規化はこの作図では入れていない。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import importlib.util, itertools, math, pathlib
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

HERE = pathlib.Path(__file__).resolve().parent; R = HERE / "results"
PAIRS = HERE / "figure_tri_on_2x2x2_the_28_pairs_of_cells_as_harmonics_phase_multiplied_by_1_3_5_7_under_one_tri_waves_complete_network_and_the_dual_reading_by_sum_and_difference_with_even_phases_20261220.py"
TWO = R / "readout_n8_packed_8x8x8_amplitude_1over2_runs_two_levels_upper_2x2x2_of_the_8_sums_over_64_cells_of_equal_parity_and_lower_level_inside_each_64_pair_phases_and_deviation_at_every_saved_step_20261220_equal_eps.tsv"
SEV = R / "analysis_n8_packed_8x8x8_amplitude_1over2_runs_upper_level_8_sums_split_by_sum_and_difference_along_the_three_indices_into_7_components_which_stay_which_turn_and_which_grow_over_the_saved_steps_20261220_equal_eps.tsv"
RK = R / "readout_n8_rank_1_state_after_the_switch_as_initial_value_reference_and_same_seed_again_rank_1_residual_change_per_step_and_the_three_factors_at_every_step_to_200_20261220.tsv"
spec = importlib.util.spec_from_file_location("pairs", PAIRS); mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
rows = mod.compute()[4]; W = {k: 0 for k in range(8)}
for r in rows: W[r["m0"]] += 1; W[r["n0"]] += 1
XS = [i * 0.5 - 180 for i in range(721)]; SUM = [sum(c * math.cos(math.radians(k * x)) for k, c in W.items()) for x in XS]
d = np.loadtxt(TWO, skiprows=1); t2 = d[:, 0].astype(int); ev = (t2 % 2 == 0) & (t2 <= 3840); T2, LO, UP = t2[ev], d[ev, 21], d[ev, 22]
s = np.loadtxt(SEV, skiprows=1); ts = s[:, 0].astype(int); es = (ts % 2 == 0) & (ts <= 3840); TS, CS = ts[es], s[es, 1:8] * 1e4
rk = [l.split("\t") for l in RK.read_text().splitlines()[1:]]; RT = [int(x[0]) for x in rk if int(x[0]) <= 12]; RV = [float(x[3]) for x in rk if int(x[0]) <= 12]
SIGN = dict(zip(itertools.product(range(2), repeat=3), (1, 1, 1, -1, -1, -1, 1, -1)))
PERIOD = 120.507 * 16   # うなりの周期（歩）= 120.507 / ε、ε = 1/16（12/19 の解析の値）
BAND = {"A": ("#e8f1f8", C.BLUE, "A  Claims 1 to 3 — without a seed (high symmetry)"), "B": ("#fbeee4", C.RED, "B  Claim 4 — with a seed"),
        "C": ("#fdf6e3", C.ORANGE, "C  Tasks for the next paper — not claimed here"), "D": ("#f3f3f3", C.GREY, "D  Observations with a seed — record only, material for C")}
TEXT = {
    "A": ["1. The states cannot be told apart, and yet there is a localized structure of harmonics: the pairs of cells of the period-2 2×2×2 array, read as complex numbers, have phases at multiples of 45° (harmonics 0 to 7), and their sum has one peak.",
          "2. A base wave can be defined. Reading cells that cannot be told apart as one 1×1×1, level by level, the packed array of any size N is one 2×2×2.",
          "3. Without assuming a background space, once the whole is read as one turn of phase, a gauge-like lattice of equal spacing is built from standing waves at rest and localized. As a background it looks like S³. Because the states cannot be told apart, the spacing is equal; the spacing is read as a phase difference."],
    "B": ["4. In the development direction there is a beat of half a wavelength, which can serve as the base of a gauge of the development direction. A seed is needed to read this periodicity.",
          "Without a seed the short repetition of period 2 goes on, but no long-term development occurs: no long period appears in 40,000 steps.",
          "With an equal seed, N = 8: beat period T × ε = 120.0 to 120.6 in the runs, 120.507 from the reduced equations; in the reduced equations proportional to N³; divergence after 2 periods (2T)."],
    "C": ["T1. Whether the development, which needs a seed, is compatible with the highly symmetric gauge of space (claim 3, which is without a seed).",
          "T2. When a seed is added: how the spacing of the gauge moves; whether the central phase of the localization moves like a translation; whether that is seen as an excitation of the gauge; or whether the gauge hardly moves and the central phase of a particle-like localized wave moves a lot.",
          "T3. How to read the phase of t. With R² = R′² + t² one gets x² + y² + z² − t² = R′², but which quantity of the state is t is not known. The cross term of the curvature including the development direction has not been compared."],
    "D": ["O1. What changes is the relation between the 8 groups of cells of equal parity (upper level); the differences inside the groups (lower level) are fixed after one step.",
          "O2. Of the 7 components of the upper level, c_j and c_ijk do not change; c_i, c_k, c_ik diverge together.",
          "O3. After the divergence the state has rank 1; given the same seed again it is back at rank 1 in 6 steps.",
          "O4. The 64 blocks of 2×2×2 cells: one kind without a seed; with the seed 8 kinds (0 against not 0 along each index)."]}


def wrap(s, n):
    out, line = [], ""
    for w in s.split(" "):
        if len(line) + len(w) + 1 > n: out.append(line); line = w
        else: line = (line + " " + w).strip()
    return "\n".join(out + [line])


def small(ax, fs, title):
    C.clean(ax, fs - 1); ax.set_title(title, fontsize=fs - 1, color=C.INK, loc="left", pad=3)


def a1(ax, fs):
    ax.plot(XS, SUM, color=C.BLUE, lw=1.8); ax.axhline(0, color=C.EDGE, lw=0.6); ax.set_xlim(-180, 180); ax.set_xticks([-180, 0, 180]); small(ax, fs, "sum of the 8 harmonics")


def a2(ax, fs):
    C.blank(ax); ax.set_aspect("equal"); ax.set_xlim(0, 13.5); ax.set_ylim(-0.3, 8.6)
    col = lambda r, q: "#9ec9e2" if SIGN[(0, r % 2, q % 2)] > 0 else "#f2b48c"
    for r in range(8):
        for q in range(8): ax.add_patch(Rectangle((q, 7 - r), 1, 1, fc=col(r, q), ec="white", lw=0.5))
    for r in range(2):
        for q in range(2): ax.add_patch(Rectangle((10 + q * 1.6, 2.4 + (1 - r) * 1.6), 1.6, 1.6, fc=col(r, q), ec="white", lw=1.0))
    ax.annotate("", xy=(9.8, 4), xytext=(8.3, 4), arrowprops=dict(arrowstyle="-|>", color=C.INK2, lw=1.1)); ax.set_title("8×8×8 as one 2×2×2", fontsize=fs - 1, color=C.INK, loc="left", pad=3)


def b1(ax, fs):
    t = [math.radians(i) for i in range(361)]; ax.plot([math.cos(x) for x in t], [math.sin(x) for x in t], color=C.EDGE, lw=1.3)
    for n in range(8):
        a = math.radians(45 * n + 22.5); ax.plot([math.cos(a)], [math.sin(a)], "o", ms=6, color=C.BLUE, mec="white", mew=1.0)
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.set_aspect("equal"); C.blank(ax); ax.set_title("central phases, 45° apart", fontsize=fs - 1, color=C.INK, loc="left", pad=3)


def b2(ax, fs):
    t = [math.radians(i) for i in range(20, 161)]; ax.plot([math.cos(x) for x in t], [math.sin(x) for x in t], color=C.EDGE, lw=1.3); ax.plot([-1.9, 1.9], [1, 1], color=C.INK2, lw=0.9)
    for k in range(-3, 4):
        a = math.radians(90 - 15 * k); xp = math.tan(math.radians(15 * k)); ax.plot([0, xp], [0, 1], color=C.EDGE, lw=0.6)
        ax.plot([math.cos(a)], [math.sin(a)], "o", ms=5, color=C.BLUE, mec="white", mew=0.8); ax.plot([xp], [1], "o", ms=5, color=C.RED, mec="white", mew=0.8)
    ax.plot([0, 0], [0, 1], color=C.INK, lw=1.1); ax.text(0.06, 0.4, "R", fontsize=fs - 1, color=C.INK)
    ax.set_xlim(-2, 2); ax.set_ylim(-0.1, 1.25); ax.set_aspect("equal"); C.blank(ax); ax.set_title("central projection", fontsize=fs - 1, color=C.INK, loc="left", pad=3)


def b3(ax, fs):
    ax.plot([0, 4, 4], [0, 0, 3], color=C.INK, lw=1.3); ax.plot([0, 4], [0, 3], color=C.RED, lw=1.8)
    ax.text(2, -0.25, "R′", ha="center", va="top", fontsize=fs - 1, color=C.INK); ax.text(4.15, 1.5, "t", va="center", fontsize=fs - 1, color=C.INK); ax.text(1.7, 1.7, "R", ha="right", fontsize=fs - 1, color=C.RED)
    ax.set_xlim(-0.3, 4.8); ax.set_ylim(-0.9, 3.3); ax.set_aspect("equal"); C.blank(ax); ax.set_title("R² = R′² + t²", fontsize=fs - 1, color=C.INK, loc="left", pad=3)


def c1(ax, fs):
    ax.semilogy(T2, LO, color=C.BLUE, lw=1.8); ax.semilogy(T2, UP, color=C.RED, lw=1.8); ax.set_xlim(0, 3841); ax.set_xticks([0, 2000, 3841]); ax.set_ylim(2e-5, 3)
    ax.text(150, 2.2e-3, "lower level", fontsize=fs - 2, color=C.INK); ax.text(150, 3.2e-5, "upper level", fontsize=fs - 2, color=C.INK); small(ax, fs, "squared deviation vs step τ")


def c2(ax, fs):
    for k, col in zip(range(7), (C.BLUE, C.ORANGE, C.SKY, C.GREEN, C.PINK, C.RED, C.GREY)): ax.plot(TS, CS[:, k], color=col, lw=1.5)
    ax.axhline(0, color=C.EDGE, lw=0.6); ax.set_ylim(-5, 6.5); ax.set_xlim(0, 3841); ax.set_xticks([0, 2000, 3841])
    ax.text(2500, -3.2, "c_ijk", fontsize=fs - 2, color=C.INK); ax.text(2500, 0.25, "c_j", fontsize=fs - 2, color=C.INK); ax.text(2300, 4.6, "c_i, c_k, c_ik", fontsize=fs - 2, color=C.INK); small(ax, fs, "7 components (×10⁴) vs step τ")


def c3(ax, fs):
    ax.semilogy(RT, RV, "-o", color=C.RED, lw=1.6, ms=4); ax.set_xlim(-0.5, 12.5); ax.set_xticks([0, 6, 12]); ax.set_ylim(1e-170, 1e5); ax.set_yticks([1e-150, 1e-100, 1e-50, 1]); small(ax, fs, "distance from rank 1 vs step")


def b4(ax, fs):
    ax.plot(TS, CS[:, 5], color=C.RED, lw=1.8); ax.plot([0, 3841], [0, 0], color=C.BLUE, lw=1.8)
    for x, lab in ((PERIOD, "1 period"), (2 * PERIOD, "2 periods")):
        ax.axvline(x, color=C.INK2, lw=0.9, ls=(0, (4, 3))); ax.text(x - 40, 5.6, lab, fontsize=fs - 2, color=C.INK2, ha="right", va="top")
    ax.set_ylim(-2.5, 6); ax.set_xlim(0, 4000); ax.set_xticks([0, 1000, 2000, 3000, 4000])
    ax.text(150, 0.35, "no seed: 0 at every step", fontsize=fs - 2, color=C.INK); ax.text(150, -1.9, "with seed", fontsize=fs - 2, color=C.INK)
    small(ax, fs, "component c_ik of the upper level (×10⁴) vs step τ (even saved steps)")


GFX = {"A": (a1, a2, b1, b2), "B": (b4,), "C": (b3,), "D": (c1, c2, c3)}


def draw(portrait):
    fs = 12 if not portrait else 10.5
    if not portrait:
        fig = plt.figure(figsize=(19, 13.4)); cells = {"A": (0.01, 0.47, 0.485, 0.435), "B": (0.505, 0.47, 0.485, 0.435), "C": (0.01, 0.015, 0.485, 0.435), "D": (0.505, 0.015, 0.485, 0.435)}; width = 88
    else:
        fig = plt.figure(figsize=(9, 30)); cells = {"A": (0.02, 0.725, 0.96, 0.235), "B": (0.02, 0.495, 0.96, 0.22), "C": (0.02, 0.265, 0.96, 0.22), "D": (0.02, 0.01, 0.96, 0.245)}; width = 84
    for key, (x, y, w, h) in cells.items():
        bg, edge, head = BAND[key]
        fig.patches.append(Rectangle((x, y), w, h, transform=fig.transFigure, fc=bg, ec=edge, lw=1.2, zorder=0))
        fig.text(x + 0.012, y + h - 0.012, head, fontsize=fs + 3, color=C.INK, va="top", weight="bold")
        g = GFX[key]; gh = (0.36 if g else 0.0) * h; ty = y + h - (0.052 if not portrait else 0.022)
        body = "\n\n".join(wrap(s_, width) for s_ in TEXT[key])
        fig.text(x + 0.012, ty, body, fontsize=fs + (0.5 if not portrait else 0), color=C.INK, va="top", linespacing=1.25)
        for n, fn in enumerate(g):
            gw = (w - 0.06) / len(g)
            ax = fig.add_axes([x + 0.035 + n * gw, y + 0.03 * (1 if not portrait else 0.5) + 0.01, gw - 0.05, gh - 0.045 * (1 if not portrait else 0.55)]); ax.set_facecolor("none"); ax.set_zorder(3); fn(ax, fs)
    fig.suptitle("Claims of this paper: without a seed, localized harmonics, a base wave and an equally spaced gauge lattice read as phase differences;\nwith a seed, a long beat in the development direction  (triangle loop product Tri; packed 8×8×8)" if not portrait else
                 "Claims: without a seed, localized harmonics, a base wave,\nan equally spaced gauge lattice; with a seed, a long beat", fontsize=fs + 5, color=C.INK, x=0.012, ha="left", y=0.985 if not portrait else 0.992)
    return fig


C.save_both(__file__, draw, ["claims panel; texts:"] + [f"[{k}] {BAND[k][2]}" + "".join("\n   " + t for t in TEXT[k]) for k in "ABCD"] + ["", "weights of the harmonics 0..7 used in A1: " + str([W[k] for k in range(8)])], [PAIRS, TWO, SEV, RK])
