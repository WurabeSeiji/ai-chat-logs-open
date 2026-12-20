#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：2×2×2 の 28 対の倍音を、偶数倍音だけ・奇数倍音だけ・両方の線形和の 3 通りで足し合わせた波。2026-12-20

状態: 配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1) の各マスを 1/2 にした周期 2 の配列。
倍音の番号: 対 (a, b) の位相が 45° の何倍か、という整数（位相が整数倍になっているかたまり、という読み方）。
  奇数倍音 = そのままの読み方 a + i b の位相 m（1, 3, 5, 7）。偶数倍音 = 双対な読み方 (a+b) + i(b−a) の位相 n（0, 2, 4, 6）。
  重み w = その位相にある向きつきの対の数（56 対を数える。作図プログラム「…the_28_pairs_of_cells_as_harmonics…」の compute() を読み込んで数える）。
足し合わせ: 偶数だけ E(x) = Σ_n w_n cos(n x)、奇数だけ O(x) = Σ_m w_m cos(m x)、両方 E(x) + O(x)。
  横軸 x は波を描くための変数（基音 1 周を 0°〜360° とする）。系の中の量ではない。足し合わせは描くための線形和で、Tri の演算ではない。
  割り算はしていない（正規化なし、縦軸は対の数の単位のまま）。乱数は使わない。
出力: results/<このファイル名>.png / .svg（横長）、_portrait_for_phone.png / .svg（縦長）、.txt（重み・格子点での値・山の幅・実行記録）
使い方: python3 このファイル
"""
import hashlib, importlib.util, math, pathlib, time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
SRC = HERE / "figure_tri_on_2x2x2_the_28_pairs_of_cells_as_harmonics_phase_multiplied_by_1_3_5_7_under_one_tri_waves_complete_network_and_the_dual_reading_by_sum_and_difference_with_even_phases_20261220.py"
BLUE, RED, INK, INK2, EDGE = "#0072B2", "#D55E00", "#191919", "#666666", "#c8c8c8"


def weights():
    spec = importlib.util.spec_from_file_location("pairs", SRC); mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    rows = mod.compute()[4]
    odd = {m: sum(1 for r in rows if r["m0"] == m) for m in (1, 3, 5, 7)}
    even = {n: sum(1 for r in rows if r["n0"] == n) for n in (0, 2, 4, 6)}
    return even, odd


def f(w, x):
    return sum(c * math.cos(math.radians(k * x)) for k, c in w.items())


def half_width(fn, peak):
    """x = 0 の山が半分の高さに下がる位置を 0.01° 刻みで探し、全幅を返す。"""
    x = 0.0
    while fn(x) > peak / 2:
        x += 0.01
    return 2 * x


def panel(ax, w, total, color, title, fs, ylim, both=None):
    xs = [i * 0.25 - 180 for i in range(1441)]
    for k, c in w.items():
        ax.plot(xs, [c * math.cos(math.radians(k * x)) for x in xs], color=EDGE, lw=1.0, zorder=1)
    if both:
        ax.plot(xs, [f(both[0], x) for x in xs], color=BLUE, lw=1.2, alpha=0.75, zorder=2)
        ax.plot(xs, [f(both[1], x) for x in xs], color=RED, lw=1.2, alpha=0.75, zorder=2)
    ax.plot(xs, [total(x) for x in xs], color=color, lw=2.4, zorder=3)
    for j in range(-4, 5):
        ax.plot([45 * j], [total(45 * j)], "o", ms=7, color=color, mec="white", mew=1.8, zorder=4)
    ax.axhline(0, color=EDGE, lw=0.8, zorder=0)
    ax.set_xlim(-180, 180); ax.set_ylim(*ylim); ax.set_xticks([-180, -90, 0, 90, 180])
    ax.tick_params(labelsize=fs - 2, colors=INK2, length=3)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(EDGE)
    ax.set_title(title, fontsize=fs, color=INK, loc="left")
    ax.set_xlabel("drawing variable x (degrees; one turn of the base wave)", fontsize=fs - 2, color=INK2)


def draw(even, odd, portrait, suffix):
    fs = 11.5
    fig, axes = plt.subplots(*((3, 1) if portrait else (1, 3)), figsize=(7.6, 15.5) if portrait else (18.5, 6.6), dpi=200)
    E = lambda x: f(even, x); O = lambda x: f(odd, x); S = lambda x: E(x) + O(x)
    allw = dict(even); allw.update(odd)
    ylim = (-75, 122)
    panel(axes[0], even, E, BLUE, "even harmonics only: n = 0, 2, 4, 6\nequal peaks at 0° and ±180°", fs, ylim)
    panel(axes[1], odd, O, RED, "odd harmonics only: m = 1, 3, 5, 7\npeak at 0°, opposite peak at ±180°", fs, ylim)
    panel(axes[2], allw, S, INK, "linear sum of both (thin lines: even in blue, odd in red)\none peak at 0°; the peaks at ±180° cancel", fs, ylim, both=(even, odd))
    axes[0].set_ylabel("sum of cos waves (unit: number of ordered pairs)", fontsize=fs - 2, color=INK2)
    fig.suptitle("Tri on 2×2×2, the period-2 array: harmonics of the 28 pairs of cells added as cos waves.\n"
                 "weights = number of ordered pairs at each phase (even: 12, 16, 12, 16; odd: 12, 16, 12, 16); grey = single harmonics; dots = the 8 lattice points 45°×j" if not portrait else
                 "Tri on 2×2×2, the period-2 array:\nharmonics of the 28 pairs added as cos waves.\ngrey = single harmonics; dots = lattice points 45°×j",
                 fontsize=fs + 1.5, color=INK, x=0.06 if portrait else 0.03, ha="left", y=0.995 if portrait else 0.985)
    fig.subplots_adjust(left=0.13 if portrait else 0.05, right=0.97 if portrait else 0.99, top=0.905 if portrait else 0.76, bottom=0.05 if portrait else 0.11, hspace=0.42, wspace=0.14)
    fig.savefig(str(OUT) + suffix + ".png"); fig.savefig(str(OUT) + suffix + ".svg")
    plt.close(fig)


def main():
    t0 = time.time()
    even, odd = weights()
    E = lambda x: f(even, x); O = lambda x: f(odd, x); S = lambda x: E(x) + O(x)
    txt = ["weights (number of ordered pairs at each phase, in units of 45 degrees):", "   even harmonics (dual reading): " + str(even), "   odd harmonics (reading a + i b): " + str(odd), "",
           "values at the lattice points x = 45 degrees * j:", "     x      even      odd      both"]
    txt += [f"   {45 * j:4d}  {E(45 * j):8.3f} {O(45 * j):8.3f} {S(45 * j):8.3f}" for j in range(-4, 5)]
    txt += ["", f"peak at x = 0: even {E(0):.0f}, odd {O(0):.0f}, both {S(0):.0f}", f"value at x = 180: even {E(180):.0f}, odd {O(180):.0f}, both {S(180):.0f}",
            f"full width at half height of the peak at x = 0 (degrees): even {half_width(E, E(0)):.2f}, odd {half_width(O, O(0)):.2f}, both {half_width(S, S(0)):.2f}",
            f"largest |value| of the linear sum outside the main peak (|x| from 45 to 180, step 0.01): {max(abs(S(45 + i * 0.01)) for i in range(13501)):.3f}",
            "E(x + 180) = E(x) and O(x + 180) = -O(x) at all sampled x (step 0.25): "
            + str(all(abs(E(x + 180) - E(x)) < 1e-9 and abs(O(x + 180) + O(x)) < 1e-9 for x in [i * 0.25 for i in range(1440)]))]
    draw(even, odd, False, ""); draw(even, odd, True, "_portrait_for_phone")
    txt += ["", "program: " + pathlib.Path(__file__).name, "sha256 of the program: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
            "run: " + time.strftime("%Y-%m-%d %H:%M:%S") + f"   {time.time() - t0:.1f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
