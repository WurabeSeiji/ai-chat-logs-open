#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：2×2×2 の対の倍音の線形和を、2 つの読み方で別々に作って並べる。2026-12-20

状態: 配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1) の各マスを 1/2 にした周期 2 の配列（添字 4x+2y+z、T_(x+1)(y+1)(z+1)）。
式: Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk（添字は 1, 2）。
読み方 A（対の位相の次数）: 向きつきの対 (a, b) を a + i b と読み、位相 45°×m の m（1, 3, 5, 7）を奇数倍音の番号にする。
  双対な読み方 (a+b) + i(b−a) の位相 45°×n の n（0, 2, 4, 6）を偶数倍音の番号にする。Tri は使わない（＋のマスと−のマスの分け方だけで決まる）。
読み方 B（Tri 1 回の倍率）: Tri 1 回の後の位相 m' が m' ≡ h·m (mod 8) となる h（1, 3, 5, 7）を奇数倍音の番号にする。
  双対な読み方では n' ≡ n + s（h = 1, 5）または n' ≡ −n + s（h = 3, 7）で、s = h − 1（0, 2, 4, 6）。この s を偶数倍音の番号にする（全対で assert する）。
  Tri で符号が変わるマス F と変わらないマス U の分け方で決まる。
重み: その番号になる向きつきの対の数。自分自身との対を除いた 56 対と、含めた 64 対の両方を数える。
線形和: 偶数だけ E(x) = Σ w cos(番号·x)、奇数だけ O(x)、両方 E(x) + O(x)。横軸 x は波を描くための変数で系の中の量ではない。
  足し合わせは描くための線形和で Tri の演算ではない。割り算はしていない（正規化なし）。乱数は使わない。
値は全部このプログラムが式から作る（作図プログラム「…the_28_pairs_of_cells_as_harmonics…」の tri と phase を読み込む）。
出力: results/<このファイル名>.png / .svg（横長）、_portrait_for_phone.png / .svg（縦長）、.txt（重み・格子点での値・2 つの読み方の差・実行記録）
使い方: python3 このファイル
"""
import hashlib, importlib.util, itertools, math, pathlib, time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
SRC = HERE / "figure_tri_on_2x2x2_the_28_pairs_of_cells_as_harmonics_phase_multiplied_by_1_3_5_7_under_one_tri_waves_complete_network_and_the_dual_reading_by_sum_and_difference_with_even_phases_20261220.py"
BLUE, RED, INK, INK2, EDGE = "#0072B2", "#D55E00", "#191919", "#666666", "#c8c8c8"


def weights(with_self):
    spec = importlib.util.spec_from_file_location("pairs", SRC); mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    s0 = mod.A0; s1 = mod.tri(s0); ph = mod.phase
    A = {k: 0 for k in range(8)}; B = {k: 0 for k in range(8)}
    for a, b in itertools.product(mod.CELLS, repeat=2):
        if a == b and not with_self:
            continue
        m0, m1 = ph(s0[a], s0[b]), ph(s1[a], s1[b])
        n0, n1 = ph(s0[a] + s0[b], s0[b] - s0[a]), ph(s1[a] + s1[b], s1[b] - s1[a])
        h = [k for k in (1, 3, 5, 7) if (k * m0) % 8 == m1]; assert len(h) == 1
        h = h[0]; s = h - 1
        assert n1 == ((n0 + s) % 8 if h in (1, 5) else (-n0 + s) % 8)
        A[m0] += 1; A[n0] += 1; B[h] += 1; B[s] += 1
    return A, B


def f(w, x, parity=None):
    return sum(c * math.cos(math.radians(k * x)) for k, c in w.items() if parity is None or k % 2 == parity)


def panel(ax, w, parity, color, title, fs, ylim):
    xs = [i * 0.25 - 180 for i in range(1441)]
    for k, c in w.items():
        if parity is None or k % 2 == parity:
            ax.plot(xs, [c * math.cos(math.radians(k * x)) for x in xs], color=EDGE, lw=1.0, zorder=1)
    ax.plot(xs, [f(w, x, parity) for x in xs], color=color, lw=2.4, zorder=3)
    for j in range(-4, 5):
        ax.plot([45 * j], [f(w, 45 * j, parity)], "o", ms=7, color=color, mec="white", mew=1.8, zorder=4)
    ax.axhline(0, color=EDGE, lw=0.8, zorder=0)
    ax.set_xlim(-180, 180); ax.set_ylim(*ylim); ax.set_xticks([-180, -90, 0, 90, 180])
    ax.tick_params(labelsize=fs - 2, colors=INK2, length=3)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(EDGE)
    ax.set_title(title, fontsize=fs, color=INK, loc="left")


def draw(A, B, portrait):
    fs = 13 if portrait else 12
    cols = [(0, BLUE, "even only", (-65, 70)), (1, RED, "odd only", (-65, 70)), (None, INK, "even + odd", (-45, 125))]
    rows = [(A, "reading A: order of the phase of the pair (Tri not used)"), (B, "reading B: multiplier of the phase under one Tri")]
    if portrait:
        fig, axs = plt.subplots(6, 1, figsize=(7.5, 21)); axs = [axs[0:3], axs[3:6]]
    else:
        fig, axs = plt.subplots(2, 3, figsize=(17, 9))
    for (w, rname), axrow in zip(rows, axs):
        for (par, col, cname, ylim), ax in zip(cols, axrow):
            ws = ", ".join(str(c) for k, c in sorted(w.items()) if par is None or k % 2 == par)
            panel(ax, w, par, col, f"{rname}\n{cname}; weights {ws}", fs, ylim)
    for ax in (axs[1] if not portrait else [axs[1][2]]):
        ax.set_xlabel("x (degrees; drawing variable, not a quantity of the system)", fontsize=fs - 1, color=INK2)
    fig.suptitle("Tri on 2×2×2, the period-2 array: linear sum of the harmonics of the 56 ordered pairs of cells, made by two readings.\n"
                 "The weights agree number by number, so the two readings give the same curve (difference 0 at every x)" if not portrait else
                 "Tri on 2×2×2, the period-2 array:\nlinear sum of the harmonics of the 56 ordered pairs,\nmade by two readings. Same weights, same curve",
                 fontsize=fs + 2, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93 if not portrait else 0.95))
    suf = "_portrait_for_phone" if portrait else ""
    fig.savefig(str(OUT) + suf + ".png", dpi=150); fig.savefig(str(OUT) + suf + ".svg"); plt.close(fig)


def main():
    t0 = time.time(); txt = []
    for with_self in (False, True):
        A, B = weights(with_self)
        txt += [f"ordered pairs counted: {sum(A.values()) // 2} ({'including' if with_self else 'excluding'} each cell with itself)",
                "   reading A (order m, n of the phase of the pair), weights for numbers 0..7: " + str([A[k] for k in range(8)]),
                "   reading B (multiplier h under one Tri, shift s = h - 1), weights for 0..7:  " + str([B[k] for k in range(8)]),
                "   weights equal number by number: " + str(A == B),
                "   linear sum on the lattice points x = 45 deg * j, j = 0..7:",
                "      A: " + str([round(f(A, 45 * j), 9) for j in range(8)]),
                "      B: " + str([round(f(B, 45 * j), 9) for j in range(8)]),
                "   max |A(x) - B(x)| over x = -180..180 in steps of 0.25 deg: " + repr(max(abs(f(A, i * 0.25 - 180) - f(B, i * 0.25 - 180)) for i in range(1441))), ""]
        if not with_self:
            draw(A, B, False); draw(A, B, True)
    txt += ["figure drawn with the 56 ordered pairs (each cell with itself excluded).",
            "program sha256: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
            "source sha256:  " + hashlib.sha256(SRC.read_bytes()).hexdigest(),
            time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n"); print("\n".join(txt))


if __name__ == "__main__":
    main()
