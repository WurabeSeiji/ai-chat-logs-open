#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：2×2×2 の 28 対を倍音として描く。Tri 1 回で位相に掛かる数 h = 1, 3, 5, 7 の波、完全ネットワーク、和と差で読む双対な読み方。2026-12-20

状態: 配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1) の各マスを 1/2 にした周期 2 の配列（添字 4x+2y+z、T_(x+1)(y+1)(z+1)）。
式: Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk（添字は 1, 2）。
読み方 1（そのまま）: 向きつきの対 (a, b) を a + i b と読む。位相は 45°×m、m は 1, 3, 5, 7（符号の組から決める）。
  Tri 1 回の後の位相 m' が m' ≡ h·m (mod 8) となる h を対ごとに出す。
読み方 2（双対、和と差）: 同じ対を (a + b) + i (b − a) と読む（= (a + i b)(1 − i)。割り算はしない）。位相は 45°×n、n は 0, 2, 4, 6。
  Tri 1 回での n の動きを、回転 n' = n + s と、鏡映 n' = −n + s のどちらで書けるかを対の種類ごとに出す。
マスの組: F = Tri 1 回で符号が変わるマス、U = 変わらないマス。
波の図: 横軸は Tri の前の位相 θ、灰色が cos θ、色が cos(hθ)。印は取りうる位相 θ = 45°×m（m = 1, 3, 5, 7）。
ネットワークの図のマスの位置は絵のための約束で、距離や方向の意味は持たせていない。
値は全部このプログラムが式から作る。手で打った表は使わない。乱数は使わない。
出力: results/<このファイル名>.png / .svg（横長）、_portrait_for_phone.png / .svg（縦長）、.txt（数えた結果・実行記録）
使い方: python3 このファイル
"""
import hashlib, itertools, math, pathlib, time
from fractions import Fraction
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
CELLS = list(itertools.product((1, 2), repeat=3))
A0 = dict(zip(CELLS, [Fraction(s, 2) for s in (1, 1, 1, -1, -1, -1, 1, -1)]))
COL = {1: "#0072B2", 3: "#D55E00", 5: "#009E73", 7: "#E69F00"}
INK, INK2, EDGE = "#191919", "#666666", "#c8c8c8"
name = lambda c: "T" + "".join(map(str, c))


def tri(a):
    return {(x, y, z): sum(a[(x, u, v)] * a[(v, y, w)] * a[(w, u, z)] for u, v, w in itertools.product((1, 2), repeat=3)) for x, y, z in a}


def phase(re, im):
    """位相を 45° 単位の整数で返す。re, im は 0 でも ±同じ大きさでもよい（どちらかの形しか現れないことを assert する）。"""
    s = lambda v: (v > 0) - (v < 0)
    table = {(1, 0): 0, (1, 1): 1, (0, 1): 2, (-1, 1): 3, (-1, 0): 4, (-1, -1): 5, (0, -1): 6, (1, -1): 7}
    assert re == 0 or im == 0 or abs(re) == abs(im)
    return table[(s(re), s(im))]


def compute():
    s0 = A0; s1 = tri(s0); s2 = tri(s1)
    assert s2 == s0
    F = [c for c in CELLS if s0[c] * s1[c] < 0]; U = [c for c in CELLS if c not in F]
    rows = []
    for a, b in itertools.permutations(CELLS, 2):
        m0, m1 = phase(s0[a], s0[b]), phase(s1[a], s1[b])
        h = [k for k in (1, 3, 5, 7) if (k * m0) % 8 == m1]; assert len(h) == 1
        n0, n1 = phase(s0[a] + s0[b], s0[b] - s0[a]), phase(s1[a] + s1[b], s1[b] - s1[a])
        assert n0 == (m0 - 1) % 8 and n1 == (m1 - 1) % 8
        kind = ("F" if a in F else "U") + "-" + ("F" if b in F else "U")
        rows.append(dict(a=a, b=b, kind=kind, m0=m0, m1=m1, h=h[0], n0=n0, n1=n1))
    return s0, s1, F, U, rows


def dual_rule(rows, kind):
    """双対な読み方での n の動き。回転 n' = n + s と鏡映 n' = −n + s のうち、その種類の対の全部に合うものを返す。"""
    rs = [r for r in rows if r["kind"] == kind]
    rot = [s for s in range(8) if all((r["n0"] + s) % 8 == r["n1"] for r in rs)]
    mir = [s for s in range(8) if all((-r["n0"] + s) % 8 == r["n1"] for r in rs)]
    return rot, mir


def wave(ax, h, title, fs):
    th = [i * 0.5 for i in range(721)]
    ax.plot(th, [math.cos(math.radians(t)) for t in th], color=EDGE, lw=2.0, zorder=1)
    ax.plot(th, [math.cos(math.radians(h * t)) for t in th], color=COL[h], lw=2.0, zorder=2)
    for m in (1, 3, 5, 7):
        t = 45 * m
        ax.plot([t], [math.cos(math.radians(h * t))], "o", ms=8, color=COL[h], mec="white", mew=2, zorder=3)
        ax.plot([t], [math.cos(math.radians(t))], "o", ms=6, color="#9a9a9a", mec="white", mew=1.5, zorder=3)
        ax.text(t, -1.42, f"{m}→{(h * m) % 8}", ha="center", va="center", fontsize=fs - 1, color=INK)
    ax.set_xlim(0, 360); ax.set_ylim(-1.65, 1.25); ax.set_xticks([0, 90, 180, 270, 360]); ax.set_yticks([-1, 0, 1])
    ax.tick_params(labelsize=fs - 2, colors=INK2, length=3)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(EDGE)
    ax.axhline(0, color=EDGE, lw=0.8, zorder=0)
    ax.set_title(title, fontsize=fs, color=INK, loc="left")
    ax.set_xlabel("phase θ before Tri (degrees);  below the curve: m → m' in units of 45°", fontsize=fs - 2, color=INK2)


def network(ax, s0, s1, F, U, rows, fs):
    pos = {c: (0.0, 3 - i) for i, c in enumerate(U)}; pos.update({c: (2.6, 3 - i) for i, c in enumerate(F)})
    hk = {r["kind"]: r["h"] for r in rows}
    for a, b in itertools.combinations(CELLS, 2):
        kind = ("F" if a in F else "U") + "-" + ("F" if b in F else "U")
        h = hk["F-U"] if kind in ("F-U", "U-F") else hk[kind]
        (x1, y1), (x2, y2) = pos[a], pos[b]
        if x1 == x2:      # 同じ組の中の辺は外側にふくらませる
            bend = (-1 if x1 == 0 else 1) * 0.22 * abs(y1 - y2) ** 1.3
            ys = [y1 + (y2 - y1) * t / 20 for t in range(21)]
            xs = [x1 + bend * math.sin(math.pi * t / 20) for t in range(21)]
            ax.plot(xs, ys, color=COL[h], lw=2.0, zorder=1)
        else:
            ax.plot([x1, x2], [y1, y2], color=COL[h], lw=1.4, alpha=0.9, zorder=1)
    sg = lambda v: "+" if v > 0 else "−"
    for c, (x, y) in pos.items():
        ax.plot([x], [y], "o", ms=15, color="white", mec=INK, mew=1.4, zorder=3)
        ax.text(x + (-1.05 if x == 0 else 1.05), y, f"{name(c)}  {sg(s0[c])}→{sg(s1[c])}", ha="right" if x == 0 else "left", va="center", fontsize=fs - 1, color=INK)
    ax.text(0.0, 3.75, "U: sign kept", ha="center", fontsize=fs, color=INK); ax.text(2.6, 3.75, "F: sign flips", ha="center", fontsize=fs, color=INK)
    ax.text(1.3, -0.95, "×1: 6 edges inside U      ×5: 6 edges inside F\n×3: 16 edges between (real part in F)", ha="center", va="center", fontsize=fs - 1, color=INK)
    ax.set_xlim(-2.6, 5.2); ax.set_ylim(-1.5, 4.2); ax.axis("off")
    ax.set_title("complete network of the 8 cells: 28 edges = 28 pairs", fontsize=fs, color=INK, loc="left")


def clock(ax, ticks, counts, arrows, title, sub, fs):
    t = [math.radians(i) for i in range(361)]
    ax.plot([math.cos(x) for x in t], [math.sin(x) for x in t], color=EDGE, lw=1.5)
    for m in range(8):
        x, y = math.cos(math.radians(45 * m)), math.sin(math.radians(45 * m))
        on = m in ticks
        ax.plot([x], [y], "o", ms=13 if on else 5, color=INK if on else EDGE, mec="white", mew=2, zorder=3)
        if on:
            ax.text(1.36 * x, 1.36 * y, f"{m}\n{counts[m]}", ha="center", va="center", fontsize=fs - 1, color=INK)
    for (m0, m1), h in arrows:
        if m0 == m1: continue
        p = (0.84 * math.cos(math.radians(45 * m0)), 0.84 * math.sin(math.radians(45 * m0)))
        q = (0.84 * math.cos(math.radians(45 * m1)), 0.84 * math.sin(math.radians(45 * m1)))
        ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="-|>", color=COL[h], lw=2.0, shrinkA=6, shrinkB=6, connectionstyle="arc3,rad=0.18"), zorder=2)
    ax.set_xlim(-1.75, 1.75); ax.set_ylim(-1.95, 1.85); ax.set_aspect("equal"); ax.axis("off")
    ax.text(0, 1.72, title, ha="center", va="center", fontsize=fs, color=INK)
    ax.text(0, -1.82, sub, ha="center", va="center", fontsize=fs - 1.5, color=INK2)


def draw(data, portrait, suffix):
    s0, s1, F, U, rows = data
    fs = 11.0 if not portrait else 11.5
    cnt = lambda kind: sum(1 for r in rows if r["kind"] == kind)
    titles = {1: f"×1 (blue): {cnt('U-U') // 2} pairs, both cells in U",
              3: f"×3 (red): {cnt('F-U')} pairs,\nreal part in F, imaginary part in U",
              5: f"×5 (green): {cnt('F-F') // 2} pairs, both cells in F",
              7: f"×7 = ×(−1) (yellow): the same {cnt('U-F')} pairs,\nreal and imaginary parts exchanged"}
    if portrait:
        fig = plt.figure(figsize=(7.6, 25.5), dpi=200); gs = gridspec.GridSpec(7, 1, figure=fig, height_ratios=[1, 1, 1, 1, 1.9, 1.9, 1.9], hspace=0.62)
        wax = [fig.add_subplot(gs[i, 0]) for i in range(4)]; nax, c1, c2 = (fig.add_subplot(gs[i, 0]) for i in (4, 5, 6))
    else:
        fig = plt.figure(figsize=(18.5, 10.6), dpi=200); gs = gridspec.GridSpec(2, 12, figure=fig, height_ratios=[1, 1.75], hspace=0.50, wspace=1.4)
        wax = [fig.add_subplot(gs[0, 3 * i:3 * i + 3]) for i in range(4)]
        nax, c1, c2 = fig.add_subplot(gs[1, 0:5]), fig.add_subplot(gs[1, 5:8]), fig.add_subplot(gs[1, 8:12])
    for ax, h in zip(wax, (1, 3, 5, 7)):
        wave(ax, h, titles[h], fs - (0.5 if not portrait else 0))
    network(nax, s0, s1, F, U, rows, fs)
    m_count = {m: sum(1 for r in rows if r["m0"] == m) for m in (1, 3, 5, 7)}
    n_count = {n: sum(1 for r in rows if r["n0"] == n) for n in (0, 2, 4, 6)}
    a1 = sorted({((r["m0"], r["m1"]), r["h"]) for r in rows if r["kind"] == "F-U"})
    a2 = sorted({((r["n0"], r["n1"]), r["h"]) for r in rows if r["kind"] == "F-U"})
    clock(c1, (1, 3, 5, 7), m_count, a1, "reading a + i b: odd phases", "number at each point: phase m, ordered pairs\narrows: the ×3 pairs under one Tri, m → 3m", fs)
    rot, mir = dual_rule(rows, "F-U")
    clock(c2, (0, 2, 4, 6), n_count, a2, "dual reading (a+b) + i (b−a): even phases", f"arrows: the same pairs under one Tri\nn → −n + {mir[0]} (mirror, then +{mir[0] * 45}°); also n → 3n + 2", fs)
    fig.suptitle("Tri on 2×2×2, the period-2 array: the 28 pairs of cells read as complex numbers.\nOne application of Tri multiplies the phase of each pair by 1, 3, 5 or 7" if not portrait else
                 "Tri on 2×2×2, the period-2 array:\nthe 28 pairs of cells read as complex numbers.\nOne Tri multiplies the phase by 1, 3, 5 or 7",
                 fontsize=fs + 2.5, color=INK, x=0.04 if portrait else 0.02, ha="left", y=0.995 if portrait else 0.99)
    fig.subplots_adjust(left=0.09 if portrait else 0.035, right=0.97 if portrait else 0.985, top=0.945 if portrait else 0.875, bottom=0.02 if portrait else 0.03)
    fig.savefig(str(OUT) + suffix + ".png"); fig.savefig(str(OUT) + suffix + ".svg")
    plt.close(fig)


def main():
    t0 = time.time()
    data = compute(); s0, s1, F, U, rows = data
    txt = ["cells F (sign flips under one Tri): " + " ".join(map(name, F)), "cells U (sign kept): " + " ".join(map(name, U)), "",
           "ordered pairs by kind (real part - imaginary part): number, multiplier h of the phase m (reading a + i b),",
           "   and in the dual reading (a+b) + i(b-a): rotations n' = n + s that fit all pairs of the kind, mirrors n' = -n + s that fit"]
    for kind in ("U-U", "F-F", "F-U", "U-F"):
        rs = [r for r in rows if r["kind"] == kind]; rot, mir = dual_rule(rows, kind)
        txt.append(f"   {kind}: {len(rs)} ordered pairs   h = {sorted({r['h'] for r in rs})}   m0 -> m1: {sorted({(r['m0'], r['m1']) for r in rs})}   "
                   f"n0 -> n1: {sorted({(r['n0'], r['n1']) for r in rs})}   rotation s = {rot}   mirror s = {mir}")
    txt += ["", "ordered pairs at each phase, reading a + i b (m): " + str({m: sum(1 for r in rows if r['m0'] == m) for m in range(8)}),
            "ordered pairs at each phase, dual reading (n):     " + str({n: sum(1 for r in rows if r['n0'] == n) for n in range(8)}),
            "in the dual reading one of the two parts is zero for every pair: " + str(all(r['n0'] % 2 == 0 and r['n1'] % 2 == 0 for r in rows)),
            "n = m - 1 (mod 8) for every pair, before and after Tri: True (asserted)"]
    draw(data, False, ""); draw(data, True, "_portrait_for_phone")
    txt += ["", "program: " + pathlib.Path(__file__).name, "sha256 of the program: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
            "run: " + time.strftime("%Y-%m-%d %H:%M:%S") + f"   {time.time() - t0:.1f} s",
            "outputs: " + ", ".join(OUT.name + e for e in (".png", ".svg", "_portrait_for_phone.png", "_portrait_for_phone.svg"))]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
