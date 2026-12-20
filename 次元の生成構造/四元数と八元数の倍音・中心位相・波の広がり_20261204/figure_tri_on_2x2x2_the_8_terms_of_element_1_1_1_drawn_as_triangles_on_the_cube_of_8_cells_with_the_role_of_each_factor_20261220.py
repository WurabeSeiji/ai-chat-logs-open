#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：2×2×2 の Tri の要素 (1,1,1) の 8 項を、8 マスの立方体の上の三角形として描く。2026-12-20

式: Tri(T)_111 = Σ_pqr T_1pq T_q1r T_rp1（添字は 1, 2）。項 (p, q, r) の 3 つの因子は
  因子 1 = マス (1, p, q)、因子 2 = マス (q, 1, r)、因子 3 = マス (r, p, 1)。この 3 マスを結んだ形を描く。
  3 マスが全部違えば三角形、2 マスが同じなら線分、3 マスとも同じなら点になる。
  マスの位置は添字そのまま（第 3 添字を右、第 2 添字を上、第 1 添字を奥に取った斜めの投影）。配置は絵のための約束で、距離や方向の意味は持たせていない。
  配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1)（添字 4x+2y+z、T_(x+1)(y+1)(z+1)）での各項の値も添える。
  数えるもの: 違う形の数（点・線分・三角形）、8 マスから 3 マスを選ぶ全部の組の数 56、(2,2,2) を除く 7 マスからの 35 との比較。
  項と数は全部このプログラムが式から作る。手で打った表は使わない。割り算も乱数も使わない。
出力: results/<このファイル名>.png / .svg（横長）、_portrait_for_phone.png / .svg（縦長）、.txt（項の一覧・数えた結果・実行記録）
使い方: python3 このファイル
"""
import hashlib, itertools, math, pathlib, time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
CELLS = list(itertools.product((1, 2), repeat=3))
ARRAY1 = dict(zip(CELLS, (1, 1, 1, -1, -1, -1, 1, -1)))
ROLE = [("factor 1: cell (1, p, q)", "#257de0"), ("factor 2: cell (q, 1, r)", "#f47230"), ("factor 3: cell (r, p, 1)", "#00b894")]
INK, INK2, EDGE, FILL = "#191919", "#666666", "#c8c8c8", "#8a8a8a"
DEPTH = (0.42, 0.26)


def xy(c):
    a, b, k = c
    return (k - 1) + (a - 1) * DEPTH[0], (b - 1) + (a - 1) * DEPTH[1]


def terms():
    out = []
    for p, q, r in itertools.product((1, 2), repeat=3):
        cells = ((1, p, q), (q, 1, r), (r, p, 1))
        out.append(((p, q, r), cells, ARRAY1[cells[0]] * ARRAY1[cells[1]] * ARRAY1[cells[2]]))
    return out


def panel(ax, pqr, cells, val, fs):
    for c1, c2 in itertools.combinations(CELLS, 2):
        if sum(a != b for a, b in zip(c1, c2)) == 1:
            ax.plot(*zip(xy(c1), xy(c2)), color=EDGE, lw=1.0, zorder=1)
    for c in CELLS:
        x, y = xy(c)
        ax.plot(x, y, "o", ms=4.5, color="white", mec=INK2, mew=1.0, zorder=2)
        ax.text(x + (0.07 if c[2] == 2 else -0.07), y + (0.09 if c[1] == 2 else -0.09), "".join(map(str, c)), fontsize=fs - 2.5, color=INK2,
                ha="left" if c[2] == 2 else "right", va="bottom" if c[1] == 2 else "top", zorder=6,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=0.6))
    distinct = sorted(set(cells))
    pts = [xy(c) for c in distinct]
    if len(distinct) == 3:
        ax.fill(*zip(*pts), color=FILL, alpha=0.30, lw=0, zorder=3)
        ax.plot(*zip(*(pts + [pts[0]])), color=INK, lw=2.0, zorder=4)
    elif len(distinct) == 2:
        ax.plot(*zip(*pts), color=INK, lw=2.0, zorder=4)
    seen = {}
    for n, c in enumerate(cells):                      # the same cell used by two or three factors: rings of growing size
        level = seen.get(c, 0)
        seen[c] = level + 1
        x, y = xy(c)
        ax.plot(x, y, "o", ms=9 + 7 * level, color=ROLE[n][1] if level == 0 else "none", mec="white" if level == 0 else ROLE[n][1],
                mew=2.0 if level == 0 else 2.6, zorder=5 - 0.1 * level)
    shape = {3: "triangle", 2: "segment", 1: "point"}[len(distinct)]
    ax.set_title(f"p q r = {pqr[0]} {pqr[1]} {pqr[2]}   ({shape})\n" + " · ".join("T" + "".join(map(str, c)) for c in cells) + f"   = {val:+d}",
                 fontsize=fs, color=INK, loc="left")
    ax.set_xlim(-0.42, 1 + DEPTH[0] + 0.42); ax.set_ylim(-0.36, 1 + DEPTH[1] + 0.30)
    ax.set_aspect("equal"); ax.axis("off")


def draw(ts, portrait, suffix, note):
    fs = 10.5 if not portrait else 11.5
    fig, axes = plt.subplots(*((4, 2) if portrait else (2, 4)), figsize=(7.4, 16.4) if portrait else (16.5, 8.6), dpi=200)
    for ax, (pqr, cells, val) in zip(axes.ravel(), ts):
        panel(ax, pqr, cells, val, fs)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=9, color=col, mec="white", mew=2, label=lab) for lab, col in ROLE]
    handles.append(plt.Line2D([], [], marker="o", ls="", ms=13, color="none", mec=INK2, mew=2.2, label="ring: the same cell used again by another factor"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.03 if portrait else 0.012, 0.972 if portrait else 0.925), ncol=1 if portrait else 4, frameon=False, fontsize=fs)
    fig.suptitle("Tri on 2×2×2: the 8 terms of element (1,1,1), each drawn on the cube of the 8 cells" if not portrait else "Tri on 2×2×2: the 8 terms of element (1,1,1)\non the cube of the 8 cells",
                 fontsize=fs + 2.5, color=INK, x=0.03 if portrait else 0.012, ha="left", y=0.992)
    fig.text(0.03 if portrait else 0.012, 0.008, ("\n" if portrait else "   ").join(note), fontsize=fs - 1, color=INK2, ha="left", va="bottom")
    fig.subplots_adjust(left=0.03, right=0.985, top=0.875 if portrait else 0.80, bottom=0.06 if portrait else 0.07, hspace=0.30 if portrait else 0.32, wspace=0.06)
    fig.savefig(str(OUT) + suffix + ".png"); fig.savefig(str(OUT) + suffix + ".svg")
    plt.close(fig)


def main():
    t0 = time.time()
    plt.rcParams.update({"font.size": 10, "svg.fonttype": "none"})
    ts = terms()
    shapes = {}
    for pqr, cells, val in ts:
        shapes.setdefault(tuple(sorted(set(cells))), []).append(pqr)
    tri = [s for s in shapes if len(s) == 3]
    n_all, n_without = math.comb(8, 3), math.comb(7, 3)
    used = sorted({c for s in shapes for c in s})
    note = [f"Distinct shapes: {sum(len(s) == 1 for s in shapes)} point, {sum(len(s) == 2 for s in shapes)} segment, {len(tri)} triangles (one of them comes from two terms).",
            f"All triangles on the 8 cells: {n_all}.  On the 7 cells other than (2,2,2): {n_without}.",
            "Cell labels are the indices; the drawing fixes no distance or direction."]
    draw(ts, False, "", note)
    draw(ts, True, "_portrait_for_phone", note)
    txt = ["Tri(T)_111 = sum over p, q, r of T_1pq T_q1r T_rp1  (2x2x2, indices 1, 2)", "", " p q r   factor 1  factor 2  factor 3   shape      value on array 1"]
    for pqr, cells, val in ts:
        d = len(set(cells))
        txt.append(f" {pqr[0]} {pqr[1]} {pqr[2]}   " + "  ".join(f"({c[0]},{c[1]},{c[2]}) " for c in cells) + f"  {('point', 'segment', 'triangle')[d - 1]:9s}  {val:+d}")
    txt += ["", "distinct shapes (set of cells: terms p q r):"] + [f"   {s}: {v}" for s, v in shapes.items()]
    txt += ["", f"distinct triangles: {len(tri)}   all triples of the 8 cells: {n_all}   triples of the 7 cells other than (2,2,2): {n_without}",
            f"cells used: {used}   not used: {[c for c in CELLS if c not in used]}"]
    tri_count = {}
    for s in tri:                                         # how the triangles sit: how many indices each pair of their cells shares
        key = tuple(sorted(sum(a == b for a, b in zip(c1, c2)) for c1, c2 in itertools.combinations(s, 2)))
        tri_count[key] = tri_count.get(key, 0) + 1
    all_count = {}
    for s in itertools.combinations(CELLS, 3):
        key = tuple(sorted(sum(a == b for a, b in zip(c1, c2)) for c1, c2 in itertools.combinations(s, 2)))
        all_count[key] = all_count.get(key, 0) + 1
    txt += ["", "triangles by the number of indices shared by each pair of their cells (sorted):",
            f"   among the {len(tri)} of Tri_111: {tri_count}", f"   among all {n_all}: {all_count}", "",
            f"script sha256: {hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()}", f"run: {time.strftime('%Y-%m-%d %H:%M:%S')}  elapsed {time.time() - t0:.1f} s",
            f"matplotlib {matplotlib.__version__}"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
