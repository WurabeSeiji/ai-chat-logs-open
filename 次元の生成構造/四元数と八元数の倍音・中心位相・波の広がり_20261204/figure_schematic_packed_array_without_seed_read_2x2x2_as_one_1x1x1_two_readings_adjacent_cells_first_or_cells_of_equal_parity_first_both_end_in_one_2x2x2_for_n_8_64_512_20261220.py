#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""説明図：種なしのギチギチの配列を「2×2×2 を 1 つの 1×1×1 と読む」繰り返しで読む。2 つの読み方（隣り合うマスを先にまとめる／偶数番・奇数番が同じマスを先にまとめる）。2026-12-20

描くもの: 8×8×8 の配列の、第 1 添字が偶数番の 1 枚（第 2・第 3 添字の 8×8）。符号は配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1)（添字 4x+2y+z）を各添字の偶奇で引いたもの。
  上段: 隣り合う 2×2 をまとめる → 4×4（全部同じ塊）→ 2×2 → 1。下段: 偶奇が同じマスをまとめる → 2×2（配列 1 の 1 枚）。
  式 Tri(B ⊗ A) = Tri(B) ⊗ Tri(A) は Tri の和が外側と内側の添字に分かれることの書き換え。N = 8, 64, 512 は半分にする回数 3, 6, 9。
これは読み方を示す説明図で、測った値は入っていない（符号の並びだけを式から作る）。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import itertools
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

SIGN = dict(zip(itertools.product(range(2), repeat=3), (1, 1, 1, -1, -1, -1, 1, -1)))
PLUS, MINUS, SAME = "#9ec9e2", "#f2b48c", "#e4e4e4"


def grid(ax, x0, y0, size, n, colour, labels=None, lw=0.8):
    c = size / n
    for r in range(n):
        for q in range(n):
            ax.add_patch(Rectangle((x0 + q * c, y0 + (n - 1 - r) * c), c, c, fc=colour(r, q), ec="white", lw=lw))
            if labels: ax.text(x0 + (q + 0.5) * c, y0 + (n - 0.5 - r) * c, labels(r, q), ha="center", va="center", fontsize=labels.fs, color=C.INK)
    ax.add_patch(Rectangle((x0, y0), size, size, fc="none", ec=C.INK2, lw=1.0))


def arrow(ax, a, b, text, fs, dy=0.22):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=14, color=C.INK2, lw=1.3))
    ax.text((a[0] + b[0]) / 2, (a[1] + b[1]) / 2 + dy, text, ha="center", va="bottom", fontsize=fs - 2, color=C.INK2)


def draw(portrait):
    fs = 12 if portrait else 12
    fig, ax = plt.subplots(figsize=(7.5, 11.5) if portrait else (15, 8.6)); C.blank(ax); ax.set_aspect("equal")
    pm = lambda r, q: PLUS if SIGN[(0, r % 2, q % 2)] > 0 else MINUS
    def lab(fsz):
        f = lambda r, q: "+" if SIGN[(0, r % 2, q % 2)] > 0 else "−"
        f.fs = fsz; return f
    A = lambda fsz: (lambda g: (setattr(g, "fs", fsz), g)[1])(lambda r, q: "A")
    if not portrait:
        ax.set_xlim(0, 15); ax.set_ylim(0, 8.3); y1, y2 = 4.9, 0.9
        ax.text(0.2, 8.0, "reading 1: put adjacent cells together first", fontsize=fs, color=C.INK)
        grid(ax, 0.3, y1, 2.8, 8, pm, lab(fs - 4)); arrow(ax, (3.3, y1 + 1.4), (4.7, y1 + 1.4), "each 2×2×2 block\nis the array A", fs)
        grid(ax, 4.9, y1 + 0.3, 2.2, 4, lambda r, q: SAME, A(fs - 2)); arrow(ax, (7.3, y1 + 1.4), (8.7, y1 + 1.4), "all blocks equal:\nread 2×2×2 as 1", fs)
        grid(ax, 8.9, y1 + 0.6, 1.6, 2, lambda r, q: SAME, A(fs)); arrow(ax, (10.7, y1 + 1.4), (12.1, y1 + 1.4), "again", fs)
        grid(ax, 12.3, y1 + 0.9, 1.0, 1, lambda r, q: SAME, A(fs + 2))
        ax.text(0.2, 4.0, "reading 2: put the cells of equal parity together first", fontsize=fs, color=C.INK)
        grid(ax, 0.3, y2, 2.8, 8, pm, lab(fs - 4)); arrow(ax, (3.3, y2 + 1.4), (5.9, y2 + 1.4), "the 64 cells of equal parity\nhave the same value:\nread them as one cell", fs)
        grid(ax, 6.1, y2 + 0.5, 1.8, 2, pm, lab(fs + 4))
        ax.text(8.4, y2 + 2.3, "The whole array is one 2×2×2 array A.", fontsize=fs, color=C.INK, va="top")
        ax.text(8.4, y2 + 1.75, "Which digit of the index is called outer is not written\nin the state: the two readings cannot be told apart.", fontsize=fs - 1, color=C.INK2, va="top")
        ax.text(8.4, y2 + 0.75, "Tri(B ⊗ A) = Tri(B) ⊗ Tri(A):  Tri does not mix the levels.\nN = 8, 64, 512: 3, 6, 9 halvings, always the same 2×2×2.", fontsize=fs - 1, color=C.INK2, va="top")
    else:
        ax.set_xlim(0, 7.5); ax.set_ylim(0, 11.2)
        ax.text(0.1, 10.9, "reading 1: adjacent cells first", fontsize=fs, color=C.INK)
        grid(ax, 0.2, 7.8, 2.6, 8, pm, lab(fs - 5)); arrow(ax, (2.9, 9.1), (3.6, 9.1), "", fs)
        grid(ax, 3.7, 8.2, 1.8, 4, lambda r, q: SAME, A(fs - 3)); arrow(ax, (5.6, 9.1), (6.1, 9.1), "", fs)
        grid(ax, 6.2, 8.6, 1.0, 2, lambda r, q: SAME, A(fs - 2))
        ax.text(0.2, 7.5, "each 2×2×2 block is the array A; all blocks are equal,\nso 2×2×2 is read as one cell, again and again", fontsize=fs - 2, color=C.INK2, va="top")
        ax.text(0.1, 6.2, "reading 2: cells of equal parity first", fontsize=fs, color=C.INK)
        grid(ax, 0.2, 3.1, 2.6, 8, pm, lab(fs - 5)); arrow(ax, (2.9, 4.4), (4.3, 4.4), "", fs)
        grid(ax, 4.5, 3.5, 1.8, 2, pm, lab(fs + 4))
        ax.text(0.2, 2.8, "the 64 cells of equal parity have the same value:\nthe whole array is one 2×2×2 array A", fontsize=fs - 2, color=C.INK2, va="top")
        ax.text(0.2, 1.7, "The two readings cannot be told apart.\nTri(B ⊗ A) = Tri(B) ⊗ Tri(A): Tri does not mix the levels.\nN = 8, 64, 512: 3, 6, 9 halvings, always the same 2×2×2.", fontsize=fs - 2, color=C.INK2, va="top")
    fig.suptitle("Packed array without seed: read 2×2×2 as one 1×1×1 (one slice of 8×8×8 shown; + and − are the signs of the cells)" if not portrait else
                 "Packed array without seed:\nread 2×2×2 as one 1×1×1", fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95)); return fig


C.save_both(__file__, draw, ["schematic; no measured values. signs of the slice (first index even), rows = second index 0..7, columns = third index 0..7:"] +
            ["   " + " ".join("+" if SIGN[(0, r % 2, q % 2)] > 0 else "-" for q in range(8)) for r in range(8)])
