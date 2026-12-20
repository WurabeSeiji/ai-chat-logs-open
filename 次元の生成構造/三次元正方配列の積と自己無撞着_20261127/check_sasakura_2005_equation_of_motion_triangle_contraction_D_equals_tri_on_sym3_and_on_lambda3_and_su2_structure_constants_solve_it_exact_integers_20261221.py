#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
2.5 節 (c)（v1.5 で足した段落）に書く対応を確かめる。乱数は使わない。整数の厳密計算。

Sasakura (arXiv:hep-th/0506192) の式 (4.6) の三角形の縮約
    D_abc = C_ail C_bki' C_cl'k' g^{ii'} g^{ll'} g^{kk'}
は、g = delta のとき D(C)_abc = sum C_ail C_bki C_clk である。同論文の運動方程式は
式 (4.8)  C_abc - g D_abc = 0  である。

(1) D(C) と Tri(T)_ijk = sum T_ipq T_qjr T_rpk を、全対称・対称性なし・全反対称の整数のテンソル
    （N = 3, 4, 5。v1.4 の確認プログラムと同じ作り方）で比べる。
(2) su(2) の構造定数 eps_ijk（N = 3）で D(eps) と Tri(eps) を求め、式 (4.8) の形の式
    eps - g D(eps) = 0 が成り立つ g を出す。

出力: results/<このファイル名>.txt
"""
import itertools
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
OUT = BASE / "results" / (Path(__file__).stem + ".txt")
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def sasakura_D(C):
    return np.einsum("ail,bki,clk->abc", C, C, C)


def mx(A):
    return max(abs(int(x)) for x in A.ravel())


say("(1) Tri and the triangle contraction D(C)_abc = C_ail C_bki C_clk of Sasakura (2005), Eq. (4.6) with g = delta: exact integers")
for N in (3, 4, 5):
    G = np.zeros((N, N, N), dtype=object)
    for i, j, k in itertools.product(range(N), repeat=3):
        G[i, j, k] = int((i + 1) * (j + 2) ** 2 + 3 * (k + 1) * (i + 2) - 5 * j * k + (i * j * k) % 7 - 4)
    perms = list(itertools.permutations(range(3)))
    sym = sum(np.transpose(G, p) for p in perms)
    sgn = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
    alt = sum(sgn[p] * np.transpose(G, p) for p in perms)
    for name, T in (("totally symmetric", sym), ("generic (no symmetry)", G), ("totally antisymmetric", alt)):
        a, b = tri(T), sasakura_D(T)
        say("  N=%d  %-24s max|Tri|=%-14d max|Tri-D|=%-14d max|Tri+D|=%d" % (N, name, mx(a), mx(a - b), mx(a + b)))
say()

say("(2) su(2) structure constants eps_ijk (N = 3)")
eps = np.zeros((3, 3, 3), dtype=object)
for i, j, k in itertools.product(range(3), repeat=3):
    eps[i, j, k] = int((i - j) * (j - k) * (k - i) // 2)
a, b = tri(eps), sasakura_D(eps)
say("  max|Tri(eps) - (+1) eps| = %d,  max|Tri(eps) - (-1) eps| = %d" % (mx(a - eps), mx(a + eps)))
say("  max|D(eps)   - (+1) eps| = %d,  max|D(eps)   - (-1) eps| = %d" % (mx(b - eps), mx(b + eps)))
for g in (1, -1):
    say("  eps - g D(eps) with g = %+d : max|.| = %d" % (g, mx(eps - g * b)))

OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
