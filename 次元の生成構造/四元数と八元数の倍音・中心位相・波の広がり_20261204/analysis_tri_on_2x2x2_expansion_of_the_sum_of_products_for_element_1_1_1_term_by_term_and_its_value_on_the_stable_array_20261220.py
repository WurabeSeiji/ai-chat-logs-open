#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：2×2×2 の Tri の積和を、要素 (1,1,1) について 1 項ずつ展開して書く。2026-12-20

式: Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk。添字は 1, 2。i = j = k = 1 で p, q, r の 8 通りを全部書く。
  同じ項をまとめた形と、安定な配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1)（添字 4x+2y+z、T_(x+1)(y+1)(z+1)）での各項の値も出す。24 個の因子の中に各マスが何回現れるかも数える。配列 1 に Tri を 1 回・2 回掛けた 8 要素も出す。各マスを 1/2 にした配列に Tri を 4 回まで掛けた結果も出す（厳密な有理数）。
  割り算も乱数も使わない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import itertools, pathlib
import sympy as sp
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
T = {c: sp.Symbol("T" + "".join(map(str, c))) for c in itertools.product((1, 2), repeat=3)}
ARRAY1 = dict(zip(itertools.product((1, 2), repeat=3), (1, 1, 1, -1, -1, -1, 1, -1)))


def main():
    i = j = k = 1
    txt, total = ["Tri(T)_111 = sum over p, q, r of T_1pq T_q1r T_rp1", "", " p q r   term                 value on array 1"], 0
    for p, q, r in itertools.product((1, 2), repeat=3):
        cells = ((i, p, q), (q, j, r), (r, p, k))
        term = sp.Mul(*[T[c] for c in cells], evaluate=False)
        val = ARRAY1[cells[0]] * ARRAY1[cells[1]] * ARRAY1[cells[2]]
        total += T[cells[0]] * T[cells[1]] * T[cells[2]]
        txt.append(f" {p} {q} {r}   " + " ".join(str(T[c]) for c in cells) + f"       {val:+d}")
    txt += ["", "collected: " + str(sp.expand(total)), "",
            "value on array 1: " + str(sp.expand(total).subs({T[c]: v for c, v in ARRAY1.items()})) + "   (T111 of array 1 = +1)",
            "cells that do not appear: " + ", ".join(str(T[c]) for c in T if not sp.expand(total).has(T[c]))]
    txt += ["", "how many times each cell appears among the 24 factors (shared = number of indices equal to those of (1,1,1)):"]
    count = {c: 0 for c in T}
    for p, q, r in itertools.product((1, 2), repeat=3):
        for c in ((i, p, q), (q, j, r), (r, p, k)):
            count[c] += 1
    for c in T:
        txt.append(f"   {T[c]}: {count[c]} times   shared {sum(1 for a in c if a == 1)}   as factor 1 (first index 1): {int(c[0] == 1) * 2}, factor 2 (second index 1): {int(c[1] == 1) * 2}, factor 3 (third index 1): {int(c[2] == 1) * 2}")
    def tri_num(a):
        return {(x, y, z): sum(a[(x, u, v)] * a[(v, y, w)] * a[(w, u, z)] for u, v, w in itertools.product((1, 2), repeat=3)) for x, y, z in a}
    a1 = tri_num(ARRAY1); a2 = tri_num(a1)
    txt += ["", "all 8 elements on array 1 (order T111, T112, T121, T122, T211, T212, T221, T222):",
            "   array 1:            " + str(list(ARRAY1.values())),
            "   Tri(array 1):       " + str(list(a1.values())),
            "   Tri(Tri(array 1)):  " + str(list(a2.values())),
            "   Tri(array 1) is a multiple of array 1: " + str(len({a1[c] * ARRAY1[c] for c in ARRAY1}) == 1),
            "   Tri(Tri(array 1)) is a multiple of array 1: " + str(len({a2[c] * ARRAY1[c] for c in ARRAY1}) == 1) + "   factor " + str(sorted({a2[c] * ARRAY1[c] for c in ARRAY1}))]
    half = {c: sp.Rational(v, 2) for c, v in ARRAY1.items()}        # 配列 1 の各マスを 1/2 にした配列（厳密な有理数）
    h = [half]
    for _ in range(4):
        h.append(tri_num(h[-1]))
    txt += ["", "array 1 with every cell halved (exact rationals), Tri applied 0 to 4 times:"]
    txt += [f"   Tri^{n}: " + "  ".join(f"{str(v):>4s}" for v in a.values()) for n, a in enumerate(h)]
    txt += ["   Tri^2 equals the start exactly: " + str(h[2] == h[0]) + "   Tri^4 equals the start exactly: " + str(h[4] == h[0]),
            "   sum of squares of the 8 cells at each step: " + str([sum(v * v for v in a.values()) for a in h])]
    OUT.write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
