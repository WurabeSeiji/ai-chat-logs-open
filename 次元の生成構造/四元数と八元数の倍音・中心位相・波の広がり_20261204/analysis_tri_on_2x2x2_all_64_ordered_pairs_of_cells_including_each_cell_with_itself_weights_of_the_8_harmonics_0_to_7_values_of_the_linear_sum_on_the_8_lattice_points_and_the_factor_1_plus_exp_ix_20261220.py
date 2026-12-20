#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：2×2×2 の向きつきの対を、自分自身との対 (a, a) も含めた 64 通りで数え、0〜7 次の 8 本の倍音の重みと、線形和の 8 格子点での値を出す。2026-12-20

状態: 配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1) の各マスを 1/2 にした周期 2 の配列（種なし）。式: Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk。
倍音の番号 = 対 (a, b) の位相が 45° の何倍かという整数。
  奇数側: そのままの読み方 a + i b の位相 m。偶数側: 双対な読み方 (a+b) + i(b−a) の位相 n（(a + i b)(1 − i) と同じ。割り算なし）。
数え方 2 通り: (A) 違う 2 マスの対だけ 56 通り、(B) 自分自身との対も含めた 64 通り。
出すもの:
  1. 位相ごとの対の数（重み w_k、k = 0〜7）。符号の組 (+,+), (−,+), (−,−), (+,−) ごとの数も出す。
  2. 線形和 S(x) = Σ_k w_k cos(k x) の、8 格子点 x = 45°×j での値（描くための変数 x での足し合わせ。Tri の演算ではない）。
     値は cos(45°×整数) を 0, ±1, ±√2/2 の厳密な形（sympy）で足して出す。
  3. 複素数の和 Z(x) = Σ_k w_k e^{ikx} が (1 + e^{ix})·Σ_{n 偶数} w_n e^{inx} に等しいか（w_n = w_{n+1} が全ての偶数 n で成り立つか）。
  4. Tri 1 回で位相に掛かる数 h を、自分自身との対についても出す。
乱数は使わない。正規化はしない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import itertools, pathlib
import sympy as sp
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
CELLS = list(itertools.product((1, 2), repeat=3))
A0 = dict(zip(CELLS, [sp.Rational(s, 2) for s in (1, 1, 1, -1, -1, -1, 1, -1)]))
TABLE = {(1, 0): 0, (1, 1): 1, (0, 1): 2, (-1, 1): 3, (-1, 0): 4, (-1, -1): 5, (0, -1): 6, (1, -1): 7}
name = lambda c: "T" + "".join(map(str, c))


def tri(a):
    return {(x, y, z): sum(a[(x, u, v)] * a[(v, y, w)] * a[(w, u, z)] for u, v, w in itertools.product((1, 2), repeat=3)) for x, y, z in a}


def phase(re, im):
    assert re == 0 or im == 0 or abs(re) == abs(im)
    return TABLE[(int(sp.sign(re)), int(sp.sign(im)))]


def main():
    s0 = A0; s1 = tri(s0); assert tri(s1) == s0
    F = [c for c in CELLS if s0[c] * s1[c] < 0]
    txt = ["state (order T111 ... T222): " + "  ".join(str(s0[c]) for c in CELLS),
           "number of + cells: " + str(sum(1 for c in CELLS if s0[c] > 0)) + "   number of - cells: " + str(sum(1 for c in CELLS if s0[c] < 0)), ""]
    x = sp.Symbol("x", real=True)
    for label, pairs in (("(A) 56 ordered pairs of two different cells", list(itertools.permutations(CELLS, 2))),
                         ("(B) 64 ordered pairs including each cell with itself", list(itertools.product(CELLS, repeat=2)))):
        w = {k: 0 for k in range(8)}; signs = {}
        for a, b in pairs:
            m, n = phase(s0[a], s0[b]), phase(s0[a] + s0[b], s0[b] - s0[a])
            assert n == (m - 1) % 8
            w[m] += 1; w[n] += 1
            key = ("+" if s0[a] > 0 else "-") + ("+" if s0[b] > 0 else "-"); signs[key] = signs.get(key, 0) + 1
        txt += [label, "   pairs by signs (real part, imaginary part): " + str(dict(sorted(signs.items()))),
                "   weights w_k, k = 0..7 (odd k: reading a + i b; even k: dual reading): " + str(w),
                "   all 8 weights equal: " + str(len(set(w.values())) == 1) + "   sum of even weights: " + str(sum(w[k] for k in (0, 2, 4, 6))) + "   sum of odd weights: " + str(sum(w[k] for k in (1, 3, 5, 7))),
                "   linear sum S(x) = sum_k w_k cos(k x) at the lattice points x = 45 degrees * j, j = 0..7 (exact):"]
        vals = [sp.nsimplify(sp.simplify(sum(w[k] * sp.cos(sp.pi * k * j / 4) for k in range(8)))) for j in range(8)]
        txt.append("      " + "  ".join(f"j={j}: {v}" for j, v in enumerate(vals)))
        txt.append("   number of lattice points where S is not 0: " + str(sum(1 for v in vals if v != 0)))
        Z = sum(w[k] * sp.exp(sp.I * k * x) for k in range(8)); G = (1 + sp.exp(sp.I * x)) * sum(w[n] * sp.exp(sp.I * n * x) for n in (0, 2, 4, 6))
        txt += ["   w_n = w_(n+1) for n = 0, 2, 4, 6: " + str(all(w[n] == w[n + 1] for n in (0, 2, 4, 6))),
                "   Z(x) = sum_k w_k exp(i k x) equals (1 + exp(i x)) * sum over even n of w_n exp(i n x): " + str(sp.simplify(sp.expand(Z - G)) == 0),
                "   Z at x = 180 degrees: " + str(sp.simplify(Z.subs(x, sp.pi))), ""]
    txt.append("each cell paired with itself (a, a): phase m (reading a + i a), dual phase n (reading 2a + 0i), before and after one Tri, multiplier h with m1 = h*m0 mod 8")
    for c in CELLS:
        m0, m1 = phase(s0[c], s0[c]), phase(s1[c], s1[c]); n0, n1 = phase(2 * s0[c], 0 * s0[c]), phase(2 * s1[c], 0 * s1[c])
        h = [k for k in (1, 3, 5, 7) if (k * m0) % 8 == m1][0]
        txt.append(f"   {name(c)} ({'F' if c in F else 'U'}): m {m0} -> {m1}   n {n0} -> {n1}   h = {h}")
    OUT.write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
