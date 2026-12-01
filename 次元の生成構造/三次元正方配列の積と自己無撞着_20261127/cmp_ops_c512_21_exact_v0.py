#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
候補 3：速報 E 式 (6) の中心多様体の 3 次係数 c = 512/21 を、浮動小数を使わない厳密計算で導く。

手順（すべて sympy の厳密な有理数と √7, √42 の代数で行う。乱数・数値微分・反復なし）
 1. 八元数の積表 O_ijk を整数で作る（既存 cd_table と同じ表。整数に直して照合する）。
 2. V5 の基底 B0..B4（速報 E 式 (4)）を厳密に作り、一般の点 x = Σ x_a B_a に対して
    行列サンドイッチ表示 Tri(T)_j = Σ_p M_p M_j M_p（M_j = T[:, j, :]）で Tri を計算し、
    V5 上の 3 次写像の係数 C[a,b,c→d] を厳密に得る。
 3. F(x) = Tri(x)/|Tri(x)| は正の倍に関して 0 次なので、方向だけを追えばよい。
    直線 L（x1 = x2 = −x3）を含む 3 次元部分空間で、x_O（|x_O| = 1）を中心とする
    グノモン座標 (a, b)：z = x_O + a e_a + b e_b（e_a, e_b は x_O に直交する正規直交基底）
    を取り、F² を a' = <P, e_a>/<P, x_O>, b' = <P, e_b>/<P, x_O>（P = Tri(Tri(z))）で表す。
 4. 原点での線形部分の固有値 1, 1/9 と固有ベクトル（中立方向 v は単位長）で座標 (u, w) に直し、
    3 次までのテイラー係数から中心多様体 w = h2 u² + … と縮約写像 u' = u − c u³ + … を求める。
    グノモン座標と球面上の弧長は 3 次で異なる（δ = arctan u）が、乗数 1 の写像の最初の非線形係数は
    線形部分を保つ座標変換で変わらない（2 次の係数が 0 のとき、3 次の係数は不変）。
"""
import itertools
import sys

import sympy as sp

from bm_product_algebra_tables_v0 import make_mult_table

OUT = "results/cmp_ops_c512_21_exact_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def octonion_table():
    t = make_mult_table(8)
    O = [[[0] * 8 for _ in range(8)] for _ in range(8)]
    for i, j, k in itertools.product(range(8), repeat=3):
        v = float(t[i][j][k])
        assert v in (-1.0, 0.0, 1.0)
        O[i][j][k] = int(v)
    return O


def v5_basis(O):
    s7, s42 = sp.sqrt(7), sp.sqrt(42)
    B = []
    b0 = {(0, 0, 0): sp.Integer(1)}
    b1 = {(0, a, a): 1 / s7 for a in range(1, 8)}
    b2 = {(a, 0, a): 1 / s7 for a in range(1, 8)}
    b3 = {(a, a, 0): 1 / s7 for a in range(1, 8)}
    b4 = {}
    for a, b, c in itertools.permutations(range(1, 8), 3):
        if O[a][b][c] != 0:
            b4[(a, b, c)] = sp.Integer(O[a][b][c]) / s42
    assert len(b4) == 42  # |φ|² = 42
    return [b0, b1, b2, b3, b4]


def tri_sandwich(T):
    """T は (i,j,k) -> 値 の辞書。行列 M_j = T[:, j, :] を作り Σ_p M_p M_j M_p を返す。"""
    M = [sp.zeros(8, 8) for _ in range(8)]
    for (i, j, k), v in T.items():
        M[j][i, k] += v
    return [sp.expand(sum((M[p] * M[j] * M[p] for p in range(8)), sp.zeros(8, 8))) for j in range(8)]


def main():
    O = octonion_table()
    B = v5_basis(O)
    x = sp.symbols("x0:5")
    T = {}
    for a in range(5):
        for key, v in B[a].items():
            T[key] = T.get(key, 0) + x[a] * v
    R = tri_sandwich(T)  # R[j][i,k] = Tri(T)_{ijk}

    # V5 の外の成分がないこと（G2 不変性の確認）と、V5 への係数
    img = [sp.Integer(0)] * 5
    for d in range(5):
        img[d] = sp.expand(sum(R[j][i, k] * v for (i, j, k), v in B[d].items()))
    resid = 0
    for i, j, k in itertools.product(range(8), repeat=3):
        val = sum(img[d] * B[d].get((i, j, k), 0) for d in range(5))
        diff = sp.expand(R[j][i, k] - val)
        if diff != 0:
            resid += 1
    log("1. Tri on V5 via the sandwich form Σ_p M_p M_j M_p (exact)")
    log(f"   components of Tri(V5) outside V5 that are not identically zero: {resid}")
    nz = 0
    for d in range(5):
        poly = sp.Poly(img[d], *x)
        for mon, co in poly.terms():
            nz += 1
            log(f"   x{d}' ∋ {sp.nsimplify(co)} · " + "·".join(f"x{i}^{e}" if e > 1 else f"x{i}"
                                                         for i, e in enumerate(mon) if e))
    log(f"   number of nonzero monomial terms: {nz}")
    tri5 = sp.Lambda(x, sp.Matrix(img))

    s7, s42 = sp.sqrt(7), sp.sqrt(42)
    xO = sp.Matrix([sp.Rational(1, 8), s7 / 8, s7 / 8, -s7 / 8, s42 / 8])
    log(f"   |x_O|² = {sp.simplify(xO.dot(xO))}")
    t1 = tri5(*xO)
    t2 = sp.simplify(tri5(*t1))
    kappa = sp.simplify(t2.dot(xO))
    log(f"   Tri(Tri(x_O)) = κ x_O with κ = {kappa};  residual = "
        f"{sp.simplify(t2 - kappa * xO).T}")
    cosO = sp.simplify(t1.dot(xO) / sp.sqrt(t1.dot(t1)))
    log(f"   cos(x_O, Tri(x_O)) = {cosO}")

    # 直線 L を含む 3 次元部分空間 W = span{E0, E1, E4}、E1 = (0,1,1,-1,0)/√3
    E0 = sp.Matrix([1, 0, 0, 0, 0])
    E1 = sp.Matrix([0, 1, 1, -1, 0]) / sp.sqrt(3)
    E4 = sp.Matrix([0, 0, 0, 0, 1])
    # x_O に直交する W 内の正規直交基底 e_a, e_b（グラム＝シュミット）
    ea = E0 - xO.dot(E0) * xO
    ea = sp.simplify(ea / sp.sqrt(ea.dot(ea)))
    eb = E4 - xO.dot(E4) * xO - ea.dot(E4) * ea
    eb = sp.simplify(eb / sp.sqrt(eb.dot(eb)))
    for vv in (ea, eb):
        assert sp.simplify(vv.dot(xO)) == 0
        assert sp.simplify(vv - (vv.dot(E0) * E0 + vv.dot(E1) * E1 + vv.dot(E4) * E4)) == sp.zeros(5, 1)
    assert sp.simplify(ea.dot(eb)) == 0

    a, b, eps = sp.symbols("a b epsilon")
    z = xO + eps * a * ea + eps * b * eb
    P1 = tri5(*z)
    P1 = P1.applyfunc(lambda e: sp.expand(e))
    # P1 は L' 上（奇数ステップ）。もう 1 回 Tri。ε の 3 次までで十分なので途中で切る
    def trunc(e, n=3):
        e = sp.expand(e)
        return sum(e.coeff(eps, k) * eps ** k for k in range(n + 1))
    P1 = P1.applyfunc(trunc)
    P2 = tri5(*P1).applyfunc(trunc)
    num_a = trunc(P2.dot(ea))
    num_b = trunc(P2.dot(eb))
    den = trunc(P2.dot(xO))
    ap = sp.series(num_a / den, eps, 0, 4).removeO()
    bp = sp.series(num_b / den, eps, 0, 4).removeO()
    ap = sp.expand(sp.radsimp(sp.expand(ap)))
    bp = sp.expand(sp.radsimp(sp.expand(bp)))

    def coeffs(expr):
        out = {}
        for k in range(1, 4):
            ck = sp.expand(expr.coeff(eps, k))
            pol = sp.Poly(ck, a, b)
            for mon, co in pol.terms():
                out[mon] = sp.nsimplify(sp.radsimp(co))
        return out

    ca, cb = coeffs(ap), coeffs(bp)
    J = sp.Matrix([[ca.get((1, 0), 0), ca.get((0, 1), 0)], [cb.get((1, 0), 0), cb.get((0, 1), 0)]])
    J = J.applyfunc(lambda e: sp.nsimplify(sp.radsimp(e)))
    log("")
    log("2. F² on the plane through L, in gnomonic coordinates (a, b) around x_O")
    log(f"   linear part J = {J.tolist()}")
    ev = J.eigenvals()
    log(f"   eigenvalues of J: {ev}")
    assert set(ev) == {sp.Integer(1), sp.Rational(1, 9)}
    vecs = {sp.nsimplify(val): vs[0] for val, _, vs in J.eigenvects()}
    v = vecs[sp.Integer(1)]
    v = (v / sp.sqrt(v.dot(v))).applyfunc(sp.radsimp)
    q = vecs[sp.Rational(1, 9)]
    S = sp.Matrix.hstack(v, q)
    Si = S.inv()
    log(f"   neutral unit vector v (in a,b) = {v.T};  1/9 vector q = {q.T}")
    vfull = sp.simplify(v[0] * ea + v[1] * eb)
    log(f"   v in V5 coordinates = {vfull.T}")

    u, w = sp.symbols("u w")
    sub = {a: v[0] * u + q[0] * w, b: v[1] * u + q[1] * w}
    AB = sp.Matrix([ap, bp]).subs(sub)
    UW = (Si * AB).applyfunc(lambda e: sp.expand(e))

    def cuw(expr, k, mon):
        ck = sp.expand(expr.coeff(eps, k))
        return sp.nsimplify(sp.radsimp(sp.Poly(ck, u, w).coeff_monomial(mon)))

    Uexpr, Wexpr = UW[0], UW[1]
    lin = [[cuw(Uexpr, 1, u), cuw(Uexpr, 1, w)], [cuw(Wexpr, 1, u), cuw(Wexpr, 1, w)]]
    log(f"   linear part in (u, w): {lin}")
    a_uu = cuw(Uexpr, 2, u ** 2)
    a_uw = cuw(Uexpr, 2, u * w)
    a_uuu = cuw(Uexpr, 3, u ** 3)
    b_uu = cuw(Wexpr, 2, u ** 2)
    log(f"   u' = u + a_uu u² + a_uw u w + a_uuu u³ + …:  a_uu = {a_uu}, a_uw = {a_uw}, a_uuu = {a_uuu}")
    log(f"   w' = w/9 + b_uu u² + …:  b_uu = {b_uu}")
    h2 = sp.nsimplify(b_uu / (1 - sp.Rational(1, 9)))
    log(f"   center manifold w = h2 u² + …,  h2 = b_uu/(1 − 1/9) = {h2}")
    cubic = sp.nsimplify(sp.radsimp(a_uuu + a_uw * h2))
    c = -cubic
    log("")
    log("3. Reduced map on the center manifold: u' = u − c u³ + O(u⁴)")
    log(f"   quadratic coefficient a_uu = {a_uu}")
    log(f"   c = −(a_uuu + a_uw h2) = {c}")
    log(f"   c == 512/21 : {sp.simplify(c - sp.Rational(512, 21)) == 0}")
    amp = sp.sqrt(1 / c)
    log(f"   amplitude (c τ)^(-1/2) coefficient = 1/√c = {sp.radsimp(amp)}  (√42/32 = {sp.sqrt(42) / 32})")

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
