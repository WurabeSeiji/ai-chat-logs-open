#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 4a：単純リー代数の構造定数 f を初期値とした Tri の固定点と、
決まった Sym²(g) 成分の方向の乗数の厳密計算（浮動小数なし、乱数なし）。

初期値：f_abc（[e_a, e_b] = Σ_c f_abc e_c）。スケールは任意（Tri は 3 次斉次なので乗数はスケールによらない）。
  so(N)：基底 E_ij（i<j）、構造定数は整数 0, ±1（Python の整数で厳密に計算）
  su(3)：ゲルマン基底、構造定数は 1, 1/2, √3/2（sympy で厳密に計算）
確かめること：
 (i)  Tri(f) = λ0 f（λ0 を厳密に出す。正規化 Σ f_abc f_dbc = h δ_ad のもとで λ0 = −h/2）
 (ii) 対称行列 A を Sym²(g) の既約成分 R に厳密に射影し（カシミール作用素の多項式）、
      DTri_f(δ_A f) = λ0 μ δ_A f が厳密に成り立つ μ（有理数）を出す。
      δ_A f は (δ_A f)_ijk = Σ_a (A_ia f_ajk + A_ja f_iak + A_ka f_ija)、
      DTri_f(δ) = Σ_p (δM_p M_j M_p + M_p δM_j M_p + M_p M_j δM_p)（M_j = f[:, j, :]）。
"""
import itertools
import sys
from fractions import Fraction

import sympy as sp

OUT = "results/hexagon_exp4a_lie_multipliers_exact_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


# ---------------------------------------------------------------- 厳密な小行列演算（成分は int / Fraction / sympy）
def zeros(n, m=None):
    m = n if m is None else m
    return [[0] * m for _ in range(n)]


def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][l] * B[l][j] for l in range(k) if A[i][l] != 0) for j in range(m)] for i in range(n)]


def madd(*Ms):
    n, m = len(Ms[0]), len(Ms[0][0])
    return [[sum(M[i][j] for M in Ms) for j in range(m)] for i in range(n)]


def mscale(c, A):
    return [[c * x for x in row] for row in A]


def simp(x):
    return sp.nsimplify(sp.simplify(x)) if isinstance(x, sp.Basic) else x


# ---------------------------------------------------------------- 構造定数
def so_f(N):
    idx = list(itertools.combinations(range(N), 2))
    pos = {p: a for a, p in enumerate(idx)}
    d = len(idx)

    def E(i, j):
        M = zeros(N)
        M[i][j], M[j][i] = 1, -1
        return M
    Es = [E(i, j) for i, j in idx]
    f = [[[0] * d for _ in range(d)] for _ in range(d)]
    for a in range(d):
        for b in range(d):
            C = madd(mm(Es[a], Es[b]), mscale(-1, mm(Es[b], Es[a])))
            for (i, j), c in pos.items():
                f[a][b][c] = C[i][j]  # C の (i,j) 成分（i<j）が E_ij の係数
    return f


def su3_f():
    vals = {(0, 1, 2): sp.Integer(1), (0, 3, 6): sp.Rational(1, 2), (0, 4, 5): -sp.Rational(1, 2),
            (1, 3, 5): sp.Rational(1, 2), (1, 4, 6): sp.Rational(1, 2), (2, 3, 4): sp.Rational(1, 2),
            (2, 5, 6): -sp.Rational(1, 2), (3, 4, 7): sp.sqrt(3) / 2, (5, 6, 7): sp.sqrt(3) / 2}
    f = [[[sp.Integer(0)] * 8 for _ in range(8)] for _ in range(8)]
    for (a, b, c), v in vals.items():
        for p in itertools.permutations(range(3)):
            sgn = sp.Matrix(3, 3, lambda r, s: 1 if p[r] == s else 0).det()
            t = [(a, b, c)[k] for k in p]
            f[t[0]][t[1]][t[2]] = sgn * v
    return f


# ---------------------------------------------------------------- Tri とその微分（サンドイッチ表示）
def slices(T):
    d = len(T)
    return [[[T[i][j][k] for k in range(d)] for i in range(d)] for j in range(d)]


def from_slices(M):
    d = len(M)
    return [[[M[j][i][k] for k in range(d)] for j in range(d)] for i in range(d)]


def tri(T):
    M = slices(T)
    d = len(M)
    return from_slices([madd(*[mm(mm(M[p], M[j]), M[p]) for p in range(d)]) for j in range(d)])


def dtri(T, D):
    M, dM = slices(T), slices(D)
    d = len(M)
    out = []
    for j in range(d):
        terms = []
        for p in range(d):
            terms.append(mm(mm(dM[p], M[j]), M[p]))
            terms.append(mm(mm(M[p], dM[j]), M[p]))
            terms.append(mm(mm(M[p], M[j]), dM[p]))
        out.append(madd(*terms))
    return from_slices(out)


def delta(A, f):
    d = len(f)
    D = [[[0] * d for _ in range(d)] for _ in range(d)]
    for i, j, k in itertools.product(range(d), repeat=3):
        D[i][j][k] = sum(A[i][a] * f[a][j][k] + A[j][a] * f[i][a][k] + A[k][a] * f[i][j][a] for a in range(d))
    return D


def ratio(X, Y):
    """X = r Y となる r（成分ごとに厳密に比較）。"""
    r = None
    for x, y in zip((v for a in X for b in a for v in b), (v for a in Y for b in a for v in b)):
        x, y = simp(x), simp(y)
        if y == 0:
            if x != 0:
                return None
            continue
        if isinstance(x, (int, Fraction)) and isinstance(y, (int, Fraction)):
            q = Fraction(x) / Fraction(y)
        else:
            q = simp(x / y)
        if r is None:
            r = q
        elif (q != r) if isinstance(q, Fraction) and isinstance(r, Fraction) else simp(q - r) != 0:
            return None
    return r


# ---------------------------------------------------------------- Sym²(g) 上のカシミールと射影
def ad(f):
    d = len(f)
    return [[[-f[a][b][c] for c in range(d)] for b in range(d)] for a in range(d)]  # (T_a)_bc = −f_abc


def casimir_on_sym(A, T):
    """C(A) = −Σ_p [T_p, [T_p, A]]（未正規化）。"""
    out = zeros(len(A))
    for Tp in T:
        X = madd(mm(Tp, A), mscale(-1, mm(A, Tp)))
        Y = madd(mm(Tp, X), mscale(-1, mm(X, Tp)))
        out = madd(out, mscale(-1, Y))
    return out


def project(A, T, values, keep):
    """カシミールの固有値 values（未正規化）のうち keep 以外を消す多項式射影。"""
    P = A
    for c in values:
        if c == keep:
            continue
        C = casimir_on_sym(P, T)
        P = madd(C, mscale(-c, P))
        P = [[simp(x / (keep - c)) if isinstance(keep, sp.Basic) else Fraction(x) / (keep - c) for x in row] for row in P]
    return P


def run(name, f, h_norm, comps, seedA):
    """comps：[(表現の名前, 正規化カシミール C2(R))]（C2(adj) = h_norm に規格化）。"""
    d = len(f)
    T = ad(f)
    TF = tri(f)
    lam0 = ratio(TF, f)
    # 未正規化のスケール：Σ f_abc f_abc = d * h_unnorm
    tot = sum(f[a][b][c] ** 2 for a in range(d) for b in range(d) for c in range(d))
    hun = Fraction(tot, d) if isinstance(tot, int) else simp(tot / d)  # 整数のときは分数のまま（浮動小数を入れない）
    log(f"[{name}] dim = {d}, h_unnormalized = {hun}, Tri(f) = lambda0 f with lambda0 = {lam0}"
        f"  (lambda0 / h_unnormalized = {Fraction(lam0) / hun if isinstance(hun, Fraction) else simp(lam0 / hun)}; expected -1/2)")
    if isinstance(hun, Fraction):
        scale = hun / h_norm  # 未正規化カシミール = scale × 正規化カシミール（分数）
        values = [scale * Fraction(c) for _, c in comps]
    else:
        scale = simp(hun / h_norm)
        values = [simp(scale * c) for _, c in comps]
    for (rname, c2), cv in zip(comps, values):
        A = project(seedA, T, values, cv)
        if all(simp(x) == 0 for row in A for x in row):
            log(f"   component {rname}: projection of the seed is zero (choose another seed)")
            continue
        D = delta(A, f)
        if all(simp(x) == 0 for a in D for b in a for x in b):
            log(f"   component {rname} (C2 = {c2}): delta_A f = 0 identically")
            continue
        r = ratio(dtri(f, D), D)
        mu = (Fraction(r) / Fraction(lam0) if isinstance(r, Fraction) and isinstance(lam0, Fraction) else simp(r / lam0)) if r is not None else None
        pred = 3 - Fraction(c2) / h_norm
        log(f"   component {rname} (C2 = {c2}): DTri(delta_A f) = lambda0 * mu * delta_A f exactly with mu = {mu}"
            f"   (3 - C2/h = {simp(pred)})")
    log("")


def main():
    log("Experiment 4a: Lie-algebra crystals f and exact multipliers along chosen Sym^2(g) components")
    log("")
    # su(2) = so(3)
    f3 = so_f(3)
    seed3 = [[1, 2, 0], [2, 0, 1], [0, 1, 3]]
    run("su(2) = so(3)", f3, 2, [("1", 0), ("5 (Cartan square)", 6)], seed3)
    # su(3)
    f = su3_f()
    seed = [[sp.Integer((i * 3 + j * 5 + i * j) % 7 - 3) for j in range(8)] for i in range(8)]
    seed = [[seed[i][j] + seed[j][i] for j in range(8)] for i in range(8)]
    run("su(3)", f, 3, [("1", 0), ("8 (d-symbol)", 3), ("27 (Cartan square)", 8)], seed)
    # so(5) = sp(2), so(6) = su(4), so(7)：Sym² = 1 + Λ⁴V + Sym²_0 V + 2θ、C2 = 0, 2N−8, N, 2N−2（C2(adj) = N−2）
    for N, names in ((5, ("5 (Lambda^4 V = V)", "14 (Sym^2_0 V)", "35 (Cartan square)")),
                     (6, ("15 (Lambda^4 V = adjoint)", "20 (Sym^2_0 V)", "84 (Cartan square)")),
                     (7, ("35 (Lambda^4 V = Lambda^3 V)", "27 (Sym^2_0 V)", "168 (Cartan square)"))):
        fN = so_f(N)
        dN = len(fN)
        sd = [[((i * 7 + j * 11 + i * j) % 5) - 2 for j in range(dN)] for i in range(dN)]
        sd = [[sd[i][j] + sd[j][i] for j in range(dN)] for i in range(dN)]
        run(f"so({N})", fN, N - 2, [("1", 0), (names[0], 2 * N - 8), (names[1], N), (names[2], 2 * N - 2)], sd)
    # so(8)
    f8 = so_f(8)
    d = len(f8)
    seed8 = [[((i * 7 + j * 11 + i * j) % 5) - 2 for j in range(d)] for i in range(d)]
    seed8 = [[seed8[i][j] + seed8[j][i] for j in range(d)] for i in range(d)]
    run("so(8)", f8, 6, [("1", 0), ("35v+35s+35c", 8), ("300 (Cartan square)", 14)], seed8)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
