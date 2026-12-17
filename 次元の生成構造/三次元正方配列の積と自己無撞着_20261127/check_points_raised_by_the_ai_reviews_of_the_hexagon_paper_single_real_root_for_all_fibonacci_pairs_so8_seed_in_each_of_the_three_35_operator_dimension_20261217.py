#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
『引き込みが要求する対称性』（hexagon:2612.00191v1、XSci 10.66977/xsci.2612.001g）に付いた
AI 査読（2026-12-17、Reviewer3・AI Review by XSci）の指摘のうち、厳密計算で決着がつくものを確かめる。
浮動小数なし・乱数なし。出力は results/<このファイル名>.txt。

[1] 命題 8.5（Reviewer3 の 7）：su(N)+k(N⊕N̄) の 3 次式 Q(r) の実根が r* = −k/N の 1 個だけであることを、
    5 組だけでなく N²−Nk−k²=1 を満たす全ての組について示す。
      Q(r) = (N/2)(r + k/N)(r² − (1+k/N) r + 1)     （C₂(V) = k(N+k)/(2N) を使う。N²−1 = k(N+k) と同じ）
      判別式 (1+k/N)² − 4 は 0 < k < N で負。
    あわせて面内の乗数 g'(r*) = −k(N+3k)/(Nk+1) を同じ条件のもとで記号計算で確かめる。
[2] 命題 7.3 の so(8) の行（Reviewer3 の 10）：C₂=8 の固有空間は 35v+35s+35c の直和。
    1 個の種行列 A での比例の検算が 3 成分すべてに及ぶのは、A の射影が 3 成分それぞれに 0 でない成分を
    持つとき（DTri_f∘δ は so(8) 同変で、3 つの 35 は互いに同値でないので、A が生成する不変部分空間は
    成分が 0 でない既約成分の直和になる）。ここでは hexagon_exp4a と同じ種・同じ射影で A を作り、
      35v：A を R_{ij,kl} と読んだときの縮約 Σ_j R_{ij,kj}（対称・トレースなしの 8×8）
      35s, 35c：全反対称化 W_{ijkl} = R_{ij,kl}+R_{ik,lj}+R_{il,jk} の自己双対部分・反自己双対部分
    がそれぞれ 0 でないことを分数で確かめる。
    [2b] さらに 3 成分を別々の行列として作り（35v は縮約から作る Kulkarni–Nomizu 型の元、35s・35c は
    W ± *W）、それぞれで カシミール値 8、δ_A f ≠ 0、乗数 5/3 を直接確かめる。
[3] 2.2 節・2.3 節の次元（Reviewer3 の 2）：(A,B,C) ↦ g = A⊗1⊗1+1⊗B⊗1+1⊗1⊗C の核は
    {(aI,bI,cI) : a+b+c=0}（2 次元）。N=3,4 で写像の階数を整数の掃き出しで出し、
    本文の 13・23（Tri）と 11・20（S）が行列の 3 つ組の次元で、作用素としては 11・21 と 9・18 であることを確かめる。
"""
import itertools
import os
import sys
from fractions import Fraction

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hexagon_exp4a_lie_multipliers_exact_v0 as E4  # noqa: E402

OUT = os.path.join(HERE, "results", os.path.splitext(os.path.basename(__file__))[0] + ".txt")
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(s)


def part1():
    log("[1] Proposition 8.5 for every pair with N^2 - N k - k^2 = 1")
    N, k, r = sp.symbols("N k r", positive=True)
    h, I_V = N, k
    C2 = (N ** 2 - 1) / (2 * N)
    Q = h / 2 * r ** 3 - h / 2 * r ** 2 + (h / 2 - C2) * r + I_V / 2
    fac = N / 2 * (r + k / N) * (r ** 2 - (1 + k / N) * r + 1)
    diff = sp.factor(sp.simplify(Q - fac))
    log(f"   Q(r) - (N/2)(r + k/N)(r^2 - (1 + k/N) r + 1) = {diff}")
    # 条件 N^2 - N k - k^2 = 1 のもとで 0 になること：差は (N^2 - N k - k^2 - 1) の倍数
    con = N ** 2 - N * k - k ** 2 - 1
    quo = sp.simplify(diff / con)
    log(f"   = (N^2 - N k - k^2 - 1) * ({quo})   -> zero on the Fibonacci family: {sp.simplify(diff - con * quo) == 0}")
    disc = sp.factor((1 + k / N) ** 2 - 4)
    log(f"   discriminant of the quadratic factor = {disc} = (k - N)(k + 3N)/N^2 < 0 for 0 < k < N")
    P0 = -h / 2 * r ** 3 - I_V / 2
    P1 = -h / 2 * r + (h / 2 - C2)
    g = P0 / P1
    gp = sp.simplify(sp.diff(g, r).subs(r, -k / N))
    target = -k * (N + 3 * k) / (N * k + 1)
    num = sp.factor(sp.together(gp - target))
    log(f"   g'(-k/N) - ( -k(N+3k)/(Nk+1) ) = {num}")
    rem = sp.simplify(sp.numer(sp.together(gp - target)) / con)
    log(f"   numerator / (N^2 - N k - k^2 - 1) = {sp.factor(rem)}   (polynomial: {rem.is_polynomial(N, k)})")
    ok = True
    a, b = 2, 1
    for _ in range(12):
        assert a * a - a * b - b * b == 1
        Qn = sp.Poly(Q.subs({N: a, k: b}), r)
        nreal = len(sp.real_roots(Qn))
        gpn = sp.nsimplify(gp.subs({N: a, k: b}))
        tn = sp.Rational(-b * (a + 3 * b), a * b + 1)
        good = nreal == 1 and Qn.eval(sp.Rational(-b, a)) == 0 and gpn == tn
        ok &= good
        log(f"   (N,k)=({a},{b}): real roots of Q = {nreal}, Q(-k/N) = {Qn.eval(sp.Rational(-b, a))}, g' = {gpn}  ok={good}")
        a, b = 2 * a + b, a + b
    log(f"   [1] all ok (first 12 pairs, exact): {ok}")
    log()
    return ok


def part2():
    log("[2] so(8): the projected seed of Proposition 7.3 has a non-zero part in each of 35v, 35s, 35c")
    f8 = E4.so_f(8)
    d = len(f8)
    T = E4.ad(f8)
    seed8 = [[((i * 7 + j * 11 + i * j) % 5) - 2 for j in range(d)] for i in range(d)]
    seed8 = [[seed8[i][j] + seed8[j][i] for j in range(d)] for i in range(d)]
    tot = sum(f8[a][b][c] ** 2 for a in range(d) for b in range(d) for c in range(d))
    hun = Fraction(tot, d)
    scale = hun / 6
    values = [scale * Fraction(c) for c in (0, 8, 14)]
    A = E4.project(seed8, T, values, values[1])
    CA = E4.casimir_on_sym(A, T)
    eig_ok = all(CA[i][j] == values[1] * A[i][j] for i in range(d) for j in range(d))
    log(f"   A = projection of the seed to the Casimir value 8: Casimir(A) = 8 A exactly: {eig_ok}; "
        f"non-zero entries of A: {sum(1 for row in A for x in row if x != 0)} of {d * d}")
    idx = list(itertools.combinations(range(8), 2))
    pos = {p: a for a, p in enumerate(idx)}

    def R(i, j, kk, l):
        if i == j or kk == l:
            return Fraction(0)
        s = 1
        if i > j:
            i, j, s = j, i, -s
        if kk > l:
            kk, l, s = l, kk, -s
        return s * Fraction(A[pos[(i, j)]][pos[(kk, l)]])

    ric = [[sum(R(i, j, kk, j) for j in range(8)) for kk in range(8)] for i in range(8)]
    sym = all(ric[i][kk] == ric[kk][i] for i in range(8) for kk in range(8))
    tr = sum(ric[i][i] for i in range(8))
    n_v = sum(x * x for row in ric for x in row)
    log(f"   35v part (contraction sum_j R_ij,kj): symmetric {sym}, trace {tr}, squared norm {n_v}")
    W = {}
    for c in itertools.combinations(range(8), 4):
        i, j, kk, l = c
        W[c] = R(i, j, kk, l) + R(i, kk, l, j) + R(i, l, j, kk)

    def perm_sign(p):
        s = 1
        p = list(p)
        for a in range(len(p)):
            for b in range(a + 1, len(p)):
                if p[a] > p[b]:
                    s = -s
        return s

    sd = Fraction(0)
    asd = Fraction(0)
    for c in W:
        comp = tuple(x for x in range(8) if x not in c)
        star = perm_sign(c + comp) * W[comp]
        sd += (W[c] + star) ** 2
        asd += (W[c] - star) ** 2
    n_w = sum(x * x for x in W.values())
    log(f"   Lambda^4 part (total antisymmetrisation): squared norm over the 70 components {n_w}")
    log(f"   self-dual part W + *W: squared norm {sd};  anti-self-dual part W - *W: squared norm {asd}")
    ok = eig_ok and sym and tr == 0 and n_v != 0 and sd != 0 and asd != 0
    log(f"   [2] seed has a non-zero part in each of the three 35-dimensional components: {ok}")
    # 2b：3 成分を別々の行列に作り、それぞれで delta_A f != 0 と乗数 5/3 を直接確かめる
    lam0 = E4.ratio(E4.tri(f8), f8)

    def from_R(fn):
        return [[Fraction(fn(*idx[a], *idx[b])) for b in range(d)] for a in range(d)]

    def kn(i, j, kk, l):  # Ricci 部分から作る Sym^2(Lambda^2) の元（35v）
        dl = lambda x, y: 1 if x == y else 0  # noqa: E731
        return ric[i][kk] * dl(j, l) - ric[i][l] * dl(j, kk) - ric[j][kk] * dl(i, l) + ric[j][l] * dl(i, kk)

    def wpart(sign):
        def fn(i, j, kk, l):
            c = (i, j, kk, l)
            if len(set(c)) < 4:
                return Fraction(0)
            srt = tuple(sorted(c))
            comp = tuple(x for x in range(8) if x not in srt)
            val = W[srt] + sign * perm_sign(srt + comp) * W[comp]
            return perm_sign(c) * val
        return fn

    for name, fn in (("35v (from the contraction)", kn), ("35 (self-dual part of Lambda^4)", wpart(+1)),
                     ("35 (anti-self-dual part of Lambda^4)", wpart(-1))):
        Ac = from_R(fn)
        symA = all(Ac[a][b] == Ac[b][a] for a in range(d) for b in range(d))
        CAc = E4.casimir_on_sym(Ac, T)
        eig = all(CAc[a][b] == values[1] * Ac[a][b] for a in range(d) for b in range(d))
        D = E4.delta(Ac, f8)
        nz = any(x != 0 for a in D for b in a for x in b)
        rr = E4.ratio(E4.dtri(f8, D), D) if nz else None
        mu = Fraction(rr) / Fraction(lam0) if rr is not None else None
        good = symA and eig and nz and mu == Fraction(5, 3)
        ok &= good
        log(f"   {name}: symmetric {symA}, Casimir value 8 exactly {eig}, delta_A f != 0: {nz}, mu = {mu}  ok={good}")
    log(f"   [2b] multiplier 5/3 on each of the three components separately: {ok}")
    log()
    return ok


def rank_int(rows):
    rows = [[Fraction(x) for x in row] for row in rows if any(row)]
    rk = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        pv = rows[rk][c]
        for i in range(len(rows)):
            if i != rk and rows[i][c] != 0:
                fct = rows[i][c] / pv
                rows[i] = [x - fct * y for x, y in zip(rows[i], rows[rk])]
        rk += 1
        if rk == len(rows):
            break
    return rk


def part3():
    log("[3] kernel of (A,B,C) -> g = A(x)1(x)1 + 1(x)B(x)1 + 1(x)1(x)C, and the operator dimensions of Sections 2.2, 2.3")
    ok = True
    for n, tri_triples, s_triples in ((3, 13, 11), (4, 23, 20)):
        rows = []
        for leg in range(3):
            for a, b in itertools.product(range(n), repeat=2):
                g = {}
                for i, j, kk in itertools.product(range(n), repeat=3):
                    src = [i, j, kk]
                    if src[leg] != b:
                        continue
                    dst = list(src)
                    dst[leg] = a
                    g[(tuple(dst), tuple(src))] = g.get((tuple(dst), tuple(src)), 0) + 1
                cells = list(itertools.product(range(n), repeat=3))
                rows.append([g.get((x, y), 0) for x in cells for y in cells])
        rk = rank_int(rows)
        ker = 3 * n * n - rk
        tri_ops = tri_triples - ker
        s_ops = s_triples - ker
        e_tri = n * n + n * (n - 1) // 2 - 1
        e_s = 3 * n * (n - 1) // 2
        good = ker == 2 and tri_ops == e_tri and s_ops == e_s
        ok &= good
        log(f"   N={n}: triples {3 * n * n}, rank of the map {rk}, kernel {ker} (the scalar triples with a+b+c=0);"
            f" Tri: {tri_triples} triples -> {tri_ops} operators (dim gl+so-1 = {e_tri});"
            f" S: {s_triples} triples -> {s_ops} operators (dim so^3 = {e_s})  ok={good}")
    log(f"   [3] all ok: {ok}")
    log()
    return ok


def main():
    r1 = part1()
    r2 = part2()
    r3 = part3()
    log(f"all_ok = {r1 and r2 and r3}")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
