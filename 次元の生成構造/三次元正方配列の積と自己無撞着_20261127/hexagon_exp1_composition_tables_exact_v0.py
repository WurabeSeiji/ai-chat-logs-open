#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 1：合成代数の積表を初期値とした Tri の厳密計算（整数のみ、浮動小数なし、乱数なし）。

初期値：ケーリー＝ディクソン構成の積表 T_ijk（e_i e_j = Σ_k T_ijk e_k、成分は 0, ±1）
        ℝ (N=1), ℂ (N=2), ℍ (N=4), 𝕆 (N=8), 𝕊 (N=16)
演算：  Tri(T)_ijk = Σ_{p,q,r} T_ipq T_qjr T_rpk（Python の整数で厳密に計算）

確かめること（すべて整数・有理数の等式として判定する）
 (a) スライス M_j = T[:, j, :] の Clifford 関係 M_0 = I、M_a M_b + M_b M_a = −2δ_ab I が成り立つか。
     破れる場合は、破れている (a, b) の組の数。
 (b) 1 ステップ目 Tri(T) が「実単位のスライスだけ (2−N) 倍、他は (N−2) 倍」になっているか。
 (c) 2 ステップ目 Tri(Tri(T)) が T の定数倍か（周期 2 の判定。比は整数で出す）。
 (d) cos(T, Tri T)^2 = <T,TriT>^2 / (|T|^2 |TriT|^2) を有理数で求め、((N−2)/N)^2 と比べる。
"""
import itertools
import sys
from fractions import Fraction

OUT = "results/hexagon_exp1_composition_tables_exact_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def cd_mul(x, y):
    """ケーリー＝ディクソン積（整数のリスト）。(a,b)(c,d) = (ac − d* b, d a + b c*)。"""
    n = len(x)
    if n == 1:
        return [x[0] * y[0]]
    h = n // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]

    def conj(v):
        return [v[0]] + [-t for t in v[1:]]

    def add(u, v):
        return [s + t for s, t in zip(u, v)]

    def neg(u):
        return [-t for t in u]

    left = add(cd_mul(a, c), neg(cd_mul(conj(d), b)))
    right = add(cd_mul(d, a), cd_mul(b, conj(c)))
    return left + right


def table(N):
    T = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            ei = [int(k == i) for k in range(N)]
            ej = [int(k == j) for k in range(N)]
            p = cd_mul(ei, ej)
            for k in range(N):
                T[i][j][k] = p[k]
    return T


def tri(T):
    N = len(T)
    # M_j[i][k] = T[i][j][k]；Tri(T)_j = Σ_p M_p M_j M_p
    M = [[[T[i][j][k] for k in range(N)] for i in range(N)] for j in range(N)]

    def mm(A, B):
        return [[sum(A[i][l] * B[l][k] for l in range(N)) for k in range(N)] for i in range(N)]

    R = [[[0] * N for _ in range(N)] for _ in range(N)]
    for j in range(N):
        S = [[0] * N for _ in range(N)]
        for p in range(N):
            P = mm(mm(M[p], M[j]), M[p])
            for i in range(N):
                for k in range(N):
                    S[i][k] += P[i][k]
        for i in range(N):
            for k in range(N):
                R[i][j][k] = S[i][k]
    return R


def flat(T):
    return [x for a in T for b in a for x in b]


def inner(A, B):
    return sum(x * y for x, y in zip(flat(A), flat(B)))


def proportional(A, B):
    """A = c B となる有理数 c を返す（なければ None）。"""
    fa, fb = flat(A), flat(B)
    c = None
    for x, y in zip(fa, fb):
        if y == 0:
            if x != 0:
                return None
            continue
        r = Fraction(x, y)
        if c is None:
            c = r
        elif r != c:
            return None
    return c


def clifford_defects(T):
    N = len(T)
    M = [[[T[i][j][k] for k in range(N)] for i in range(N)] for j in range(N)]
    I = [[int(i == k) for k in range(N)] for i in range(N)]

    def mm(A, B):
        return [[sum(A[i][l] * B[l][k] for l in range(N)) for k in range(N)] for i in range(N)]

    bad0 = M[0] != I
    bad = 0
    for a in range(1, N):
        for b in range(a, N):
            AB, BA = mm(M[a], M[b]), mm(M[b], M[a])
            target = [[-2 * I[i][k] * int(a == b) for k in range(N)] for i in range(N)]
            if [[AB[i][k] + BA[i][k] for k in range(N)] for i in range(N)] != target:
                bad += 1
    return bad0, bad, (N - 1) * N // 2


def main():
    log("Experiment 1: Tri on Cayley–Dickson multiplication tables (exact integer arithmetic)")
    log("")
    for name, N in (("R", 1), ("C", 2), ("H", 4), ("O", 8), ("S", 16)):
        T = table(N)
        nz = sum(1 for x in flat(T) if x != 0)
        bad0, bad, tot = clifford_defects(T)
        T1 = tri(T)
        nz1 = sum(1 for x in flat(T1) if x != 0)
        vals1 = sorted(set(flat(T1)))
        log(f"[{name}] N = {N}: nonzero entries {nz}, entries in {sorted(set(flat(T)))}")
        log(f"   (a) Clifford relation on slices M_j = T[:,j,:]: M_0 = I {'holds' if not bad0 else 'FAILS'}; "
            f"M_aM_b+M_bM_a = -2δI fails for {bad} of {tot} pairs (a<=b)")
        if nz1 == 0:
            log("   (b) Tri(T) = 0 exactly (annihilated in one step)")
            log("")
            continue
        # (b) 実単位スライスとそれ以外の倍率
        c0 = proportional([[[T1[i][0][k] for k in range(N)]] for i in range(N)],
                          [[[T[i][0][k] for k in range(N)]] for i in range(N)])
        ca = proportional([[[T1[i][j][k] for k in range(N)] for j in range(1, N)] for i in range(N)],
                          [[[T[i][j][k] for k in range(N)] for j in range(1, N)] for i in range(N)]) if N > 1 else None
        log(f"   (b) Tri(T): nonzero entries {nz1}, values {vals1}; slice j=0 is {c0} x T (expected 2-N = {2 - N}); "
            f"slices j>=1 are {ca} x T (expected N-2 = {N - 2})")
        T2 = tri(T1)
        c2 = proportional(T2, T)
        log(f"   (c) Tri(Tri(T)) = c T with c = {c2}" + ("" if c2 is not None else "  -> NOT proportional to T (no period 2)"))
        ip = inner(T, T1)
        cos2 = Fraction(ip * ip, inner(T, T) * inner(T1, T1))
        exp = Fraction((N - 2) ** 2, N * N)
        log(f"   (d) <T,TriT> = {ip}, cos^2(T,TriT) = {cos2}  (((N-2)/N)^2 = {exp}: {'equal' if cos2 == exp else 'different'});"
            f" sign of <T,TriT>: {'+' if ip > 0 else '-' if ip < 0 else '0'}")
        log("")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
