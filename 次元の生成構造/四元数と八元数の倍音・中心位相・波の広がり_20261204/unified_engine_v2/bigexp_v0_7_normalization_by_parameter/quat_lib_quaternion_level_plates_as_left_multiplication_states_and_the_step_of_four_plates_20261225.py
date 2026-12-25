#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""部品（四元数版）：四元数の段（4×4×4、板 = 四元数の左掛け）、置く状態、板 4 枚をまとめた 1 歩の式、基底によらない読出し。2026-12-25
計画: 実験計画_四元数版_四元数の段に3つの向きの回転を配る_角23over124の傾斜と向きごとのずらし_20261225.md（2 節・5 節の定義をそのまま書いたもの）
四元数: 成分 (w, x, y, z) = w + x e1 + y e2 + z e3。e1 e2 = e3、e2 e3 = e1、e3 e1 = e2、e_a² = −1。
左掛け: L(q) は、x ↦ q x を基底 (1, e1, e2, e3) で書いた 4×4 の行列。段は T[i, j, k] = L(q_j)[i, k]（板 M_j[i, k] = T[i, j, k]）。
状態（θ は 1 周に対する割合。分数で持つ）:
  HT = 積表（q0 = 1、q_a = e_a）    HC = 板 4 枚とも cos θ + e1 sin θ、θ = 23/124
  HE, HS, HL = q0 = 1、q_a = cos θ_a + e_a sin θ_a。HE: 23/124 が 3 つ。HS: 91/496, 92/496, 93/496。HL: 23/124, 69/124, 83/124
1 歩の式: Q = [q0 q1 q2 q3]（列が板の 4 成分）、S = Q Qᵀ、t = tr S、C = diag(1, −1, −1, −1) として Q′ = (2 S − t) C Q（証明は quat_1）
読出し（どれも添字の直交の取り替えと板の番号の直交の取り替えで変わらない。平方根・割り算はここだけ）:
  G_ij = <q_i, q_j> = tr(M_i M_jᵀ)/4 の固有値 λ（大きい順）と、その割合 λ/Σλ
  g_j = q_j の実数成分 = tr(M_j)/4。G の固有ベクトル u_a について α_a² = (u_a・g)² / λ_a（λ_a が最大の固有値の 2^-200 倍以下なら「無し」）
乱数は使わない。
"""
import pathlib
from fractions import Fraction as Fr
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent; OUT = HERE / "runs" / "quaternion_level_20261225"
STATES = {"HT": [Fr(1, 4)] * 3, "HC": Fr(23, 124), "HE": [Fr(23, 124)] * 3, "HS": [Fr(91, 496), Fr(92, 496), Fr(93, 496)], "HL": [Fr(23, 124), Fr(69, 124), Fr(83, 124)]}


def qmul(a, b):
    """四元数の積（成分は何でもよい：分数、多倍長、文字式）"""
    return [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]]


def L(q):
    """左掛けの行列（4×4 のリスト）。列 k は q e_k の成分"""
    w, x, y, z = q; return [[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]]


def cs(theta, prec):
    """1 周に対する割合 theta（分数）の (cos, sin)。1/4 周の倍数は厳密な 0, ±1"""
    mp.mp.prec = prec; q = Fr(theta) % 1
    if (q * 4).denominator == 1:
        return [(mp.mpf(1), mp.mpf(0)), (mp.mpf(0), mp.mpf(1)), (mp.mpf(-1), mp.mpf(0)), (mp.mpf(0), mp.mpf(-1))][int(q * 4)]
    a = 2 * mp.pi * q.numerator / q.denominator; return mp.cos(a), mp.sin(a)


def plates(name, prec):
    """状態の板 4 枚の四元数 [q0, q1, q2, q3]（多倍長）"""
    mp.mp.prec = prec; one, zero = mp.mpf(1), mp.mpf(0)
    if name == "HC":
        c, s = cs(STATES[name], prec); return [[c, s, zero, zero] for _ in range(4)]
    Q = [[one, zero, zero, zero]]
    for a, th in enumerate(STATES[name]):
        c, s = cs(th, prec); q = [c, zero, zero, zero]; q[a + 1] = s; Q.append(q)
    return Q


def step(Q):
    """板 4 枚の 1 歩：Q′ = (2 S − t) C Q。Q は四元数 4 つのリスト（列）。成分は何でもよい"""
    S = [[sum(q[r] * q[c] for q in Q) for c in range(4)] for r in range(4)]; t = S[0][0] + S[1][1] + S[2][2] + S[3][3]; sg = [1, -1, -1, -1]
    return [[sum((2 * S[r][c] - (t if r == c else 0)) * sg[c] * q[c] for c in range(4)) for r in range(4)] for q in Q]


def step_by_sandwich(Q):
    """定義どおり：q_j′ = Σ_p q_p q_j q_p"""
    R = []
    for qj in Q:
        acc = [0, 0, 0, 0]
        for qp in Q:
            v = qmul(qmul(qp, qj), qp); acc = [x + y for x, y in zip(acc, v)]
        R.append(acc)
    return R


def gram_readout(Q, prec):
    """G の固有値（大きい順）、割合、α²（無い所は None）、大きさでそろえた G（リスト）"""
    mp.mp.prec = prec; G = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            G[i, j] = mp.fsum(Q[i][c] * Q[j][c] for c in range(4))
    E, U = mp.eigsy(G); order = sorted(range(4), key=lambda a: -E[a]); lam = [E[a] for a in order]; tot = mp.fsum(lam); g = [Q[j][0] for j in range(4)]; al = []
    for a in order:
        al.append(None if lam[0] == 0 or E[a] <= lam[0] * mp.mpf(2) ** -200 else mp.fsum(U[j, a] * g[j] for j in range(4)) ** 2 / E[a])
    return lam, [x / tot for x in lam], al, [[G[i, j] / tot for j in range(4)] for i in range(4)]
