#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""部品（四元数の段の別の置き方）：左に積表の枠、右に板ごとの位相。置く状態、位相 4 つをまとめた 1 歩の式、読出し。2026-12-25
経緯: 四元数版（板 = 四元数 q_j の左掛け L(q_j)）は、向きを 3 つ配っても乱れで 1 つに減った（分析記録 4 節）。
     板の区別と位相を同じ q_j に載せていた。ここでは区別を左の枠 e_j（積表の単位 1, e1, e2, e3）に、位相を右から掛ける四元数 u_j に分ける。
四元数: 成分 (w, x, y, z) = w + x e1 + y e2 + z e3（quat_lib と同じ。積は quat_lib の qmul）。
右掛け: R(u) は、x ↦ x u を基底 (1, e1, e2, e3) で書いた 4×4 の行列（列 k は e_k u の成分）。R(a) R(b) = R(b a)、L(a) R(b) = R(b) L(a)（証明は lr_1）。
段:    板 M_j = L(e_j) R(u_j)、つまり x ↦ e_j x u_j。T[i, j, k] = M_j[i, k]。
1 歩:  e_p e_j e_p = s_pj e_j（s は ±1。下の SG は qmul から計算する。手では打たない）なので、Tri の板は L(e_j) R(u_j′)、u_j′ = Σ_p s_pj u_p u_j u_p（証明は lr_1）。
状態（θ は 1 周に対する割合。分数で持つ。角は四元数版の計画と同じ組をそのまま使う。新しく選んだ数は無い）:
  BT = u_j が全部 1（積表そのもの）          BC = u_j が全部 cos θ + e1 sin θ、θ = 23/124（向きが 1 つ。複素数版に枠を付けたもの）
  BE, BS, BL = u_0 = 1、u_a = cos θ_a + e_a sin θ_a。BE: 23/124 が 3 つ。BS: 91/496, 92/496, 93/496。BL: 23/124, 69/124, 83/124
読出し（位相 4 つ u_j から。四元数 g による一斉の取り替え u_j → g u_j g^-1 で変わらない量だけ。平方根・割り算はここだけ）:
  size_j   = |u_j|² ÷ Σ|u|²（板 j の大きさの割合。板どうしは直交するので、tr(M_i M_jᵀ)/4 = δ_ij |u_j|²。証明は lr_1）
  real     = Σ (u_j の実数成分)² ÷ Σ|u|²
  y1..y3   = 3×3 の行列 W = Σ_j (u_j の虚数部分)(u_j の虚数部分)ᵀ の固有値の割合（大きい順）。(1, 0, 0) なら位相の向きは 1 つ（全部の u_j が交換する）。
             虚数部分が全部 0 のときは none
  turn_j   = u_j の角（1 周に対する割合、0 以上 1/2 以下）：cos = 実数成分 ÷ |u_j|。向きの符号は読まない（向きは W で読む）
乱数は使わない。
"""
import importlib, pathlib
from fractions import Fraction as Fr
import mpmath as mp
QL = importlib.import_module("quat_lib_quaternion_level_plates_as_left_multiplication_states_and_the_step_of_four_plates_20261225")

HERE = pathlib.Path(__file__).resolve().parent; OUT = HERE / "runs" / "left_frame_right_phase_20261225"
UNIT = [[1 if i == j else 0 for i in range(4)] for j in range(4)]
STATES = {"BT": None, "BC": Fr(23, 124), "BE": [Fr(23, 124)] * 3, "BS": [Fr(91, 496), Fr(92, 496), Fr(93, 496)], "BL": [Fr(23, 124), Fr(69, 124), Fr(83, 124)]}


def sign_table():
    """s[p][j]：e_p e_j e_p = s[p][j] e_j。積から計算する（±1 でなければ止まる）"""
    S = []
    for p in range(4):
        row = []
        for j in range(4):
            v = QL.qmul(QL.qmul(UNIT[p], UNIT[j]), UNIT[p]); assert v in (UNIT[j], [-x for x in UNIT[j]]), (p, j, v); row.append(1 if v == UNIT[j] else -1)
        S.append(row)
    return S


SG = sign_table()


def R(u):
    """右掛けの行列（4×4 のリスト）。列 k は e_k u の成分"""
    cols = [QL.qmul(UNIT[k], u) for k in range(4)]; return [[cols[k][i] for k in range(4)] for i in range(4)]


def matmul(A, B):
    return [[sum(A[i][m] * B[m][k] for m in range(4)) for k in range(4)] for i in range(4)]


def plate(j, u):
    """板 M_j = L(e_j) R(u)"""
    return matmul(QL.L(UNIT[j]), R(u))


def phases(name, prec):
    """状態の位相 4 つ [u0, u1, u2, u3]（多倍長）"""
    mp.mp.prec = prec; one, zero = mp.mpf(1), mp.mpf(0)
    if name == "BT":
        return [[one, zero, zero, zero] for _ in range(4)]
    if name == "BC":
        c, s = QL.cs(STATES[name], prec); return [[c, s, zero, zero] for _ in range(4)]
    U = [[one, zero, zero, zero]]
    for a, th in enumerate(STATES[name]):
        c, s = QL.cs(th, prec); u = [c, zero, zero, zero]; u[a + 1] = s; U.append(u)
    return U


def step(U):
    """位相 4 つの 1 歩：u_j′ = Σ_p s_pj u_p u_j u_p。成分は何でもよい（多倍長、文字式）"""
    R_ = []
    for j in range(4):
        acc = [0, 0, 0, 0]
        for p in range(4):
            v = QL.qmul(QL.qmul(U[p], U[j]), U[p]); acc = [x + SG[p][j] * y for x, y in zip(acc, v)]
        R_.append(acc)
    return R_


def readout(U, prec):
    """size（4 つ）、real、y（3 つ、または None）、turn（4 つ、大きさ 0 の板は None）"""
    mp.mp.prec = prec; n2 = [mp.fsum(c * c for c in u) for u in U]; tot = mp.fsum(n2); W = mp.matrix(3, 3)
    for a in range(3):
        for b in range(3):
            W[a, b] = mp.fsum(u[a + 1] * u[b + 1] for u in U)
    tw = W[0, 0] + W[1, 1] + W[2, 2]; y = None if tw == 0 else [v / tw for v in sorted(mp.eigsy(W, eigvals_only=True), reverse=True)]
    turn = [None if n == 0 else mp.acos(max(-1, min(1, u[0] / mp.sqrt(n)))) / (2 * mp.pi) for u, n in zip(U, n2)]
    return [n / tot for n in n2], mp.fsum(u[0] * u[0] for u in U) / tot, y, turn
