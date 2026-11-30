#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
比較実験の共通部品：三角形ループ積 Tri と「別の 3 次自己縮約」を同じ土俵に並べる。

演算（すべて 3 階テンソル -> 3 階テンソル、3 次斉次、O(N) 共変）：
  A  Tri        : Tri(T)_{ijk} = Σ T_{ipq} T_{qjr} T_{rpk}（シリーズの定義そのもの）
  B  TRI[s]     : 三角形ループ族。各因子の自由脚の位置（3 通り）と内側 2 脚の向き（2 通り）を
                  全て動かした 3^3 × 2^3 = 216 変種（A はこの中の 1 つ）
  C  TET        : 四面体（K4）型 4 次不変量 I(T) = <T, Tri(T)> の勾配 (1/4)∇I
                  （4 つの頂点のどれで微分するかの 4 項平均）
  D  MEL        : メロン型 4 次不変量 Σ_c Σ T_{..c} T_{..c'} T_{..c'} T_{..c} の勾配
                  = (1/3) Σ_{色 c} T ×_c G_c,  G_c = 色 c 以外の 2 脚で縮約したグラム行列

反復はシリーズ式 (1) と同じ：U(τ+1) = Op(U(τ)) / ||Op(U(τ))||_F
（3 次斉次なので全体規格化は ln A の一様シフトであり、成分比を変えない：総括論文 §2.1）
乱数なし。
"""
import itertools

import numpy as np

# ---------------------------------------------------------------- 演算 A, B
FREE = "ijk"


def triangle_family():
    """三角形ループ族 216 変種の einsum 文字列を列挙する。辺 AB=x, BC=y, CA=z。"""
    out = []
    for fa, fb, fc in itertools.product(range(3), repeat=3):
        for oa, ob, oc in itertools.product(range(2), repeat=3):
            def place(free_letter, free_pos, pair, flip):
                slots = [None] * 3
                slots[free_pos] = free_letter
                rest = [s for s in range(3) if s != free_pos]
                a, b = (pair if flip == 0 else pair[::-1])
                slots[rest[0]], slots[rest[1]] = a, b
                return "".join(slots)
            A = place("i", fa, ("z", "x"), oa)
            B = place("j", fb, ("x", "y"), ob)
            C = place("k", fc, ("y", "z"), oc)
            out.append(f"{A},{B},{C}->ijk")
    return out


TRI_SPEC = "ipq,qjr,rpk->ijk"
# Tri を族の文字に直したもの（A=(i,z,x), B=(x,j,y), C=(y,z,k)）
TRI_FAMILY_SPEC = "izx,xjy,yzk->ijk"


def op_einsum(spec):
    def f(T):
        return np.einsum(spec, T, T, T, optimize=True)
    return f


op_tri = op_einsum(TRI_SPEC)


# ---------------------------------------------------------------- 演算 C
def op_tet(T):
    """I(T) = Σ T_ijk T_ipq T_qjr T_rpk の勾配の 1/4（4 頂点の平均）。"""
    g1 = np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)
    g2 = np.einsum("ijk,qjr,rpk->ipq", T, T, T, optimize=True)
    g3 = np.einsum("ijk,ipq,rpk->qjr", T, T, T, optimize=True)
    g4 = np.einsum("ijk,ipq,qjr->rpk", T, T, T, optimize=True)
    return (g1 + g2 + g3 + g4) / 4.0


# ---------------------------------------------------------------- 演算 D
def op_mel(T):
    """メロン型 4 次不変量の勾配（3 色対称化）。"""
    G0 = np.einsum("ajk,bjk->ab", T, T, optimize=True)
    G1 = np.einsum("iak,ibk->ab", T, T, optimize=True)
    G2 = np.einsum("ija,ijb->ab", T, T, optimize=True)
    return (np.einsum("ab,bjk->ajk", G0, T)
            + np.einsum("ab,ibk->iak", G1, T)
            + np.einsum("ab,ijb->ija", G2, T)) / 3.0


# ---------------------------------------------------------------- 代数表
def cd_table(N):
    """ケーリー＝ディクソン積表（既存 bm_product_algebra_tables_v0.make_mult_table と同じ）。"""
    from bm_product_algebra_tables_v0 import make_mult_table
    if N == 1:
        return np.ones((1, 1, 1))
    return np.array(make_mult_table(N), dtype=np.float64)


def su2_f():
    f = np.zeros((3, 3, 3))
    for a, b, c in itertools.permutations(range(3)):
        f[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])
    return f


def su3_f():
    f = np.zeros((8, 8, 8))
    vals = {(0, 1, 2): 1.0, (0, 3, 6): 0.5, (0, 4, 5): -0.5, (1, 3, 5): 0.5,
            (1, 4, 6): 0.5, (2, 3, 4): 0.5, (2, 5, 6): -0.5,
            (3, 4, 7): np.sqrt(3) / 2, (5, 6, 7): np.sqrt(3) / 2}
    for (a, b, c), v in vals.items():
        for p in itertools.permutations(range(3)):
            idx = tuple((a, b, c)[k] for k in p)
            s = np.linalg.det(np.eye(3)[list(p)])
            f[idx] = s * v
    return f


# ---------------------------------------------------------------- 判定
def eig_check(op, T):
    """Op(T) = λ T か。戻り値 (|Op|, λ, 相対残差)。"""
    P = op(T)
    nP = float(np.linalg.norm(P))
    if nP < 1e-12:
        return 0.0, 0.0, 0.0
    lam = float(np.vdot(P, T) / np.vdot(T, T))
    res = float(np.linalg.norm(P - lam * T) / nP)
    return nP, lam, res


def proj_dist(A, B):
    na, nb = np.linalg.norm(A), np.linalg.norm(B)
    if na == 0 or nb == 0:
        return 1.0
    ov = abs(np.vdot(A / na, B / nb))
    return float(np.sqrt(max(0.0, 1.0 - ov * ov)))


def linearize(op, T, delta):
    """3 次斉次 Op の T における方向微分（厳密）：
       Op(T+δ) - Op(T-δ) = 2 DOp[δ] + 2 Op(δ)"""
    return (op(T + delta) - op(T - delta)) / 2.0 - op(delta)
