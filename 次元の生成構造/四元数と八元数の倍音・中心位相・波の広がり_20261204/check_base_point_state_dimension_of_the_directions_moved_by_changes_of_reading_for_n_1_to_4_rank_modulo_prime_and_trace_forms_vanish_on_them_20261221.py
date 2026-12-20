#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
『基点として使える初期値』の状態（N = 8n。安定な周期 2 の 2x2x2 の符号配列を全区画の同じ 8 マスに置く）で、
読み方の取り替え（1 番目と 3 番目の添字に X と X の逆転置、2 番目の添字に直交行列）で動く方向の数を、n = 1, 2, 3, 4 で数える。

XSci の v2 への査読（Reviewer3、指摘 3）への確認：
「倍率 1 の 43 + 48(n-1) 方向を、読み方の取り替えで動く 40 + 48(n-1) と残る 3 に分けることは N = 16 でしか確かめていない」。

確かめること（乱数は使わない。値は全部整数）：
 (0) 状態 T が Tri(T)_ijk = 4 n^3 a_i a_k T_ijk を満たす（構成の確認）。
 (1) 読み方の取り替えの生成元（gl(N) の N^2 個と so(N) の N(N-1)/2 個）が T を動かす方向の張る空間の次元。
     素数 p = 2^31 - 1 を法とする階数を求める。法 p の階数は有理数の上の階数を超えないので、これは下界である。
 (2) 3 つの 1 次形式（スライスのトレース tr M_0, tr M_1 を 0 でない 2x2 の部分で全区画について足したものと、I_1 = sum_p tr(M_p M_p) の微分）が、
     (1) の全ての生成元の方向で 0 であること（整数で厳密）。
 上界は導出による：読み方の取り替えの方向は倍率 1 の空間（43 + 48(n-1) 次元。論文 3.3 節の導出）の中にあり、
 (2) の 3 つの形式はその上で独立で（「3 本とも一定」の区分は 8x8x8 の問題そのもの）、読み方の取り替えの方向で 0 なので、次元は 40 + 48(n-1) 以下。
 (1) の下界と合わせて、次元はちょうど 40 + 48(n-1)、残る方向はちょうど 3。

出力: results/<このファイル名>.txt
"""
import os
import sys
import numpy as np

P = 2**31 - 1
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", os.path.splitext(os.path.basename(__file__))[0] + ".txt")
lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    lines.append(s)


def state(n):
    """T[i, j, k] = M_j[i, k]。M_0 = [[1,1],[-1,-1]], M_1 = [[1,-1],[1,-1]] を各区画の i,k in {2,3}, j in {0,1} に置く。"""
    N = 8 * n
    M = [np.array([[1, 1], [-1, -1]]), np.array([[1, -1], [1, -1]])]
    T = np.zeros((N, N, N), dtype=np.int64)
    for bi in range(n):
        for bj in range(n):
            for bk in range(n):
                for j in (0, 1):
                    for a in (0, 1):
                        for b in (0, 1):
                            T[8 * bi + 2 + a, 8 * bj + j, 8 * bk + 2 + b] = M[j][a, b]
    return T


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def rank_mod_p(A):
    """整数行列 A（行が生成元の方向）の、法 P の階数。ガウスの消去。"""
    A = A % P
    r = 0
    rows, cols = A.shape
    for c in range(cols):
        if r == rows:
            break
        piv = np.nonzero(A[r:, c])[0]
        if piv.size == 0:
            continue
        pr = r + piv[0]
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = pow(int(A[r, c]), P - 2, P)
        A[r] = (A[r] * inv) % P
        f = A[:, c].copy()
        f[r] = 0
        nz = np.nonzero(f)[0]
        if nz.size:
            A[nz] = (A[nz] - (f[nz, None] * A[r][None, :]) % P) % P
        r += 1
    return r


def directions(T):
    """読み方の取り替えの生成元が T を動かす方向。T が 0 でない行・列だけが効くので、0 でない方向だけ作る。"""
    N = T.shape[0]
    out = []
    for a in range(N):
        for b in range(N):
            # X = E_ab : dT[i,j,k] = sum_l X[i,l] T[l,j,k] - sum_l T[i,j,l] X[l,k]
            d = np.zeros_like(T)
            d[a, :, :] += T[b, :, :]
            d[:, :, b] -= T[:, :, a]
            if d.any():
                out.append(d.ravel())
    for a in range(N):
        for b in range(a + 1, N):
            # B = E_ab - E_ba : dT[i,j,k] = sum_q B[j,q] T[i,q,k]
            d = np.zeros_like(T)
            d[:, a, :] += T[:, b, :]
            d[:, b, :] -= T[:, a, :]
            if d.any():
                out.append(d.ravel())
    return out


def forms(T, n):
    """3 つの 1 次形式（長さ N^3 の整数ベクトル）。"""
    N = T.shape[0]
    f0 = np.zeros_like(T)
    f1 = np.zeros_like(T)
    for bi in range(n):
        for bj in range(n):
            for bk in range(n):
                for a in (0, 1):
                    f0[8 * bi + 2 + a, 8 * bj + 0, 8 * bk + 2 + a] = 1
                    f1[8 * bi + 2 + a, 8 * bj + 1, 8 * bk + 2 + a] = 1
    # I_1 = sum_p tr(M_p M_p) = sum_{i,p,k} T[i,p,k] T[k,p,i] ;  dI_1(d) = 2 sum T[k,p,i] d[i,p,k]
    g = 2 * np.transpose(T, (2, 1, 0))
    return [f0.ravel(), f1.ravel(), g.ravel()]


ok = True
for n in (1, 2, 3, 4):
    N = 8 * n
    T = state(n)
    a = np.ones(N, dtype=np.int64)
    a[3::8] = -1
    a2 = np.ones(N, dtype=np.int64)
    a2[2::8] = -1
    R = tri(T)
    rel = any(np.array_equal(R, 4 * n**3 * s[:, None, None] * s[None, None, :] * T) for s in (a, a2))
    D = directions(T)
    A = np.array(D, dtype=np.int64)
    cols = np.nonzero(A.any(axis=0))[0]
    r = rank_mod_p(A[:, cols].copy())
    F = forms(T, n)
    zero = all(int(np.abs(A @ f).max()) == 0 for f in F)
    # 3 つの形式が独立であること（係数ベクトルの階数）
    indep = rank_mod_p(np.array(F, dtype=np.int64)[:, np.nonzero(np.array(F).any(axis=0))[0]].copy())
    exp = 40 + 48 * (n - 1)
    say(f"n = {n}  N = {N}  cells = {N**3}  Tri(T) = 4 n^3 a_i a_k T: {rel}  generators moving T: {len(D)}"
        f"  rank mod p = {r}  expected 40 + 48(n-1) = {exp}  equal: {r == exp}"
        f"  3 forms vanish on all generators: {zero}  3 forms independent: {indep == 3}")
    ok = ok and rel and r == exp and zero and indep == 3
say("all checks:", ok)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
open(OUT, "w", encoding="utf-8").write("\n".join(lines) + "\n")
sys.exit(0 if ok else 1)
