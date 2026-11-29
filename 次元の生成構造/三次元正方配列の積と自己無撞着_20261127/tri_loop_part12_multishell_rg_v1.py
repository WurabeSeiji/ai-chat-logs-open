#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII ルート A 本検証 v1（Step A1 + Step A2 連続実行・無パラメータ判定・Sym³高速化版）：
  tri_loop_part12_multishell_rg_v0.py の厳密閉包エンジンとプローブ定義を忠実に引き継ぎ、
  以下を一括検証する（乱数なし・機械精度・純粋 Tri κ=1.0）。

  [A0] 機械精度対照確認：
       - K=1 (64D) 密配列 vs 厳密閉包（内側配置 A1、外側内側真空配置 A2-b/c、A2-a 置換同型）
       - K=3 Sym³(R⁵) 厳密35次元縮約エンジン vs フル K=3 SVD エンジンの機械精度一致
  [A1] Step A1（内側配置 K=1, 2, 3 全 5 種完走 ＋ τ依存 τ=15, 25, 40）：
       v0 でスキップされていた U(1)_int (dim=14), U(1)_ext (dim=16) の K=3 を完走させ、
       同 K の比で背景希釈 ln 8 を消去したうえで、K=1,2,3 に対する直線性（R²）を判定する。
  [A2] Step A2（非対称多殻配置：外側 K 殻に SU(2)_L・U(1)_ext を配置）：
       - 対称性確認：鏡像配置 A2-a (δ_0^{⊗(K-1)} ⊗ P_ext ⊗ δ_0) は因子置換により A1 と数学的に同型
       - 配置 A2-b（外側 1 殻局在・内側真空 O_8 厳密閉包）：δ_0^{⊗(K-1)} ⊗ P_ext ⊗ O_8 (K=1,2,3)
       - 配置 A2-c（外側 K 殻対称和・内側真空 O_8 厳密閉包＝Part IX [RG-3] の動的版）：
         (1/√K) Σ_s (O_8^{⊗(K-1)} ⊗_s P_ext) ⊗ O_8 (K=1,2,3)
       - 3 本のゲージ群（SU(3)_C 内側 vs SU(2)_L・U(1)_ext 外側）の傾きの比を
         Tri(f) の 3:2:0 および SM ベータ係数 (-7, -19/6, 41/10) と比較する。
"""
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import permutations
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part5_multishell_gravity_v0 import (
    build_closure,
    build_structure_tensor,
)
from tri_loop_part9_rg_running_v0 import build_sm12_64


# ======================================================================
# 厳密多殻閉包エンジン（Sym³(R⁵) 35D 厳密縮約＋ベクトル化 K2/K3）
# ======================================================================

def precompute_sparse_G(G, tol=1e-14):
    r = G.shape[0]
    triples = []
    for m in range(r):
        for n in range(r):
            for p in range(r):
                v = G[m, n, p, :]
                if np.max(np.abs(v)) > tol:
                    triples.append((m, n, p, v))
    return triples


def build_sym3_basis_and_G(G_out):
    """
    r_out = 5 の完全対称テンソル空間 Sym^3(R^5)（厳密 35 次元）の正規直交基底と
    厳密構造テンソル G_sym3 (35, 35, 35, 35) を構築する。
    """
    r = G_out.shape[0]
    combos = []
    for i in range(r):
        for j in range(i, r):
            for k in range(j, r):
                combos.append((i, j, k))
    n_sym = len(combos)  # C(r+2, 3) = 35 for r=5
    # 各対称基底の正規直交テンソル B[alpha, i, j, k] (||B[alpha]||_F = 1)
    B = np.zeros((n_sym, r, r, r), dtype=np.float64)
    for idx, (i, j, k) in enumerate(combos):
        perms = set(permutations((i, j, k)))
        val = 1.0 / math.sqrt(len(perms))
        for (p0, p1, p2) in perms:
            B[idx, p0, p1, p2] = val

    # G_sym3[a, b, c, d] = sum B[a,i1,i2,i3] B[b,j1,j2,j3] B[c,k1,k2,k3] G[i1,j1,k1,l1] G[i2,j2,k2,l2] G[i3,j3,k3,l3] B[d,l1,l2,l3]
    # まず各基底について G_out を 1 軸ずつ縮約するのではなく、
    # M[a, b, c, l1, l2, l3] を段階的に構成（r=5 なので 0.2 秒で終わる）
    # ステップ1: X1[a, i2, i3, j1, k1, l1] = einsum('aijk,ixyz->ajkxyz', B, G_out)
    # より簡潔に: B_flat[a, i1, i2, i3] を用いて、出力側 l1,l2,l3 を先に B[d, l1, l2, l3] で射影
    # 各基底 a, b, c の 3 重積を計算するより、35x35x35 = 42875 組をベクトル化：
    # まず U[a, j1, k1, l1, i2, i3] = tensordot(B, G_out, axes=([1],[0])) -> (35, 5, 5, 5, 5, 5)
    # 実際は B[a] が極めて疎（最大 6 非ゼロ）なので、軸ごとに einsum すると一瞬：
    # T1[a, b, c, l1, l2, l3] を作る代わりに、c をループ (35回) して (35,35,5,5,5) を作る！
    G_sym = np.zeros((n_sym, n_sym, n_sym, n_sym), dtype=np.float64)
    B_mat = B.reshape(n_sym, r * r * r)  # (35, 125)
    # 事前計算: BG[a, i2, i3, b1, c1, d1] = sum_a1 B[a, a1, i2, i3] G[a1, b1, c1, d1]
    BG = np.tensordot(B, G_out, axes=([1], [0]))  # (35, 5, 5, 5, 5, 5) = (a, a2, a3, b1, c1, d1)
    for c in range(n_sym):
        Bc = B[c]  # (c1, c2, c3)
        # c1 で縮約: (a, a2, a3, b1, d1, c2, c3)
        T_c1 = np.tensordot(BG, Bc, axes=([4], [0]))  # (35, 5, 5, 5, 5, 5, 5) -> 5^6*35 = 546,875
        # b1 で縮約: B[b, b1, b2, b3] -> (a, a2, a3, d1, c2, c3, b, b2, b3) は大きいので b ループ (35回)
        for b in range(n_sym):
            Bb = B[b]  # (b1, b2, b3)
            # (a, a2, a3, d1, c2, c3, b2, b3) = einsum('apqrdst,ruv->apqdstuv', T_c1, Bb)
            # まず軸2を縮約: sum_{a2,b2,c2} G[a2,b2,c2,d2]
            # T_c1[:, :, :, b1, d1, c2, c3] * Bb[b1, b2, b3]
            W = np.tensordot(T_c1, Bb, axes=([3], [0]))  # (a=35, a2=5, a3=5, d1=5, c2=5, c3=5, b2=5, b3=5) -> 35*5^7=2.7M
            # W indices: (a, a2, a3, d1, c2, c3, b2, b3)
            # 明示文字: a, p(a2), q(a3), d(d1), s(c2), t(c3), u(b2), v(b3)
            # G_out: (p, u, s, w(d2)) -> result (a, q, d, t, v, w)
            W2 = np.einsum("apqdstuv,pusw->aqdtvw", W, G_out, optimize=True)
            # 軸3: q(a3), v(b3), t(c3) with G_out(q, v, t, z(d3)) -> (a, d, w, z)
            W3 = np.einsum("aqdtvw,qvtz->adwz", W2, G_out, optimize=True)
            # 対称基底へ射影: (a, 125) @ (125, 35) -> (a, d_sym)
            G_sym[:, b, c, :] = W3.reshape(n_sym, r * r * r) @ B_mat.T
    return B, G_sym


def project_to_sym3(T3, B):
    """(5,5,5) 対称テンソルを Sym^3 基底係数 (35,) へ射影"""
    return np.tensordot(B, T3, axes=([1, 2, 3], [0, 1, 2]))


def tri_out_K2(A, B, C, G_out):
    """K=2 (r_out x r_out) の厳密 3 重積"""
    T1 = np.tensordot(A, G_out, axes=([0], [0]))        # (i, b, c, d)
    T2 = np.tensordot(B, T1, axes=([0], [1]))           # (j, i, c, d)
    T3 = np.tensordot(C, T2, axes=([0], [2]))           # (k, j, i, d)
    return np.einsum("kjid,ijke->de", T3, G_out, optimize=True)


def split_svd_mode0(X, r_out):
    M = X.reshape(r_out, -1)
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    if len(s) == 0 or s[0] < 1e-15:
        return np.zeros((r_out, 0)), np.zeros((0, M.shape[1]))
    keep = s > 1e-14 * s[0]
    return U[:, keep] * s[keep], Vt[keep, :]


def tri_out_K3_vec(A, B, C, G_out):
    """一般の r_out に対する K=3 厳密 3 重積（バッチ化）"""
    r_out = G_out.shape[0]
    La, Ra = split_svd_mode0(A, r_out)
    Lb, Rb = split_svd_mode0(B, r_out)
    Lc, Rc = split_svd_mode0(C, r_out)
    ra, rb, rc = La.shape[1], Lb.shape[1], Lc.shape[1]
    if ra == 0 or rb == 0 or rc == 0:
        return np.zeros((r_out, r_out, r_out), dtype=np.float64)
    Left = np.einsum("ai,bj,ck,abcd->ijkd", La, Lb, Lc, G_out, optimize=True)
    Ra2 = Ra.reshape(ra, r_out, r_out)
    Rb2 = Rb.reshape(rb, r_out, r_out)
    Rc2 = Rc.reshape(rc, r_out, r_out)
    # バッチ縮約: (i,a,x), (j,b,y), (k,c,z), G(a,b,c,d2), G(x,y,z,d3)
    # まず i,j,k のうち最大非ゼロのみ処理するか、ra,rb,rc <= 16 なら段階的 einsum
    # 軸2: (i,x,b,c,d2) = tensordot(Ra2, G_out, axes=([1],[0]))
    T1 = np.tensordot(Ra2, G_out, axes=([1], [0]))      # (i, x, b, c, d2)
    T2 = np.tensordot(Rb2, T1, axes=([1], [2]))         # (j, y, i, x, c, d2)
    T3 = np.tensordot(Rc2, T2, axes=([1], [4]))         # (k, z, j, y, i, x, d2)
    # 軸3: x,y,z -> d3 と同時に Left(i,j,k,d1) を縮約するとメモリ節約:
    # まず G_out(x, y, z, d3) で (k,j,i,d2,d3) を作る
    Right = np.einsum("kzjyixd,xyze->ijkde", T3, G_out, optimize=True)
    return np.einsum("ijkd,ijkef->def", Left, Right, optimize=True)


def step_tri_K1_fast(C, G_out, G_in):
    """K=1 厳密更新: C (r_out, r_in) -> einsum 一発"""
    # 段階縮約で超高速
    # X[a, b, c, q] = sum_{m,n,p} C[a,m] C[b,n] C[c,p] G_in[m,n,p,q]
    # あるいは G_out 先に: Y[m, n, p, d] = sum_{a,b,c} C[a,m] C[b,n] C[c,p] G_out[a,b,c,d]
    # r_out <= 35, r_in <= 16 のときは r_in 側が小さいので G_in 側を先に縮約するとさらに速い！
    r_out, r_in = C.shape
    if r_out <= r_in:
        T1 = np.tensordot(C, G_out, axes=([0], [0]))     # (m, b, c, d)
        T2 = np.tensordot(C, T1, axes=([0], [1]))        # (n, m, c, d)
        T3 = np.tensordot(C, T2, axes=([0], [2]))        # (p, n, m, d)
        P = np.einsum("pnmd,mnpq->dq", T3, G_in, optimize=True)
    else:
        T1 = np.tensordot(C, G_in, axes=([1], [0]))      # (a, n, p, q)
        T2 = np.tensordot(C, T1, axes=([1], [1]))        # (b, a, p, q)
        T3 = np.tensordot(C, T2, axes=([1], [2]))        # (c, b, a, q)
        P = np.einsum("cbaq,abcd->dq", T3, G_out, optimize=True)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(C), 0.0
    return P / nrm, nrm


def step_tri_K2_fast(C, G_out, nz_in):
    """K=2 厳密更新: C (r_out, r_out, r_in)"""
    r_in = C.shape[-1]
    P = np.zeros_like(C)
    nz_m = {m for m in range(r_in) if np.max(np.abs(C[:, :, m])) > 1e-15}
    for m, n, p, gvec in nz_in:
        if m in nz_m and n in nz_m and p in nz_m:
            v_out = tri_out_K2(C[:, :, m], C[:, :, n], C[:, :, p], G_out)
            P += v_out[:, :, None] * gvec[None, None, :]
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(C), 0.0
    return P / nrm, nrm


def step_tri_K3_general(C, G_out, nz_in):
    """K=3 一般厳密更新（A2-c 用）: C (r_out, r_out, r_out, r_in)"""
    r_in = C.shape[-1]
    P = np.zeros_like(C)
    nz_m = {m for m in range(r_in) if np.max(np.abs(C[..., m])) > 1e-15}
    for m, n, p, gvec in nz_in:
        if m in nz_m and n in nz_m and p in nz_m:
            v_out = tri_out_K3_vec(C[..., m], C[..., n], C[..., p], G_out)
            P += v_out[..., None] * gvec[None, None, None, :]
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(C), 0.0
    return P / nrm, nrm


def step_tri_A2b_mixed(C, G_out, G_p, nz_o8, K_std):
    """
    配置 A2-b 厳密更新：C の形状は (r_out,)*K_std + (r_p, r_o8)
    """
    r_o8 = C.shape[-1]
    P = np.zeros_like(C)
    nz_o = {m for m in range(r_o8) if np.max(np.abs(C[..., m])) > 1e-15}
    if K_std == 0:
        # C: (r_p, r_o8) -> step_tri_K1_fast と同じ
        for m, n, p, vo in nz_o8:
            if m in nz_o and n in nz_o and p in nz_o:
                vp = np.einsum("a,b,c,abcd->d", C[:, m], C[:, n], C[:, p], G_p)
                P += np.outer(vp, vo)
    elif K_std == 1:
        # C: (r_out, r_p, r_o8)
        for m, n, p, vo in nz_o8:
            if m in nz_o and n in nz_o and p in nz_o:
                A, B, D = C[:, :, m], C[:, :, n], C[:, :, p]
                T1 = np.tensordot(A, G_out, axes=([0], [0]))  # (p1, b, c, d1)
                T2 = np.tensordot(B, T1, axes=([0], [1]))     # (p2, p1, c, d1)
                T3 = np.tensordot(D, T2, axes=([0], [2]))     # (p3, p2, p1, d1)
                vp = np.einsum("kjid,ijke->de", T3, G_p, optimize=True)
                P += vp[:, :, None] * vo[None, None, :]
    elif K_std == 2:
        # C: (r_out, r_out, r_p, r_o8)
        # 外側 2 殻は (5, 5)、内側 p は r_p <= 16
        # C[..., m] を (25, r_p) ではなく (5, 5, r_p) として段階縮約
        for m, n, p, vo in nz_o8:
            if m in nz_o and n in nz_o and p in nz_o:
                A, B, D = C[:, :, :, m], C[:, :, :, n], C[:, :, :, p]
                # G_out(5^4) x G_out(5^4) x G_p(r_p^4)
                # p 軸を先に G_p で縮約するより、まず軸0, 1を順に縮約:
                T1 = np.tensordot(A, G_out, axes=([0], [0]))  # (a2, p1, b1, c1, d1)
                T2 = np.tensordot(B, T1, axes=([0], [2]))     # (b2, p2, a2, p1, c1, d1)
                T3 = np.tensordot(D, T2, axes=([0], [4]))     # (c2, p3, b2, p2, a2, p1, d1)
                # 軸1 (a2, b2, c2 -> d2):
                T4 = np.einsum("kqjuipd,ijkr->qpudr", T3, G_out, optimize=True)  # (p3, p1, p2, d1, d2) -> wait:
                # 明示: c2=k, p3=q, b2=j, p2=u, a2=i, p1=p, d1=d; G_out(i,j,k,r) -> (q, u, p, d, r)
                # 軸p (p1=p, p2=u, p3=q -> e): G_p(p, u, q, e)
                vp = np.einsum("qupdr,puqe->dre", T4, G_p, optimize=True)
                P += vp[:, :, :, None] * vo[None, None, None, :]
    else:
        raise ValueError(f"Unsupported K_std={K_std}")
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(C), 0.0
    return P / nrm, nrm


def build_init_A1(c_out_vac, c_in_vac, c_out_p, c_in_p, K, eps):
    v_out = c_out_vac.copy()
    p_out = c_out_p.copy()
    for _ in range(K - 1):
        v_out = np.multiply.outer(v_out, c_out_vac)
        p_out = np.multiply.outer(p_out, c_out_p)
    C_vac = np.multiply.outer(v_out, c_in_vac)
    C_prb = np.multiply.outer(p_out, c_in_p)
    C0 = C_vac + eps * C_prb
    return C0 / np.linalg.norm(C0), C_vac / np.linalg.norm(C_vac)


def build_init_A2b(c_out_vac, c_out_d0, c_p_vac, c_p_prb, c_o8_vac, K, eps):
    K_std = K - 1
    if K_std == 0:
        C_vac = np.multiply.outer(c_p_vac, c_o8_vac)
        C_prb = np.multiply.outer(c_p_prb, c_o8_vac)
    else:
        v_std = c_out_vac.copy()
        d_std = c_out_d0.copy()
        for _ in range(K_std - 1):
            v_std = np.multiply.outer(v_std, c_out_vac)
            d_std = np.multiply.outer(d_std, c_out_d0)
        C_vac = np.multiply.outer(np.multiply.outer(v_std, c_p_vac), c_o8_vac)
        C_prb = np.multiply.outer(np.multiply.outer(d_std, c_p_prb), c_o8_vac)
    C0 = C_vac + eps * C_prb
    return C0 / np.linalg.norm(C0), C_vac / np.linalg.norm(C_vac)


def build_init_A2c(c_p_vac, c_p_prb, c_o8_vac, K, eps):
    V = c_p_vac.copy()
    for _ in range(K - 1):
        V = np.multiply.outer(V, c_p_vac)
    P = np.zeros_like(V)
    for s in range(K):
        t = c_p_prb if s == 0 else c_p_vac
        for j in range(1, K):
            t = np.multiply.outer(t, c_p_prb if j == s else c_p_vac)
        P += t
    P /= math.sqrt(K)
    C_vac = np.multiply.outer(V, c_o8_vac)
    C_prb = np.multiply.outer(P, c_o8_vac)
    C0 = C_vac + eps * C_prb
    return C0 / np.linalg.norm(C0), C_vac / np.linalg.norm(C_vac)


# ======================================================================
# 並列ワーカー
# ======================================================================

def bisect_A1_worker(args):
    tag, name, K, taus, G_out, G_in, c_out_vac, c_out_p, c_in_vac, c_in_p, B_sym3, G_sym3 = args
    t_s = time.time()
    if K == 3:
        # Sym^3(R^5) 厳密 35D 表現を使用（K=1 エンジンと同一構造！）
        v3 = np.multiply.outer(np.multiply.outer(c_out_vac, c_out_vac), c_out_vac)
        p3 = np.multiply.outer(np.multiply.outer(c_out_p, c_out_p), c_out_p)
        v_sym = project_to_sym3(v3, B_sym3)
        p_sym = project_to_sym3(p3, B_sym3)
        C_vac = np.outer(v_sym, c_in_vac); C_vac /= np.linalg.norm(C_vac)
        C_prb = np.outer(p_sym, c_in_p)
        Cv = C_vac.copy()
        n_vac = 0.0
        for _ in range(5):
            Cv, n_vac = step_tri_K1_fast(Cv, G_sym3, G_in)
        results = {}
        for tau in taus:
            lo, hi = 0.0, 2.0
            for _ in range(16):
                mid = 0.5 * (lo + hi)
                C = C_vac + mid * C_prb
                C /= np.linalg.norm(C)
                collapsed = False
                for _ in range(tau):
                    C, nrm = step_tri_K1_fast(C, G_sym3, G_in)
                    if nrm > 2.5 * n_vac:
                        collapsed = True
                        break
                if collapsed:
                    hi = mid
                else:
                    lo = mid
            results[tau] = 0.5 * (lo + hi)
        return tag, name, K, results, time.time() - t_s

    nz_in = precompute_sparse_G(G_in) if K == 2 else None
    _, Cv = build_init_A1(c_out_vac, c_in_vac, c_out_p, c_in_p, K=K, eps=0.0)
    n_vac = 0.0
    for _ in range(5):
        if K == 1:
            Cv, n_vac = step_tri_K1_fast(Cv, G_out, G_in)
        else:
            Cv, n_vac = step_tri_K2_fast(Cv, G_out, nz_in)
    results = {}
    for tau in taus:
        lo, hi = 0.0, 2.0
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            C, _ = build_init_A1(c_out_vac, c_in_vac, c_out_p, c_in_p, K=K, eps=mid)
            collapsed = False
            for _ in range(tau):
                if K == 1:
                    C, nrm = step_tri_K1_fast(C, G_out, G_in)
                else:
                    C, nrm = step_tri_K2_fast(C, G_out, nz_in)
                if nrm > 2.5 * n_vac:
                    collapsed = True
                    break
            if collapsed:
                hi = mid
            else:
                lo = mid
        results[tau] = 0.5 * (lo + hi)
    return tag, name, K, results, time.time() - t_s


def bisect_A2b_worker(args):
    tag, name, K, taus, G_out, G_p, G_o8, c_out_vac, c_out_d0, c_p_vac, c_p_prb, c_o8_vac = args
    t_s = time.time()
    nz_o8 = precompute_sparse_G(G_o8)
    K_std = K - 1
    _, Cv = build_init_A2b(c_out_vac, c_out_d0, c_p_vac, c_p_prb, c_o8_vac, K=K, eps=0.0)
    n_vac = 0.0
    for _ in range(5):
        Cv, n_vac = step_tri_A2b_mixed(Cv, G_out, G_p, nz_o8, K_std=K_std)
    results = {}
    for tau in taus:
        lo, hi = 0.0, 2.0
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            C, _ = build_init_A2b(c_out_vac, c_out_d0, c_p_vac, c_p_prb, c_o8_vac, K=K, eps=mid)
            collapsed = False
            for _ in range(tau):
                C, nrm = step_tri_A2b_mixed(C, G_out, G_p, nz_o8, K_std=K_std)
                if nrm > 2.5 * n_vac:
                    collapsed = True
                    break
            if collapsed:
                hi = mid
            else:
                lo = mid
        results[tau] = 0.5 * (lo + hi)
    return tag, name, K, results, time.time() - t_s


def bisect_A2c_worker(args):
    tag, name, K, taus, G_p, G_o8, c_p_vac, c_p_prb, c_o8_vac = args
    t_s = time.time()
    nz_o8 = precompute_sparse_G(G_o8)
    _, Cv = build_init_A2c(c_p_vac, c_p_prb, c_o8_vac, K=K, eps=0.0)
    n_vac = 0.0
    for _ in range(5):
        if K == 1:
            Cv, n_vac = step_tri_K1_fast(Cv, G_p, G_o8)
        elif K == 2:
            Cv, n_vac = step_tri_K2_fast(Cv, G_p, nz_o8)
        else:
            Cv, n_vac = step_tri_K3_general(Cv, G_p, nz_o8)
    results = {}
    for tau in taus:
        lo, hi = 0.0, 2.0
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            C, _ = build_init_A2c(c_p_vac, c_p_prb, c_o8_vac, K=K, eps=mid)
            collapsed = False
            for _ in range(tau):
                if K == 1:
                    C, nrm = step_tri_K1_fast(C, G_p, G_o8)
                elif K == 2:
                    C, nrm = step_tri_K2_fast(C, G_p, nz_o8)
                else:
                    C, nrm = step_tri_K3_general(C, G_p, nz_o8)
                if nrm > 2.5 * n_vac:
                    collapsed = True
                    break
            if collapsed:
                hi = mid
            else:
                lo = mid
        results[tau] = 0.5 * (lo + hi)
    return tag, name, K, results, time.time() - t_s


def linfit_r2(xs, ys):
    x = np.asarray(xs, dtype=float)
    y = np.asarray(ys, dtype=float)
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-30 else 1.0
    return slope, intercept, r2


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    D0 = np.zeros((8, 8, 8), dtype=np.float64); D0[0, 0, 0] = 1.0
    sm = build_sm12_64(O8)

    J_pairs = []
    for (a, b, sgn) in sm["pairs"]:
        M = np.zeros((8, 8)); M[b, a] = sgn; M[a, b] = -sgn
        J_pairs.append(M)
    T3_c = (J_pairs[0] - J_pairs[1]) / 2.0
    P_su3 = np.zeros((8, 8, 8)); P_su3[:, 0, :] = T3_c; P_su3 /= np.linalg.norm(P_su3)
    P_su2 = np.zeros((8, 8, 8)); P_su2[:, 0, :] = sm["su2_real"][0]; P_su2 /= np.linalg.norm(P_su2)
    P_u1i = np.zeros((8, 8, 8)); P_u1i[:, 0, :] = sm["u1_int_real"]; P_u1i /= np.linalg.norm(P_u1i)
    P_u1e = np.zeros((8, 8, 8)); P_u1e[:, 0, :] = sm["u1_ext_real"]; P_u1e /= np.linalg.norm(P_u1e)
    P_sing = np.zeros((8, 8, 8))
    for (a, b, _) in sm["pairs"]:
        P_sing[a, 0, a] = 1.0
        P_sing[b, 0, b] = 1.0
    P_sing /= np.linalg.norm(P_sing)

    b_o8 = build_closure([O8n], tol=1e-11, max_dim=8)
    G_o8 = build_structure_tensor(b_o8)
    c_o8_vac = np.array([float(np.sum(O8n * b)) for b in b_o8])

    b_out_std = build_closure([O8n, D0], tol=1e-11, max_dim=16)
    G_out_std = build_structure_tensor(b_out_std)
    c_out_o8 = np.array([float(np.sum(O8n * b)) for b in b_out_std])
    c_out_d0 = np.array([float(np.sum(D0 * b)) for b in b_out_std])

    t_sym = time.time()
    B_sym3, G_sym3 = build_sym3_basis_and_G(G_out_std)
    t_sym_elapsed = time.time() - t_sym

    log("=" * 108)
    log("Part XII ルート A 本検証 v1（Step A1 + Step A2 連続実行・無パラメータ判定・Sym³高速化版）")
    log(f"  O_8 閉包次元 = {len(b_o8)}, 標準外側閉包次元 = {len(b_out_std)}, Sym³(R⁵) = {len(B_sym3)}D (構築 {t_sym_elapsed:.2f}s)")
    log("=" * 108)

    probes_map = [
        ("SU(3)_C (gluon T3)", P_su3),
        ("SU(2)_L (weak W3)",  P_su2),
        ("U(1)_int (B-L J7)",  P_u1i),
        ("U(1)_ext (T3_R)",    P_u1e),
        ("Singlet (1_meson)",  P_sing),
    ]
    closures = {}
    for name, Pr in probes_map:
        b_in = build_closure([O8n, Pr], tol=1e-11, max_dim=20)
        G_in = build_structure_tensor(b_in)
        c_o8 = np.array([float(np.sum(O8n * b)) for b in b_in])
        c_pr = np.array([float(np.sum(Pr * b)) for b in b_in])
        closures[name] = (b_in, G_in, c_o8, c_pr)

    # ==================================================================
    # [A0] 機械精度対照確認
    # ==================================================================
    log("\n" + "-" * 108)
    log("[A0] 機械精度対照確認（K=1 64D 密配列一致 ＆ K=3 Sym³(R⁵) 一致）")
    log("-" * 108)
    H64 = tensor_prod_3d(O8n, O8n)
    nz_o8 = precompute_sparse_G(G_o8)
    for name, Pr in probes_map:
        b_in, G_in, c_o8, c_pr = closures[name]
        C, _ = build_init_A1(c_out_o8, c_o8, c_out_d0, c_pr, K=1, eps=1e-3)
        U = H64 + 1e-3 * tensor_prod_3d(D0, Pr); U /= np.linalg.norm(U)
        for _ in range(10):
            C, nC = step_tri_K1_fast(C, G_out_std, G_in)
            P = tri_prod_fast(U); nU = float(np.linalg.norm(P)); U = P / nU
        log(f"  [A1 K=1]     {name:<18} (dim={len(b_in):2d}): |nC - nU| = {abs(nC - nU):.3e}")

    for name in ["SU(2)_L (weak W3)", "U(1)_ext (T3_R)", "Singlet (1_meson)"]:
        Pr = dict(probes_map)[name]
        b_p, G_p, c_o8, c_pr = closures[name]
        Cb, _ = build_init_A2b(c_out_o8, c_out_d0, c_o8, c_pr, c_o8_vac, K=1, eps=1e-3)
        Cc, _ = build_init_A2c(c_o8, c_pr, c_o8_vac, K=1, eps=1e-3)
        U = H64 + 1e-3 * tensor_prod_3d(Pr, O8n); U /= np.linalg.norm(U)
        for _ in range(10):
            Cb, nb = step_tri_A2b_mixed(Cb, G_out_std, G_p, nz_o8, K_std=0)
            Cc, nc = step_tri_K1_fast(Cc, G_p, G_o8)
            P = tri_prod_fast(U); nU = float(np.linalg.norm(P)); U = P / nU
        log(f"  [A2-b/c K=1] {name:<18} (内側O_8): |nb-nU| = {abs(nb - nU):.3e}, |nc-nU| = {abs(nc - nU):.3e}")

    # K=3 Sym^3 vs フル K=3 対照（SU(3)_C, τ=5, ε=0.05）
    _, G_in3, c_o83, c_pr3 = closures["SU(3)_C (gluon T3)"]
    nz_in3 = precompute_sparse_G(G_in3)
    C_full, _ = build_init_A1(c_out_o8, c_o83, c_out_d0, c_pr3, K=3, eps=0.05)
    v3 = np.multiply.outer(np.multiply.outer(c_out_o8, c_out_o8), c_out_o8)
    p3 = np.multiply.outer(np.multiply.outer(c_out_d0, c_out_d0), c_out_d0)
    C_sym = np.outer(project_to_sym3(v3, B_sym3), c_o83) + 0.05 * np.outer(project_to_sym3(p3, B_sym3), c_pr3)
    C_sym /= np.linalg.norm(C_sym)
    for _ in range(5):
        C_full, nf = step_tri_K3_general(C_full, G_out_std, nz_in3)
        C_sym, ns = step_tri_K1_fast(C_sym, G_sym3, G_in3)
    log(f"  [K=3 Sym³対照] SU(3)_C (τ=5, ε=0.05): |n_sym3 - n_full| = {abs(ns - nf):.3e}")

    # A2-a = A1 置換同型確認
    for name in ["SU(2)_L (weak W3)", "U(1)_ext (T3_R)"]:
        Pr = dict(probes_map)[name]
        U1 = H64 + 1e-3 * tensor_prod_3d(D0, Pr); U1 /= np.linalg.norm(U1)
        U2 = H64 + 1e-3 * tensor_prod_3d(Pr, D0); U2 /= np.linalg.norm(U2)
        for _ in range(10):
            P1 = tri_prod_fast(U1); n1 = float(np.linalg.norm(P1)); U1 = P1 / n1
            P2 = tri_prod_fast(U2); n2 = float(np.linalg.norm(P2)); U2 = P2 / n2
        log(f"  [A2-a=A1 置換同型] {name:<18}: |n(A2-a) - n(A1)| = {abs(n2 - n1):.3e}")

    # ==================================================================
    # Step A1 & Step A2 並列一括実行
    # ==================================================================
    taus = [15, 25, 40]
    tasks_A1 = []
    for K in [1, 2, 3]:
        for name, _ in probes_map:
            _, G_in, c_o8, c_pr = closures[name]
            tasks_A1.append(("A1", name, K, taus, G_out_std, G_in, c_out_o8, c_out_d0, c_o8, c_pr, B_sym3, G_sym3))

    tasks_A2b = []
    for K in [1, 2, 3]:
        for name in ["SU(2)_L (weak W3)", "U(1)_ext (T3_R)", "Singlet (1_meson)"]:
            _, G_p, c_o8, c_pr = closures[name]
            tasks_A2b.append(("A2b", name, K, taus, G_out_std, G_p, G_o8, c_out_o8, c_out_d0, c_o8, c_pr, c_o8_vac))

    tasks_A2c = []
    for K in [1, 2, 3]:
        for name in ["SU(2)_L (weak W3)", "U(1)_ext (T3_R)", "Singlet (1_meson)"]:
            _, G_p, c_o8, c_pr = closures[name]
            tasks_A2c.append(("A2c", name, K, taus, G_p, G_o8, c_o8, c_pr, c_o8_vac))

    log("\n" + "-" * 108)
    log(f"並列計算開始: A1 ({len(tasks_A1)} 件) + A2-b ({len(tasks_A2b)} 件) + A2-c ({len(tasks_A2c)} 件)")
    log("-" * 108)

    res_A1 = {}
    res_A2b = {}
    res_A2c = {}

    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 4)) as ex:
        futs = []
        for t in tasks_A1:
            futs.append(ex.submit(bisect_A1_worker, t))
        for t in tasks_A2b:
            futs.append(ex.submit(bisect_A2b_worker, t))
        for t in tasks_A2c:
            futs.append(ex.submit(bisect_A2c_worker, t))

        for f in as_completed(futs):
            tag, name, K, r, el = f.result()
            if tag == "A1":
                res_A1[(name, K)] = r
            elif tag == "A2b":
                res_A2b[(name, K)] = r
            else:
                res_A2c[(name, K)] = r
            log(f"  [done {tag:<3}] K={K} {name:<18}: τ15={r[15]:.5f}, τ25={r[25]:.5f}, τ40={r[40]:.5f} ({el:.2f}s)")

    # ==================================================================
    # 結果サマリー・無パラメータ判定（3 ステップ）
    # ==================================================================
    log("\n" + "=" * 108)
    log("[STEP A1 集計] 内側配置 K=1, 2, 3 全 5 種：ε_c(K, τ) と τ 依存性")
    log("=" * 108)
    log(f"  {'ゲージ群':<18} | {'K':>1} | {'ε_c(τ=15)':>10} | {'ε_c(τ=25)':>10} | {'ε_c(τ=40)':>10} | {'ln(1/ε_c²)[τ25]':>15} | {'Δ(対K-1)':>9}")
    for name, _ in probes_map:
        prev_ln = None
        for K in [1, 2, 3]:
            r = res_A1[(name, K)]
            ln25 = math.log(1.0 / (max(r[25], 1e-12) ** 2))
            dl = f"{ln25 - prev_ln:+9.4f}" if prev_ln is not None else "      ---"
            log(f"  {name:<18} | {K:1d} | {r[15]:10.5f} | {r[25]:10.5f} | {r[40]:10.5f} | {ln25:15.4f} | {dl}")
            prev_ln = ln25

    log("\n" + "=" * 108)
    log("[STEP A1 判定①②] 背景希釈 ln 8 の消去（同 K 比）と直線性 R² 比較 (τ=15, 25, 40)")
    log("=" * 108)
    ks = [1, 2, 3]
    for tau in taus:
        log(f"\n  --- τ = {tau} ---")
        su3 = [res_A1[("SU(3)_C (gluon T3)", K)][tau] for K in ks]
        u1e = [res_A1[("U(1)_ext (T3_R)", K)][tau] for K in ks]
        u1i = [res_A1[("U(1)_int (B-L J7)", K)][tau] for K in ks]
        sng = [res_A1[("Singlet (1_meson)", K)][tau] for K in ks]

        for lbl, ref in [("SU(3)/U(1)_ext", u1e), ("SU(3)/U(1)_int", u1i), ("SU(3)/Singlet", sng)]:
            rat_inv = [ref[i] / max(su3[i], 1e-12) for i in range(3)]
            rat_inv2 = [r ** 2 for r in rat_inv]
            rat_ln = [math.log(r) for r in rat_inv]
            s1, _, r2_1 = linfit_r2(ks, rat_inv)
            s2, _, r2_2 = linfit_r2(ks, rat_inv2)
            s3, _, r2_3 = linfit_r2(ks, rat_ln)
            log(f"  {lbl:<16}:")
            log(f"    比 (ε_i/ε_3)       = [{rat_inv[0]:.4f}, {rat_inv[1]:.4f}, {rat_inv[2]:.4f}] | 傾き={s1:+.4f}, R²={r2_1:.5f}")
            log(f"    比 (ε_i/ε_3)²      = [{rat_inv2[0]:.4f}, {rat_inv2[1]:.4f}, {rat_inv2[2]:.4f}] | 傾き={s2:+.4f}, R²={r2_2:.5f}")
            log(f"    差 ln(ε_i/ε_3)     = [{rat_ln[0]:+.4f}, {rat_ln[1]:+.4f}, {rat_ln[2]:+.4f}] | 傾き={s3:+.4f}, R²={r2_3:.5f}")

        log("  [各ゲージ単独：どの読み方が K に対して一直線か (R²)]")
        for name, vals in [
            ("SU(3)_C", su3),
            ("U(1)_ext", u1e),
            ("U(1)_int", u1i),
            ("Singlet", sng),
        ]:
            f_ln = [math.log(1.0 / max(v, 1e-12)) for v in vals]
            f_ln_dil = [f_ln[i] - 0.5 * ks[i] * math.log(8.0) for i in range(3)]
            f_eps = vals
            f_eps2 = [v ** 2 for v in vals]
            f_inv2 = [1.0 / (max(v, 1e-12) ** 2) for v in vals]
            sl_ln, _, r2_ln = linfit_r2(ks, f_ln)
            sl_dil, _, r2_dil = linfit_r2(ks, f_ln_dil)
            sl_e, _, r2_e = linfit_r2(ks, f_eps)
            sl_e2, _, r2_e2 = linfit_r2(ks, f_eps2)
            sl_i2, _, r2_i2 = linfit_r2(ks, f_inv2)
            log(
                f"    {name:<9}: ln(1/ε)[傾き={sl_ln:+.4f}, R²={r2_ln:.4f}] | "
                f"ln(1/ε)-K/2·ln8[傾き={sl_dil:+.4f}, R²={r2_dil:.4f}] | "
                f"ε[R²={r2_e:.4f}] | ε²[R²={r2_e2:.4f}] | 1/ε²[R²={r2_i2:.4f}]"
            )

    # ==================================================================
    # Step A2 集計：外側非対称配置 (A2-b, A2-c) と 3 ゲージ群傾き比判定
    # ==================================================================
    log("\n" + "=" * 108)
    log("[STEP A2 集計] 外側 K 殻配置（A2-b: 1殻局在・内側O_8 / A2-c: K殻対称和・内側O_8）")
    log("=" * 108)
    for cfg_name, rdict, names_list in [
        ("A2-b (δ_0^{⊗(K-1)} ⊗ P_ext ⊗ O_8)", res_A2b, ["SU(2)_L (weak W3)", "U(1)_ext (T3_R)", "Singlet (1_meson)"]),
        ("A2-c ((1/√K)Σ O_8^{⊗(K-1)}⊗_s P_ext ⊗ O_8)", res_A2c, ["SU(2)_L (weak W3)", "U(1)_ext (T3_R)", "Singlet (1_meson)"]),
    ]:
        log(f"\n  === {cfg_name} ===")
        log(f"  {'ゲージ群':<18} | {'K':>1} | {'ε_c(τ=15)':>10} | {'ε_c(τ=25)':>10} | {'ε_c(τ=40)':>10} | {'ln(1/ε_c²)[τ25]':>15} | {'Δ(対K-1)':>9}")
        for name in names_list:
            prev = None
            for K in [1, 2, 3]:
                r = rdict[(name, K)]
                lv = math.log(1.0 / (max(r[25], 1e-12) ** 2))
                dl = f"{lv - prev:+9.4f}" if prev is not None else "      ---"
                log(f"  {name:<18} | {K:1d} | {r[15]:10.5f} | {r[25]:10.5f} | {r[40]:10.5f} | {lv:15.4f} | {dl}")
                prev = lv

    log("\n" + "=" * 108)
    log("[STEP A2 判定③] 3 ゲージ群（SU(3)_C 内側 vs SU(2)_L・U(1)_ext 外側）の傾き比と SM / Tri(f) 比較")
    log("=" * 108)
    for tau in taus:
        su3_ln2 = [math.log(1.0 / (max(res_A1[("SU(3)_C (gluon T3)", K)][tau], 1e-12) ** 2)) for K in ks]
        sl3_raw, _, r2_3 = linfit_r2(ks, su3_ln2)
        sl3_dil = sl3_raw - math.log(8.0)

        for cfg_lbl, rdict in [("A2-b", res_A2b), ("A2-c", res_A2c)]:
            su2_ln2 = [math.log(1.0 / (max(rdict[("SU(2)_L (weak W3)", K)][tau], 1e-12) ** 2)) for K in ks]
            u1e_ln2 = [math.log(1.0 / (max(rdict[("U(1)_ext (T3_R)", K)][tau], 1e-12) ** 2)) for K in ks]
            sl2_raw, _, r2_2 = linfit_r2(ks, su2_ln2)
            sl1_raw, _, r2_1 = linfit_r2(ks, u1e_ln2)
            sl_3_2 = sl3_raw - sl2_raw
            sl_2_1 = sl2_raw - sl1_raw
            sl_3_1 = sl3_raw - sl1_raw

            log(f"\n  --- τ={tau} | SU(3)_C [A1 内側] vs SU(2)_L, U(1)_ext [{cfg_lbl} 外側] ---")
            log(f"    ln(1/ε_c²) 傾き（生）:  SU(3)={sl3_raw:+.4f} (R²={r2_3:.4f}) | SU(2)={sl2_raw:+.4f} (R²={r2_2:.4f}) | U(1)={sl1_raw:+.4f} (R²={r2_1:.4f})")
            log(f"    希釈基準 ln 8 = +2.0794 差引後: SU(3)={sl3_dil:+.4f} | SU(2)={sl2_raw-math.log(8):+.4f} | U(1)={sl1_raw-math.log(8):+.4f}")
            log(f"    相対傾き差: (SU3-SU2)={sl_3_2:+.4f}, (SU2-U1)={sl_2_1:+.4f}, (SU3-U1)={sl_3_1:+.4f}")
            if abs(sl_3_1) > 1e-9:
                log(f"    相対傾き比: (SU3-SU2)/(SU3-U1) = {sl_3_2/sl_3_1:+.4f},  (SU2-U1)/(SU3-U1) = {sl_2_1/sl_3_1:+.4f}")
            r0 = (rdict[("U(1)_ext (T3_R)", 1)][tau] / max(rdict[("SU(2)_L (weak W3)", 1)][tau], 1e-12)) ** 2
            s2w_norm = []
            for i in range(3):
                ri = (rdict[("U(1)_ext (T3_R)", ks[i])][tau] / max(rdict[("SU(2)_L (weak W3)", ks[i])][tau], 1e-12)) ** 2
                s2w_norm.append(3.0 / (3.0 + 5.0 * (ri / r0)))
            log(f"    sin²θ_W(K) [K=1=3/8 基準, 相対走行 (ε1/ε2)²]: K=1:{s2w_norm[0]:.4f}, K=2:{s2w_norm[1]:.4f}, K=3:{s2w_norm[2]:.4f}")

    log("\n  [理論比較基準（無パラメータ）]")
    log("    Tri(f) 純ゲージ 3:2:0         : (3-2)/(3-0) = +0.3333, (2-0)/(3-0) = +0.6667")
    log("    SM 1-loop (-b3,-b2,-b1)       : (+7.000, +3.167, -4.100) => (3-2)/(3-1) = +0.3453, (2-1)/(3-1) = +0.6547")

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part12_multishell_rg_v1.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
