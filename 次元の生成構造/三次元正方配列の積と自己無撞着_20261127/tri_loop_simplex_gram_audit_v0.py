#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
シンプレックス・グラム行列検算 v0
「N 個の状態を頂点と考えたとき、Tri(T) の辺長・関係が矛盾なくグラム行列（シンプレックス）に
 なっているか？ 負の固有値（ミンコフスキー符号）や実効次元 d はいくつになるか？
 また、64 頂点のうち実際に三角形に参加している頂点は何個か？」を機械精度で検算（乱数なし）。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri


def mds_gram_eigs(D):
    """距離行列 D (対称, 対角0) に対する中心化グラム行列 B = -0.5 * J * D^2 * J の固有値（降順）"""
    n = D.shape[0]
    D2 = D ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * (J @ D2 @ J)
    B = 0.5 * (B + B.T)
    evals = np.linalg.eigvalsh(B)[::-1]
    return evals


def summarize_eigs(evals, tol=1e-9):
    scale = max(float(np.max(np.abs(evals))), 1e-30)
    pos = evals[evals > tol * scale]
    neg = evals[evals < -tol * scale]
    zero = len(evals) - len(pos) - len(neg)
    top_pos = ", ".join(f"{v:.4f}" for v in pos[:6])
    top_neg = ", ".join(f"{v:.4f}" for v in neg[-4:]) if len(neg) > 0 else "none"
    return f"pos={len(pos)}, neg={len(neg)}, zero={zero} | top+=[{top_pos}] | min-=[{top_neg}]"


def audit_tensor(name, T, log):
    N = T.shape[0]
    # 1. 各頂点 i が三角形にどれだけ参加しているか（行ノルム）
    #    3 本の添字それぞれで活性頂点数を数える
    act_i = np.linalg.norm(T.reshape(N, -1), axis=1)
    act_j = np.linalg.norm(T.transpose(1, 0, 2).reshape(N, -1), axis=1)
    act_k = np.linalg.norm(T.transpose(2, 0, 1).reshape(N, -1), axis=1)
    ni = int(np.sum(act_i > 1e-12))
    nj = int(np.sum(act_j > 1e-12))
    nk = int(np.sum(act_k > 1e-12))
    act_any = np.where((act_i > 1e-12) | (act_j > 1e-12) | (act_k > 1e-12))[0]

    log(f"\n=== {name} (N={N}) ===")
    log(f"  活性頂点数: axis0(i)={ni}, axis1(j)={nj}, axis2(k)={nk}, 和集合={len(act_any)}/{N}")

    # 2. 繊維グラム行列 G_fib[i, j] = <T[i,:,:], T[j,:,:]> (活性頂点に制限)
    M_i = T[act_any].reshape(len(act_any), -1)
    G_fib = M_i @ M_i.T
    evals_fib = np.linalg.eigvalsh(G_fib)[::-1]
    log(f"  [1] 繊維グラム行列 G_fib (活性 {len(act_any)} 頂点): {summarize_eigs(evals_fib)}")

    # 3. 対称辺重み行列 W[i, j] = sqrt(sum_k (T[i,j,k]^2 + T[j,i,k]^2)/2) (活性頂点間)
    #    ※ 3 添字の役割対称版: W_sym[i,j] = sqrt(sum_k (T[i,j,k]^2 + T[j,i,k]^2 + T[i,k,j]^2 + T[j,k,i]^2 + T[k,i,j]^2 + T[k,j,i]^2)/6)
    T_sub = T[np.ix_(act_any, act_any, act_any)]
    W_sq = (
        np.sum(T_sub ** 2, axis=2)
        + np.sum(T_sub.transpose(1, 0, 2) ** 2, axis=2)
        + np.sum(T_sub.transpose(0, 2, 1) ** 2, axis=2)
        + np.sum(T_sub.transpose(2, 0, 1) ** 2, axis=2)
        + np.sum(T_sub.transpose(1, 2, 0) ** 2, axis=2)
        + np.sum(T_sub.transpose(2, 1, 0) ** 2, axis=2)
    ) / 6.0
    W = np.sqrt(np.maximum(W_sq, 0.0))
    n_sub = len(act_any)
    nz_edges = int(np.sum(W[np.triu_indices(n_sub, 1)] > 1e-12))
    tot_pairs = n_sub * (n_sub - 1) // 2
    w_off = W[np.triu_indices(n_sub, 1)]
    w_pos = w_off[w_off > 1e-12]
    log(
        f"  [2] 対称辺重み W_ij (活性 {n_sub} 頂点): 非ゼロ辺={nz_edges}/{tot_pairs}, "
        f"min={w_pos.min():.6f}, max={w_pos.max():.6f}, distinct={len(np.unique(np.round(w_pos, 6)))}"
    )

    # 4. 3 通りの距離定義で中心化グラム行列 B = -0.5 J D^2 J を検算
    # (a) 直接辺長: D_a[i,j] = W[i,j] (i!=j)
    D_a = W.copy(); np.fill_diagonal(D_a, 0.0)
    log(f"  [3a] MDSグラム行列 (D = W_ij):           {summarize_eigs(mds_gram_eigs(D_a))}")

    # (b) 指数読み距離: D_b[i,j] = -ln(W[i,j] / W_max) (辺がある頂点対のみ・0辺は大きい有限値ではなく最大距離でキャップ)
    w_max = float(np.max(W))
    if nz_edges == tot_pairs:
        D_b = -np.log(np.maximum(W / w_max, 1e-300))
        np.fill_diagonal(D_b, 0.0)
        log(f"  [3b] MDSグラム行列 (D = -ln(W/W_max)):   {summarize_eigs(mds_gram_eigs(D_b))}")
    else:
        # 連結グラフの最短路距離 (Floyd-Warshall) で距離行列を作る
        INF = 1e9
        D_sp = np.where(W > 1e-12, 1.0 / np.maximum(W / w_max, 1e-12), INF)
        np.fill_diagonal(D_sp, 0.0)
        for k in range(n_sub):
            D_sp = np.minimum(D_sp, D_sp[:, k:k+1] + D_sp[k:k+1, :])
        finite = np.all(D_sp < INF * 0.5)
        if finite:
            log(f"  [3b] 最短路MDSグラム行列 (辺長=W_max/W): {summarize_eigs(mds_gram_eigs(D_sp))}")
        else:
            # 連結成分の数を数える
            visited = set()
            comps = []
            for s in range(n_sub):
                if s not in visited:
                    c = [j for j in range(n_sub) if D_sp[s, j] < INF * 0.5]
                    visited.update(c)
                    comps.append(len(c))
            log(f"  [3b] 非連結グラフ！連結成分サイズ = {comps}")

    # (c) 符号付き内積行列 (Tri の実体に近い): S[i,j] = sum_k T[i,k,j] (対称化)
    S = np.sum(T_sub, axis=1)
    S_sym = 0.5 * (S + S.T)
    log(f"  [3c] 辺の和行列 S_ij = sym(sum_k T_ikj): {summarize_eigs(np.linalg.eigvalsh(S_sym)[::-1])}")

    # (d) 軸0の活性頂点だけで見た内積・距離（H=O8⊗M8 では i,k は {4,5} の16頂点、j は {0,1} の16頂点に分かれる！）
    idx_i = np.where(act_i > 1e-12)[0]
    idx_j = np.where(act_j > 1e-12)[0]
    if len(idx_i) < n_sub:
        M_ii = T[idx_i].reshape(len(idx_i), -1)
        G_ii = M_ii @ M_ii.T
        log(f"  [4] 軸0活性 {len(idx_i)} 頂点のみの繊維グラム行列: {summarize_eigs(np.linalg.eigvalsh(G_ii)[::-1])}")
        # 2部グラフ（i と j の重なり）チェック
        ov = len(set(idx_i).intersection(set(idx_j)))
        log(f"      軸0(i)={len(idx_i)} 頂点 vs 軸1(j)={len(idx_j)} 頂点の重なり = {ov} 頂点")


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, _ = build_H_and_M8(O8)

    # P4 (δ_000, ε=0.16, τ=40)
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    P_in = np.zeros((8, 8, 8)); P_in[:, 2:4, :] = M8[:, 0:2, :]
    P4 = tensor_prod_3d(D0, P_in); P4 /= np.linalg.norm(P4)
    U_p4 = (H + 0.16 * P4) / np.linalg.norm(H + 0.16 * P4)
    for _ in range(40):
        U_p4, _ = step_tri(U_p4)

    log("=" * 116)
    log("シンプレックス・グラム行列検算 v0（O_8 [8D], 真空 H=O_8⊗M_8 [64D], 質量 P4 投入後 [64D]）")
    log("乱数なし・機械精度")
    log("=" * 116)

    audit_tensor("1. 元結晶 O_8 (8D)", O8 / np.linalg.norm(O8), log)
    audit_tensor("2. 真空背景ゲージ H = O_8 ⊗ M_8 (64D)", H, log)
    audit_tensor("3. 質量 P4 (ε=0.16, τ=40) 投入後 (64D)", U_p4, log)

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_simplex_gram_audit_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
